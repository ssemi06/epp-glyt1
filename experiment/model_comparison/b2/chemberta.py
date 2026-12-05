"""Fine-tune the pinned DeepChem ChemBERTa-2 encoder and replay GlyT1 predictions."""
import argparse
import copy
import hashlib
import json
import os
import re
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
import numpy as np
import pandas as pd
import torch
from huggingface_hub import hf_hub_download
from torch import nn
from transformers import AutoTokenizer, RobertaConfig, RobertaModel

HERE = Path(__file__).resolve().parent
SPLITS = HERE.parents[1] / "model_results/splits.csv"
PLAN = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
ASSETS = HERE / "tokenizer"
ATOM_PATTERN = re.compile(r"\[[^\]]+\]|Br|Cl|%[0-9]{2}|.", re.DOTALL)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path, contents):
    path.write_text(json.dumps(contents, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def check_file(path):
    if digest(path) != PLAN["source_files_sha256"][path.name]:
        raise ValueError(f"Source checksum differs for {path.name}")


def pretrained_path():
    options = dict(repo_id=PLAN["model"], filename="pytorch_model.bin", revision=PLAN["revision"])
    try:
        result = Path(hf_hub_download(**options, local_files_only=True))
    except FileNotFoundError:
        result = Path(hf_hub_download(**options))
    # HF Unix caches use a symlink to the contents. Preserve the snapshot filename.
    check_file(result)
    return result


def encode(smiles, kind):
    """Keep per-input coverage diagnostics for both the release tokenizer and the sensitivity."""
    vocabulary = json.loads((ASSETS / "vocab.json").read_text("utf-8"))
    cls, sep, unk = (vocabulary[s] for s in ("[CLS]", "[SEP]", "[UNK]"))
    if kind == "official":
        tokenizer = AutoTokenizer.from_pretrained(ASSETS, local_files_only=True, use_fast=True)
        entries = tokenizer(smiles, truncation=False, verbose=False)
        full_ids = entries["input_ids"]
        decoded = tokenizer.backend_tokenizer.decode_batch(full_ids, skip_special_tokens=True)
    else:
        full_ids, decoded = [], []
        for text in smiles:
            units = ATOM_PATTERN.findall(text)
            full_ids.append([cls, *(vocabulary.get(unit, unk) for unit in units), sep])
            decoded.append("".join(unit for unit in units if unit in vocabulary))

    cap = PLAN["max_tokens_including_special"]
    inputs, records, by_key = [], [], defaultdict(set)
    for text, ids, restored in zip(smiles, full_ids, decoded):
        if not text or ids[0] != cls or ids[-1] != sep:
            raise ValueError(f"Invalid SMILES encoding for {text!r}")
        # Published fast-tokenizer offsets sometimes shift when unsupported symbols
        # disappear. Compare the actual decoded text directly to the input.
        before, after = Counter(text), Counter(restored)
        missing = before - after
        ids_used = ids[:cap - 1] + [sep] if len(ids) > cap else ids
        key = hashlib.sha256(np.asarray(ids_used, dtype="<u2").tobytes()).hexdigest()
        inputs.append(torch.tensor(ids_used, dtype=torch.long))
        by_key[key].add(text)
        records.append({"tokenizer": kind, "token_count_before_cap": len(ids), "token_count": len(ids_used),
                        "unknown_tokens": ids_used.count(unk), "uncovered_chars": missing.total(),
                        "uncovered_symbols": "".join(sorted(missing)), "decoder_added_chars": (after-before).total(),
                        "roundtrip_exact_before_cap": text == restored, "truncated_tokens": len(ids) - len(ids_used),
                        "token_ids_sha256": key})
    for row in records:
        row["distinct_smiles_sharing_tokens"] = len(by_key[row["token_ids_sha256"]])
    return inputs, pd.DataFrame(records)


class Regressor(nn.Module):
    def __init__(self):
        super().__init__()
        config = RobertaConfig.from_pretrained(ASSETS, local_files_only=True)
        self.encoder = RobertaModel(config, add_pooling_layer=False)
        self.head = nn.Sequential(nn.Dropout(PLAN["head_dropout"]), nn.Linear(config.hidden_size, 1))

    def forward(self, sequences):
        lengths = torch.tensor([len(item) for item in sequences], dtype=torch.long)
        # The tokenizer's [PAD] ID is 0. Supply the true mask to the pretrained implementation.
        padded = nn.utils.rnn.pad_sequence(sequences, batch_first=True, padding_value=0)
        mask = torch.arange(padded.shape[1])[None, :] < lengths[:, None]
        hidden = self.encoder(input_ids=padded, attention_mask=mask).last_hidden_state
        pooled = (hidden * mask[:, :, None]).sum(dim=1) / lengths[:, None]
        return self.head(pooled).squeeze(-1)


def restore_pretrained(model):
    state = torch.load(pretrained_path(), weights_only=True, map_location="cpu")
    encoder = {k.removeprefix("roberta."): v for k, v in state.items() if k.startswith("roberta.")}
    positions = encoder.pop("embeddings.position_ids")
    if not torch.equal(positions, model.encoder.embeddings.position_ids):
        raise ValueError("Pretrained absolute position IDs differ from runtime")
    model.encoder.load_state_dict(encoder, strict=True)


@torch.inference_mode()
def predict_values(model, sequences, mean, scale):
    model.eval()
    batches = []
    width = PLAN["inference_batch_size"]
    for start in range(0, len(sequences), width):
        batches.append(model(sequences[start:start + width]).numpy())
    values = np.concatenate(batches).astype(np.float64) * scale + mean
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite predictions")
    return values


def fit(variant):
    dest = HERE if variant == "official" else HERE / "atom_aware"
    dest.mkdir(exist_ok=True)
    if digest(SPLITS) != PLAN["splits_sha256"]:
        raise ValueError("Archived scaffold split differs")
    start = time.monotonic()
    utc_start = datetime.now(timezone.utc).isoformat()
    rows = pd.read_csv(SPLITS, keep_default_na=False)
    if rows.groupby("split").size().to_dict() != {"train": 213, "validation": 46, "test": 46}:
        raise ValueError("Split sizes differ")
    if rows.groupby("scaffold").split.nunique().max() != 1 or not rows.molecule_id.is_unique:
        raise ValueError("Molecule identity or scaffold split differs")
    sequences, audit = encode(rows.smiles.tolist(), variant)
    audit = pd.concat([rows[["molecule_id", "split", "smiles"]], audit], axis=1)
    train_indices = np.flatnonzero(rows.split.eq("train"))
    val_indices = np.flatnonzero(rows.split.eq("validation"))
    train_y = rows.loc[train_indices, "pIC50"].to_numpy(dtype=float)
    val_y = rows.loc[val_indices, "pIC50"].to_numpy(dtype=float)
    mean, scale = float(train_y.mean()), float(train_y.std())
    targets = torch.tensor((train_y - mean) / scale, dtype=torch.float32)
    train_x = [sequences[i] for i in train_indices]
    val_x = [sequences[i] for i in val_indices]
    model = Regressor()
    restore_pretrained(model)
    first_weight = model.encoder.encoder.layer[0].attention.self.query.weight
    initial_weight = first_weight.detach().clone()
    optimizer = torch.optim.AdamW([{"params": model.encoder.parameters(), "lr": PLAN["encoder_learning_rate"]},
                                   {"params": model.head.parameters(), "lr": PLAN["head_learning_rate"]}],
                                  weight_decay=PLAN["weight_decay"])
    rng = np.random.default_rng(PLAN["seed"])
    best_mae, best_epoch, best_state = float("inf"), 0, None
    history = []
    for epoch in range(1, PLAN["max_epochs"] + 1):
        model.train()
        order = rng.permutation(len(train_x))
        mse_sum = 0.
        width = PLAN["batch_size"]
        for start_idx in range(0, len(order), width):
            ids = order[start_idx:start_idx + width]
            optimizer.zero_grad(set_to_none=True)
            y_hat = model([train_x[i] for i in ids])
            loss = nn.functional.mse_loss(y_hat, targets[ids])
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), PLAN["clip_norm"])
            optimizer.step()
            mse_sum += loss.item() * len(ids)
        val_hat = predict_values(model, val_x, mean, scale)
        mae = float(np.abs(val_y - val_hat).mean())
        history.append({"epoch": epoch, "train_standardized_MSE": mse_sum / len(order), "validation_MAE": mae})
        print(f"{variant} epoch={epoch} validation MAE={mae:.4f}", flush=True)
        if mae < best_mae:
            best_mae, best_epoch = mae, epoch
            best_state = copy.deepcopy(model.state_dict())
        elif epoch - best_epoch >= PLAN["patience"]:
            break

    model.load_state_dict(best_state)
    weight_change = (first_weight.detach() - initial_weight).abs().max().item()
    if weight_change <= 0:
        raise ValueError("Encoder weights did not change during optimization")
    model_path = dest / "model.pt"
    staged = dest / "model.pt.tmp"
    torch.save({"model": best_state, "train_mean": mean, "train_sd": scale, "epoch": best_epoch,
                "tokenizer": variant, "protocol_sha256": digest(HERE / "protocol.json")}, staged)
    staged.replace(model_path)
    held = rows.loc[rows.split.isin(["validation", "test"])].copy()
    held["predicted_pIC50"] = predict_values(model, [sequences[i] for i in held.index], mean, scale)
    held.to_csv(dest / "predictions.csv", index=False)
    audit.to_csv(dest / "token_audit.csv", index=False)
    pd.DataFrame(history).to_csv(dest / "training.csv", index=False)
    metrics = []
    for split, subset in held.groupby("split", sort=False):
        err = subset.predicted_pIC50 - subset.pIC50
        metrics.append({"split": split, "n": len(subset), "MAE": float(err.abs().mean()),
                        "RMSE": float(np.sqrt((err**2).mean()))})
    if abs(next(row["MAE"] for row in metrics if row["split"] == "validation") - best_mae) > 1e-5:
        raise ValueError("Restored validation MAE differs from the selected checkpoint")
    pd.DataFrame(metrics).to_csv(dest / "metrics.csv", index=False)
    files = ["model.pt", "predictions.csv", "token_audit.csv", "metrics.csv", "training.csv"]
    manifest = {"model": "ChemBERTa-2", "variant": variant, "utc_start": utc_start,
                "utc_finish": datetime.now(timezone.utc).isoformat(), "elapsed_seconds": time.monotonic()-start,
                "source_revision": PLAN["revision"], "weights_sha256": PLAN["source_files_sha256"]["pytorch_model.bin"],
                "protocol_sha256": digest(HERE / "protocol.json"), "implementation_sha256": digest(Path(__file__)),
                "splits_sha256": digest(SPLITS), "selected_epoch": best_epoch, "epochs_run": len(history),
                "validation_MAE_at_selection": best_mae, "train_mean": mean, "train_population_sd": scale,
                "cpu_threads": torch.get_num_threads(), "trainable_parameters": sum(p.numel() for p in model.parameters()),
                "pretrained_encoder_parameters": sum(p.numel() for p in model.encoder.parameters()),
                "first_block_query_weight_max_abs_change": weight_change, "metrics": metrics,
                "unknown_rows": int(audit.unknown_tokens.gt(0).sum()), "uncovered_rows": int(audit.uncovered_chars.gt(0).sum()),
                "uncovered_symbols": sorted(set("".join(audit.uncovered_symbols))),
                "truncated_rows": int(audit.truncated_tokens.gt(0).sum()), "max_tokens_including_special": int(audit.token_count.max()),
                "unique_sequences": int(audit.token_ids_sha256.nunique()),
                "rows_with_token_collision": int(audit.distinct_smiles_sharing_tokens.gt(1).sum()),
                "package_versions": {p: version(p) for p in ["torch", "transformers", "tokenizers", "huggingface_hub", "numpy", "pandas"]},
                "outputs_sha256": {f: digest(dest / f) for f in files}}
    save_json(dest / "manifest.json", manifest)
    print(json.dumps(metrics))


def predict(inputs, output, variant):
    dest = HERE if variant == "official" else HERE / "atom_aware"
    ckpt = dest / "model.pt"
    manifest = json.loads((dest / "manifest.json").read_text("utf-8"))
    if digest(ckpt) != manifest["outputs_sha256"]["model.pt"]:
        raise ValueError("Trained checkpoint checksum differs")
    bundle = torch.load(ckpt, weights_only=True, map_location="cpu")
    if bundle["protocol_sha256"] != digest(HERE / "protocol.json") or bundle["tokenizer"] != variant:
        raise ValueError("Checkpoint recipe or variant differs")
    rows = pd.read_csv(inputs, keep_default_na=False, usecols=["molecule_id", "smiles"])
    if rows.empty or not rows.molecule_id.is_unique:
        raise ValueError("Nonempty inputs and unique molecule IDs required")
    seq, audit = encode(rows.smiles.tolist(), variant)
    model = Regressor()
    model.load_state_dict(bundle["model"], strict=True)
    predicted = predict_values(model, seq, bundle["train_mean"], bundle["train_sd"])
    output_rows = pd.concat([rows, pd.Series(predicted, name="predicted_pIC50"), audit], axis=1)
    partial = output.with_name(output.name + ".tmp")
    output_rows.to_csv(partial, index=False, compression="gzip" if output.suffix == ".gz" else None)
    partial.replace(output)
    print(f"{variant}: {len(rows)} finite predictions, "
          f"{audit.uncovered_chars.gt(0).sum()} with dropped characters, {audit.truncated_tokens.gt(0).sum()} truncated.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    training = commands.add_parser("train")
    prediction = commands.add_parser("predict")
    prediction.add_argument("input", type=Path)
    prediction.add_argument("output", type=Path)
    for sub in (training, prediction):
        sub.add_argument("--variant", choices=["official", "atom_aware"], default="official")
    args = parser.parse_args()
    for asset in PLAN["source_files_sha256"]:
        if asset != "pytorch_model.bin":
            check_file(ASSETS / asset)
    torch.manual_seed(PLAN["seed"])
    torch.set_num_threads(PLAN["cpu_threads"])
    torch.use_deterministic_algorithms(True)
    if args.command == "train":
        fit(args.variant)
    else:
        predict(args.input, args.output, args.variant)
