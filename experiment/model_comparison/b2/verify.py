"""Check restored predictions, molecular token coverage and original encoder loading."""
import json
import tempfile
from pathlib import Path

import pandas as pd
import torch
from transformers import AutoModel, AutoTokenizer, RobertaConfig

import chemberta as b2


def main():
    torch.set_num_threads(2)
    torch.manual_seed(b2.PLAN["seed"])
    ref_dir = b2.pretrained_path().parent
    config = RobertaConfig.from_pretrained(b2.ASSETS, local_files_only=True)
    reference = AutoModel.from_pretrained(ref_dir, config=config, add_pooling_layer=False,
                                           local_files_only=True, use_safetensors=False).eval()
    loaded = b2.Regressor().eval()
    b2.restore_pretrained(loaded)
    tokenizer = AutoTokenizer.from_pretrained(b2.ASSETS, use_fast=True, local_files_only=True)
    probes = ["CC", "CCCl", "C[C@@H](O)F", "c1ccccc1", "O=C(O)CO"]
    tensors = tokenizer(probes, padding=True, return_tensors="pt")
    with torch.inference_mode():
        original = reference(**tensors).last_hidden_state
        imported = loaded.encoder(**tensors).last_hidden_state
    encoder_diff = (original - imported).abs().max().item()
    if encoder_diff != 0:
        raise ValueError("Restored encoder differs from the official loader")
    check = {"base_encoder_max_abs_difference_from_official_loader": encoder_diff,
             "official_decode_examples": dict(zip(probes, tokenizer.batch_decode(
                 tokenizer(probes)["input_ids"], skip_special_tokens=True,
                 clean_up_tokenization_spaces=False))), "variants": {}}

    rows = pd.read_csv(b2.SPLITS, keep_default_na=False)
    for variant in ("official", "atom_aware"):
        folder = b2.HERE if variant == "official" else b2.HERE / "atom_aware"
        manifest = json.loads((folder / "manifest.json").read_text("utf-8"))
        for filename, checksum in manifest["outputs_sha256"].items():
            if b2.digest(folder / filename) != checksum:
                raise ValueError(f"Archived {variant} {filename} differs")
        if b2.digest(b2.HERE / "chemberta.py") != manifest["implementation_sha256"]:
            raise ValueError(f"Implementation differs from {variant} run")
        bundle_predictions = pd.read_csv(folder / "predictions.csv", keep_default_na=False)
        with tempfile.TemporaryDirectory() as name:
            result_file = Path(name) / "held.csv"
            b2.predict(folder / "predictions.csv", result_file, variant)
            replay = pd.read_csv(result_file, keep_default_na=False)
        if not bundle_predictions.molecule_id.equals(replay.molecule_id):
            raise ValueError("Restored checkpoint row order differs")
        err = (bundle_predictions.predicted_pIC50 - replay.predicted_pIC50).abs().max()
        if err > 1e-5:
            raise ValueError(f"{variant} restored checkpoint predictions differ: {err}")
        audit = pd.read_csv(folder / "token_audit.csv", keep_default_na=False)
        _, fresh = b2.encode(rows.smiles.tolist(), variant)
        pd.testing.assert_frame_equal(fresh, audit[fresh.columns], check_dtype=False)
        training_keys = set(audit.loc[audit.split.eq("train"), "token_ids_sha256"])
        reports = []
        for split, part in audit.groupby("split"):
            reports.append({"split": split, "rows": len(part), "roundtrip_differs": int((~part.roundtrip_exact_before_cap).sum()),
                            "rows_with_unknowns": int(part.unknown_tokens.gt(0).sum()),
                            "unique_token_sequences": part.token_ids_sha256.nunique(),
                            "shared_with_training": int(part.token_ids_sha256.isin(training_keys).sum()) if split != "train" else None})
        check["variants"][variant] = {"checkpoint_replay_rows": len(replay), "max_abs_prediction_difference": float(err),
                                     "token_rows_replayed": len(rows), "splits": reports}
    b2.save_json(b2.HERE / "verification.json", check)
    print(json.dumps(check, indent=2))


if __name__ == "__main__":
    main()
