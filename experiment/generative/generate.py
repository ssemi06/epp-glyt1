"""Sample the frozen REINVENT4 Mol2Mol prior conditioned on the archived rank-one structure."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time
from urllib.request import Request, urlopen
import zipfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "full_library" / "selection" / "representatives_all_models.csv"
CACHE = Path(os.environ.get("EPP_REINVENT_CACHE", Path.home() / ".cache" / "epp_reinvent4"))
COMMIT = "0f075b349ed22015e0406350c6f426701bb0815d"
ARCHIVE_URL = f"https://codeload.github.com/MolecularAI/REINVENT4/zip/{COMMIT}"
ARCHIVE_SHA = "9495408042089a3c3b0af1e05f026c943de937c57171b99c9a2e77d0b3060018"
PRIOR = "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior"
MODEL_URL = f"https://zenodo.org/api/records/20701824/files/{PRIOR}/content"
MODEL_SHA = "3bdf03adb4e77f21a1d344adcb8b2e18f06004cf9b9f276e412c5a7c4468ea31"
MODEL_BYTES = 81205029
SEED, DRAWS, BATCH, THREADS = 20261121, 2048, 64, 4


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch_model_parts(url, output):
    """Download verified byte ranges to survive interrupted or truncated Zenodo transfers."""
    block = 1 << 20
    def request_part(start):
        end = min(start + block, MODEL_BYTES) - 1
        expected = f"bytes {start}-{end}/{MODEL_BYTES}"
        for attempt in range(3):
            try:
                request = Request(url, headers={"Range": f"bytes={start}-{end}"})
                with urlopen(request, timeout=35) as response:
                    if response.status != 206 or response.headers.get("Content-Range") != expected:
                        raise OSError(f"Unexpected server response for {expected}")
                    data = response.read(end - start + 2)
                    if len(data) != end - start + 1:
                        raise OSError(f"Truncated response for {expected}")
                return data
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2**attempt)
    with ThreadPoolExecutor(max_workers=4) as pool, output.open("wb") as out:
        for data in pool.map(request_part, range(0, MODEL_BYTES, block)):
            out.write(data)


def fetch_verified(path, url, checksum, ranged=False):
    if path.is_file() and digest(path) == checksum:
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        tmp = Path(temp.name)
    try:
        if ranged:
            try:
                fetch_model_parts(url, tmp)
            except OSError:
                ranged = False
        if not ranged:
            with urlopen(url, timeout=120) as stream, tmp.open("wb") as output:
                shutil.copyfileobj(stream, output, length=1 << 20)
        if digest(tmp) != checksum:
            raise ValueError(f"SHA-256 differs for {url}")
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def prepare_sources():
    CACHE.mkdir(exist_ok=True, parents=True)
    archive = CACHE / "source.zip"
    fetch_verified(archive, ARCHIVE_URL, ARCHIVE_SHA)
    fetch_verified(CACHE / PRIOR, MODEL_URL, MODEL_SHA, ranged=True)
    # Keep only the importable package; the pinned archive authenticates the code used.
    root = CACHE / ("REINVENT4-" + COMMIT)
    prefix = root.name + "/reinvent/"
    with zipfile.ZipFile(archive) as zip_source:
        for item in zip_source.infolist():
            if item.filename.startswith(prefix) and item.filename.endswith(".py"):
                dest = CACHE / item.filename
                source = zip_source.read(item)
                if not dest.is_file() or dest.read_bytes() != source:
                    dest.parent.mkdir(exist_ok=True, parents=True)
                    dest.write_bytes(source)
    sys.path[:0] = [str(root), str(CACHE / "deps")]


class CachedDecoder:
    """Evaluate only the last causal decoder position, retaining the prior's projected keys/values."""
    def __init__(self, net, attention, native=None):
        self.net = net
        self.attention = attention
        self.native = native
        self.max_hidden_error = 0.0

    @staticmethod
    def project(attn, linear, value):
        return attn.linears[linear](value).view(value.size(0), -1, attn.h, attn.d_k).transpose(1, 2)

    def attend(self, block, query, kv, mask=None):
        q = self.project(block, 0, query)
        combined, _ = self.attention(q, *kv, mask=mask, dropout=block.dropout)
        combined = combined.transpose(1, 2).contiguous().view(q.size(0), 1, block.h * block.d_k)
        return block.linears[3](combined)

    def __call__(self, memory, src_mask, target, target_mask):
        import torch
        pos = target.size(1) - 1
        if pos == 0:
            self.self_kv = [None for _ in self.net.decoder.layers]
            self.cross_kv = [(self.project(layer.src_attn, 1, memory), self.project(layer.src_attn, 2, memory))
                             for layer in self.net.decoder.layers]
        x = self.net.tgt_embed[0](target[:, -1:]) + self.net.tgt_embed[1].pe[:, pos:pos + 1]
        for i, layer in enumerate(self.net.decoder.layers):
            normalized = layer.sublayer[0].norm(x)
            pair = (self.project(layer.self_attn, 1, normalized), self.project(layer.self_attn, 2, normalized))
            if pos:
                pair = tuple(torch.cat([prev, new], dim=2) for prev, new in zip(self.self_kv[i], pair, strict=True))
            self.self_kv[i] = pair
            x = x + self.attend(layer.self_attn, normalized, pair)
            x = x + self.attend(layer.src_attn, layer.sublayer[1].norm(x), self.cross_kv[i], src_mask.unsqueeze(1))
            x = layer.sublayer[2](x, layer.feed_forward)
        last = self.net.decoder.norm(x)
        if self.native is not None:
            expected = self.native(memory, src_mask, target, target_mask)[:, -1:]
            error = (last - expected).abs().max().item()
            self.max_hidden_error = max(self.max_hidden_error, error)
            torch.testing.assert_close(last, expected, atol=1e-4, rtol=1e-5)
        return last


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true", help="Verify the recorded files without downloading a model")
    parser.add_argument("--replay-nll", action="store_true", help="Re-evaluate every saved SMILES with the original full-sequence model")
    args = parser.parse_args()
    draws = HERE / "draws.csv"
    meta = HERE / "generation.json"
    with SOURCE.open(encoding="utf8", newline="") as stream:
        seed_row, = [row for row in csv.DictReader(stream) if row["qualified_rank"] == "1"]
    if seed_row["molecule_id"] != "CHEMBL1314552":
        raise ValueError("Archived rank-one ID changed")
    seed_smiles = seed_row["smiles"]
    if args.verify_only:
        saved = json.loads(meta.read_text(encoding="utf8"))
        with draws.open(encoding="utf8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        if (saved["draws_sha256"] != digest(draws) or saved["input_sha256"] != digest(SOURCE)
                or saved["num_draws"] != DRAWS or saved["seed_id"] != seed_row["molecule_id"]
                or saved["seed_smiles"] != seed_smiles or saved["seed"] != SEED
                or saved["source_commit"] != COMMIT or saved["model_sha256"] != MODEL_SHA
                or [int(row["draw_id"]) for row in rows] != list(range(1, DRAWS+1))
                or not all(math.isfinite(float(row["nll"])) for row in rows)):
            raise ValueError("Archived Mol2Mol draw or input mismatch")
        print(f"Verified {len(rows)} archived draws")
        return
    prepare_sources()
    import torch
    from reinvent.models import Mol2MolModel
    from reinvent.models.transformer.core.dataset.dataset import Dataset
    from reinvent.models.transformer.core.network.module.multi_headed_attention import attention

    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    weights = torch.load(CACHE / PRIOR, map_location="cpu", weights_only=True)
    model = Mol2MolModel.create_from_dict(weights, "inference", torch.device("cpu"))
    if args.replay_nll:
        from reinvent.models.transformer.core.network.module.subsequent_mask import subsequent_mask
        with draws.open(encoding="utf8", newline="") as stream:
            records = list(csv.DictReader(stream))
        if len(records) != DRAWS:
            raise ValueError("Cannot replay an incomplete artifact")
        encoded = Dataset([row["smiles"] for row in records], model.vocabulary, model.tokenizer)
        if len(encoded) != len(records):
            raise ValueError("Tokenizer did not accept every draw")
        source = Dataset([seed_smiles], model.vocabulary, model.tokenizer)[0]
        discrepancies, length_limited = [], 0
        with torch.inference_mode():
            for offset in range(0, len(records), BATCH):
                examples = records[offset:offset + BATCH]
                tokens = [encoded[i] for i in range(offset, offset + len(examples))]
                # A length-limited output has no sampled EOS. Remove the tokenizer's synthetic EOS in that case.
                length_limited += sum(len(row) > model.max_sequence_length for row in tokens)
                target, _ = Dataset.collate_fn([row[:model.max_sequence_length] for row in tokens])
                src, mask = Dataset.collate_fn([source] * len(examples))
                predicted = model.likelihood(src, mask, target, subsequent_mask(target.size(1)-1))
                discrepancies.extend(abs(float(value) - float(row["nll"])) for value, row in zip(predicted, examples, strict=True))
        max_diff = max(discrepancies)
        if not math.isfinite(max_diff) or max_diff > 0.002:
            raise ValueError(f"Native sequence likelihood disagrees with sampled likelihood, max difference {max_diff}")
        audit = {"method": "Original full-sequence Mol2MolModel.likelihood with the frozen seed and every saved raw SMILES",
                 "num_replayed": len(records), "length_limited_sequences": length_limited,
                 "max_abs_nll_difference": max_diff, "tolerance": 0.002, "draws_sha256": digest(draws)}
        (HERE / "generation_replay.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
        print(f"Replayed {len(records)} native sequence likelihoods; max discrepancy {max_diff:.6g}.")
        return
    dataset = Dataset([seed_smiles], model.vocabulary, model.tokenizer)
    if len(dataset) != 1:
        raise ValueError("Mol2Mol tokenizer did not accept the seed")
    ref = model.network.decode
    with torch.inference_mode():
        small = Dataset.collate_fn([dataset[0]] * 4)
        torch.manual_seed(SEED)
        native = model.sample(*small, "multinomial")
        verified = CachedDecoder(model.network, attention, native=ref)
        model.network.decode = verified
        torch.manual_seed(SEED)
        cached = model.sample(*small, "multinomial")
        if native[0] != cached[0] or native[1] != cached[1]:
            raise ValueError("Reference and cached multinomial token sequences differ")
        max_nll_error = float(max(abs(native[2] - cached[2])))
        if max_nll_error > 1e-3:
            raise ValueError("Reference and cached NLL differ")
        model.network.decode = CachedDecoder(model.network, attention)
        log_rows = []
        started = time.perf_counter()
        for start in range(0, DRAWS, BATCH):
            batch_size = min(BATCH, DRAWS - start)
            torch.manual_seed(SEED + start // BATCH)
            src = Dataset.collate_fn([dataset[0]] * batch_size)
            inputs, outputs, nlls = model.sample(*src, "multinomial")
            if len(outputs) != batch_size or set(inputs) != {seed_smiles}:
                raise ValueError("Seed or sample count differs from the protocol")
            for offset, (smiles, nll) in enumerate(zip(outputs, nlls, strict=True), 1):
                if not math.isfinite(float(nll)):
                    raise ValueError("Nonfinite model likelihood")
                log_rows.append((start + offset, smiles, float(nll)))
            print(f"{len(log_rows):,}/{DRAWS:,} draws in {time.perf_counter()-started:.1f}s", flush=True)
    elapsed = time.perf_counter()-started
    with tempfile.NamedTemporaryFile(mode="w", dir=HERE, encoding="utf8", newline="", delete=False) as f:
        tmp = Path(f.name)
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["draw_id", "smiles", "nll"])
        writer.writerows(log_rows)
    tmp.replace(draws)
    manifest = {
        "method": "REINVENT4 pretrained Mol2Mol, multinomial sampling conditioned on the original rank-one canonical SMILES. All outputs retained before RDKit parsing and deduplication.",
        "seed_id": seed_row["molecule_id"], "seed_smiles": seed_smiles, "input_sha256": digest(SOURCE),
        "source_commit": COMMIT, "source_url": ARCHIVE_URL, "source_archive_sha256": ARCHIVE_SHA,
        "release": "4.9", "model_url": MODEL_URL, "model_sha256": MODEL_SHA, "zenodo_md5": "97a16081c3b5897b9e900d2f448e0bf6",
        "num_draws": DRAWS, "seed": SEED, "batch_size": BATCH, "batch_seed": "seed + zero-based batch index",
        "sampling": "multinomial", "temperature": model.temperature, "randomize_seed_smiles": False,
        "network_parameters": weights["network_parameter"], "max_sequence_length": model.max_sequence_length,
        "weight_parameters": sum(p.numel() for p in model.network.parameters()),
        "sampling_compute": "Official Mol2MolModel.sample controls probabilities, property-token masking, multinomial RNG, end tokens and likelihood. Decoder caches previously computed causal key/value tensors.",
        "check": {"n_official_sampler_replays": len(native[1]), "identical_token_strings": native[1] == cached[1],
                  "max_abs_last_hidden_vs_official_at_each_step": verified.max_hidden_error,
                  "max_abs_nll_vs_official": max_nll_error},
        "cpu_threads": THREADS, "sampling_wall_seconds": elapsed, "python": sys.version.split()[0],
        "versions": {p: importlib.metadata.version(p) for p in ["torch", "numpy", "rdkit", "xxhash"]},
        "draws_sha256": digest(draws),
    }
    meta.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
