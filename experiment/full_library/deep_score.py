"""Run the frozen Chemprop D-MPNN on the standardized full-release structures."""
import argparse
from collections import Counter
import csv
import gzip
import io
import json
import os
from pathlib import Path
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
import torch
from chemprop.featurizers import CuikmolmakerMolGraphFeaturizer
from rdkit import RDLogger
from score_full import RESULTS, json_atomic, sha_file

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as fitted


OUT = HERE / "chemprop_results"
CHECKPOINT = fitted.RESULTS / "chemprop.pt"
FIELDS = ("molecule_id", "chemprop_pIC50", "chemprop_status")


class Predictor:
    def __init__(self):
        selection = json.loads((fitted.RESULTS / "selection.json").read_text(encoding="utf-8"))
        self.hash = sha_file(CHECKPOINT)
        if self.hash != selection["artifact_sha256"]["chemprop.pt"]:
            raise ValueError("Chemprop checkpoint checksum mismatch")
        if sha_file(fitted.PROTOCOL_PATH) != selection["protocol_sha256"]:
            raise ValueError("Chemprop training protocol changed")
        self.model = fitted.graph_model()
        bundle = torch.load(CHECKPOINT, weights_only=True, map_location="cpu")
        self.model.load_state_dict(bundle["state"])
        self.model.eval()
        self.mean, self.scale = bundle["mean"], bundle["scale"]
        self.fast = CuikmolmakerMolGraphFeaturizer(atom_featurizer_mode="V2")
        # Establish that the optimized Chemprop V2 graph encoding matches the training interface.
        with (fitted.RESULTS / "predictions.csv").open(encoding="utf-8") as f:
            heldout = list(csv.DictReader(f))
        computed = self.batch([r["smiles"] for r in heldout])
        error = np.abs(computed - np.array([float(r["Chemprop"]) for r in heldout]))
        if error.max() > 1e-4:
            raise ValueError("Chemprop inference disagrees with frozen validation/test checkpoints")
        self.validation_max_difference = float(error.max())

    @torch.inference_mode()
    def batch(self, smiles):
        graph = self.fast(smiles)
        if len(graph) != len(smiles) or torch.unique_consecutive(graph.batch).numel() != len(smiles):
            raise ValueError("Optimized graph encoder skipped a molecule")
        scores = self.model(graph).flatten().numpy().astype(float) * self.scale + self.mean
        if len(scores) != len(smiles) or not np.isfinite(scores).all():
            raise ValueError("Invalid Chemprop batch output")
        return scores

    def apply(self, rows, indices):
        try:
            values = self.batch([rows[i]["smiles"] for i in indices])
        except (RuntimeError, ValueError, OverflowError, IndexError, TypeError):
            if len(indices) > 1:
                half = len(indices) // 2
                self.apply(rows, indices[:half])
                self.apply(rows, indices[half:])
                return
            i = indices[0]
            try:
                graphs = fitted.graphs([rows[i]["smiles"]])
                values = fitted.graph_predict(self.model, graphs, self.mean, self.scale)
                if not np.isfinite(values).all():
                    raise ValueError("Nonfinite reference prediction")
            except (RuntimeError, ValueError, OverflowError, IndexError, TypeError, AttributeError) as e:
                rows[i]["chemprop_status"] = "graph_error_" + type(e).__name__
                return
        for i, value in zip(indices, values, strict=True):
            rows[i]["chemprop_pIC50"] = float(value)
            rows[i]["chemprop_status"] = "scored"


def run_shard(marker, predictor, program_hash):
    info = json.loads(marker.read_text(encoding="utf-8"))
    data = RESULTS / info["file"]
    stem = marker.stem.replace("score_", "chemprop_")
    dest, receipt = OUT / (stem + ".csv.gz"), OUT / (stem + ".json")
    signature = {"source_sha256": info["sha256"], "checkpoint_sha256": predictor.hash,
                 "script_sha256": program_hash}
    if sha_file(data) != info["sha256"]:
        raise ValueError("Corrupt standardized input: " + data.name)
    if receipt.exists() and dest.exists():
        cached = json.loads(receipt.read_text(encoding="utf-8"))
        if cached["signature"] == signature and cached["rows"] == info["rows"] and cached["sha256"] == sha_file(dest):
            return cached
    with gzip.open(data, "rt", encoding="utf-8", newline="") as f:
        rows = [{"molecule_id": row["molecule_id"], "smiles": row["smiles"],
                 "chemprop_pIC50": "", "chemprop_status": "no_standardized_structure"}
                for row in csv.DictReader(f)]
    if len(rows) != info["rows"]:
        raise ValueError("Input row count differs from " + marker.name)
    indices, chars = [], 0
    for i, row in enumerate(rows):
        if not row["smiles"]:
            continue
        # Keep unusually large graphs in small batches; no molecular size cutoff.
        if indices and (len(indices) >= 192 or chars + len(row["smiles"]) > 13000):
            predictor.apply(rows, indices)
            indices, chars = [], 0
        indices.append(i)
        chars += len(row["smiles"])
    if indices:
        predictor.apply(rows, indices)
    tmp = dest.with_suffix(".tmp")
    with tmp.open("wb") as handle, gzip.GzipFile(filename="", mode="wb", fileobj=handle,
                                                compresslevel=3, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
            writer = csv.DictWriter(text, fieldnames=FIELDS, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    tmp.replace(dest)
    result = {"file": dest.name, "rows": len(rows), "status_counts": dict(Counter(r["chemprop_status"] for r in rows)),
              "sha256": sha_file(dest), "signature": signature}
    json_atomic(receipt, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--follow", action="store_true", help="score each new shard as it becomes available")
    parser.add_argument("--threads", type=int, default=2)
    options = parser.parse_args()
    if options.threads < 1:
        parser.error("threads must be positive")
    manifest = RESULTS / "score_manifest.json"
    if not options.follow and not manifest.is_file():
        parser.error("the full score manifest is required for offline replay")
    torch.set_num_threads(options.threads)
    RDLogger.DisableLog("rdApp.*")
    predictor = Predictor()
    program_hash = sha_file(Path(__file__))
    OUT.mkdir(parents=True, exist_ok=True)
    done = {}
    while True:
        for marker in sorted(RESULTS.glob("score_[0-9]*.json")):
            if marker.stem in done:
                continue
            done[marker.stem] = run_shard(marker, predictor, program_hash)
            if len(done) == 1 or len(done) % 10 == 0:
                print(f"Chemprop: {len(done)} shards, {sum(r['rows'] for r in done.values()):,} records",
                      flush=True)
        if manifest.is_file():
            main_manifest = json.loads(manifest.read_text(encoding="utf-8"))
            expected = {r["file"].split(".")[0]: r["sha256"] for r in main_manifest["shards"]}
            if set(done) == set(expected):
                if any(done[k]["signature"]["source_sha256"] != expected[k] for k in expected):
                    raise ValueError("Input shards changed during Chemprop prediction")
                break
            if not options.follow or set(done) - set(expected):
                raise ValueError("Chemprop and input shard coverage differ")
        time.sleep(4)
    counts = Counter()
    for r in done.values():
        counts.update(r["status_counts"])
    if sum(counts.values()) != main_manifest["source_rows"]:
        raise ValueError("Chemprop release coverage mismatch")
    from importlib.metadata import version
    summary = {"model": "Chemprop D-MPNN", "role": "secondary prediction; validation-selected RF ranks candidates",
               "rows": sum(counts.values()), "status_counts": dict(counts), "checkpoint_sha256": predictor.hash,
               "script_sha256": program_hash, "validation_test_max_abs_replay_error": predictor.validation_max_difference,
               "source_manifest_sha256": sha_file(manifest),
               "versions": {p: version(p) for p in ("chemprop", "torch", "cuik-molmaker-pin")},
               "shards": [done[k] for k in sorted(done)]}
    json_atomic(OUT / "chemprop_manifest.json", summary)
    print("Chemprop complete:", counts)


if __name__ == "__main__":
    main()
