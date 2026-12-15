"""Step 1: Prepare seeds and run REINVENT4 Mol2Mol generation for Tracks 1 and 2."""
import csv
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(EXP / "generative"))

from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

import generate as base_gen
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity
from rdkit import Chem

SEED_BASE = 20261121
BATCH = 64
THREADS = 4

SEED_SPECS = [
    {
        "track": "track1_bitopertin",
        "seed_id": "CHEMBL1171829",
        "seed_name": "BITOPERTIN",
        "source_csv": EXP / "screening" / "reference.csv",
        "num_draws": 2048,
        "seed_offset": 0,
    },
    {
        "track": "track2_mpo",
        "seed_id": "CHEMBL4575765",
        "seed_name": "CHEMBL4575765",
        "source_csv": EXP / "selection_audit" / "admet_finalists.csv",
        "num_draws": 1024,
        "seed_offset": 10000,
    },
    {
        "track": "track2_mpo",
        "seed_id": "CHEMBL4931612",
        "seed_name": "CHEMBL4931612",
        "source_csv": EXP / "selection_audit" / "admet_finalists.csv",
        "num_draws": 1024,
        "seed_offset": 20000,
    },
]


def digest(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_seeds():
    seeds = []
    for spec in SEED_SPECS:
        with spec["source_csv"].open(encoding="utf-8-sig", newline="") as f:
            matches = [r for r in csv.DictReader(f) if r["molecule_id"] == spec["seed_id"]]
        if len(matches) != 1:
            raise ValueError(f"Expected exactly 1 row for {spec['seed_id']} in {spec['source_csv']}")
        row = matches[0]
        smi = standardize_smiles(row["smiles"])
        if smi != row["smiles"]:
            raise ValueError(f"Seed SMILES changed upon standardization for {spec['seed_id']}")
        mol = Chem.MolFromSmiles(smi)
        seeds.append({
            "track": spec["track"],
            "seed_id": spec["seed_id"],
            "seed_name": spec["seed_name"],
            "num_draws": spec["num_draws"],
            "seed_offset": spec["seed_offset"],
            "smiles": smi,
            "connectivity": connectivity(mol),
            "scaffold": scaffold_smiles(smi),
        })
    return seeds


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    seeds = load_seeds()

    # Reuse pinned REINVENT4 cache and prior from experiment/generative/generate.py
    cache = base_gen.CACHE
    root = cache / ("REINVENT4-" + base_gen.COMMIT)
    prior_path = cache / base_gen.PRIOR
    if not prior_path.is_file() or not (root / "reinvent").is_dir():
        base_gen.prepare_sources()
    else:
        if digest(prior_path) != base_gen.MODEL_SHA:
            raise ValueError("Prior SHA-256 mismatch")
        sys.path[:0] = [str(root), str(cache / "deps")]

    import torch
    from reinvent.models import Mol2MolModel
    from reinvent.models.transformer.core.dataset.dataset import Dataset
    from reinvent.models.transformer.core.network.module.multi_headed_attention import attention

    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    weights = torch.load(prior_path, map_location="cpu", weights_only=True)
    model = Mol2MolModel.create_from_dict(weights, "inference", torch.device("cpu"))
    ref_decode = model.network.decode

    all_rows = []
    checks = {}
    track_counters = {}
    global_draw = 0
    started = time.perf_counter()

    with torch.inference_mode():
        for s in seeds:
            sid = s["seed_id"]
            smi = s["smiles"]
            track = s["track"]
            draws = s["num_draws"]
            seed_start = SEED_BASE + s["seed_offset"]

            dataset = Dataset([smi], model.vocabulary, model.tokenizer)
            if len(dataset) != 1:
                raise ValueError(f"Mol2Mol tokenizer rejected seed {sid}")

            # Verify CachedDecoder against native decoder on 4 draws
            model.network.decode = ref_decode
            small = Dataset.collate_fn([dataset[0]] * 4)
            torch.manual_seed(seed_start)
            native = model.sample(*small, "multinomial")
            verified = base_gen.CachedDecoder(model.network, attention, native=ref_decode)
            model.network.decode = verified
            torch.manual_seed(seed_start)
            cached = model.sample(*small, "multinomial")
            if native[0] != cached[0] or native[1] != cached[1]:
                raise ValueError(f"Cached decoder token mismatch for {sid}")
            max_nll_err = float(max(abs(native[2] - cached[2])))
            if max_nll_err > 1e-3:
                raise ValueError(f"Cached decoder NLL mismatch for {sid}: {max_nll_err}")
            checks[sid] = {
                "identical_tokens": True,
                "max_hidden_error": verified.max_hidden_error,
                "max_nll_error": max_nll_err,
            }

            # Sample full budget for this seed
            model.network.decode = base_gen.CachedDecoder(model.network, attention)
            t0 = time.perf_counter()
            for start in range(0, draws, BATCH):
                batch_size = min(BATCH, draws - start)
                torch.manual_seed(seed_start + start // BATCH)
                src = Dataset.collate_fn([dataset[0]] * batch_size)
                inputs, outputs, nlls = model.sample(*src, "multinomial")
                if len(outputs) != batch_size or set(inputs) != {smi}:
                    raise ValueError(f"Batch mismatch for {sid}")
                for offset, (out_smi, nll) in enumerate(zip(outputs, nlls, strict=True), 1):
                    val_nll = float(nll)
                    if not math.isfinite(val_nll):
                        raise ValueError(f"Nonfinite NLL for {sid}")
                    global_draw += 1
                    track_counters[track] = track_counters.get(track, 0) + 1
                    all_rows.append({
                        "draw_id": global_draw,
                        "track": track,
                        "track_draw_id": track_counters[track],
                        "seed_id": sid,
                        "seed_draw_id": start + offset,
                        "raw_smiles": out_smi,
                        "nll": val_nll,
                    })
            elapsed_seed = time.perf_counter() - t0
            checks[sid]["wall_seconds"] = round(elapsed_seed, 2)
            checks[sid]["num_draws"] = draws
            print(f"[{track}] {sid}: {draws} draws in {elapsed_seed:.1f}s", flush=True)

    raw_path = OUT / "raw_generated.csv"
    with tempfile.NamedTemporaryFile(mode="w", dir=OUT, encoding="utf-8", newline="", delete=False) as f:
        tmp = Path(f.name)
        writer = csv.DictWriter(
            f,
            fieldnames=["draw_id", "track", "track_draw_id", "seed_id", "seed_draw_id", "raw_smiles", "nll"],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(all_rows)
    tmp.replace(raw_path)

    seeds_path = OUT / "seeds.csv"
    with tempfile.NamedTemporaryFile(mode="w", dir=OUT, encoding="utf-8", newline="", delete=False) as f:
        tmp = Path(f.name)
        writer = csv.DictWriter(
            f,
            fieldnames=["track", "seed_id", "seed_name", "num_draws", "smiles", "connectivity", "scaffold"],
            lineterminator="\n",
        )
        writer.writeheader()
        for s in seeds:
            writer.writerow({k: s[k] for k in writer.fieldnames})
    tmp.replace(seeds_path)

    meta = {
        "method": "REINVENT4 pretrained Mol2Mol multinomial sampling (identical prior & CachedDecoder to experiment/generative/generate.py)",
        "source_commit": base_gen.COMMIT,
        "prior_file": base_gen.PRIOR,
        "prior_sha256": base_gen.MODEL_SHA,
        "seed_base": SEED_BASE,
        "batch_size": BATCH,
        "temperature": float(model.temperature),
        "total_draws": len(all_rows),
        "track_draws": track_counters,
        "per_seed_checks": checks,
        "total_wall_seconds": round(time.perf_counter() - started, 2),
        "python": sys.version.split()[0],
        "versions": {p: importlib.metadata.version(p) for p in ["torch", "numpy", "rdkit"]},
        "raw_generated_sha256": digest(raw_path),
    }
    (OUT / "generation_meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {len(all_rows)} draws to raw_generated.csv in {meta['total_wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
