"""Rebuild the E-3 baseline using the two archived ChEMBL37 score files per shard."""
import gzip
import hashlib
import io
import json
import sqlite3
import zlib
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
LEVELS = (0, 5, 25, 50, 75, 95, 100)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_scores(path, record, columns):
    data = (path / record["file"]).read_bytes()
    if digest(data) != record["sha256"]:
        raise ValueError(f"Score shard checksum mismatch: {record['file']}")
    with gzip.open(io.BytesIO(data)) as handle:
        return pd.read_csv(handle, usecols=columns, keep_default_na=False)


def quantiles(values, prefix):
    values = np.asarray(values, dtype=float)
    if not np.isfinite(values).all():
        raise ValueError(f"Missing or non-finite {prefix} score in eligible cohort")
    qs = np.percentile(values, LEVELS) if len(values) else [np.nan] * len(LEVELS)
    return {f"{prefix}_p{q:02d}": float(v) for q, v in zip(LEVELS, qs)}


def build():
    library = EXP / "full_library"
    gate_dir = EXP / "filter_ablation/library"
    gate_manifest = json.loads((gate_dir / "manifest.json").read_bytes())
    database = gate_dir / gate_manifest["gate_cache_file"]
    if digest(database.read_bytes()) != gate_manifest["gate_cache_sha256"]:
        raise ValueError("ChEMBL parent gate cache has changed")
    rf_path = library / "results/score_manifest.json"
    cp_path = library / "chemprop_results/chemprop_manifest.json"
    rf = json.loads(rf_path.read_bytes())
    cp = json.loads(cp_path.read_bytes())
    if cp["source_manifest_sha256"] != digest(rf_path.read_bytes()):
        raise ValueError("Chemprop scores do not reference this RF manifest")
    stages = {name: (Counter(), [], []) for name in ("eligible", "qualified")}
    with sqlite3.connect(database.as_uri() + "?mode=ro", uri=True) as db:
        for rs, cs in zip(rf["shards"], cp["shards"], strict=True):
            rsha, gsha, blob = db.execute(
                "select score_sha,gate_sha,flags from shards where name=?", (rs["file"],)
            ).fetchone()
            data = zlib.decompress(blob)
            if rsha != rs["sha256"] or cs["signature"]["source_sha256"] != rsha or digest(data) != gsha:
                raise ValueError(f"Parent gate or score archive mismatch: {rs['file']}")
            flags = np.frombuffer(data, dtype=np.uint8)
            r = read_scores(rf_path.parent, rs, ["molecule_id", "scaffold", "predicted_pIC50"])
            c = read_scores(cp_path.parent, cs, ["molecule_id", "chemprop_pIC50", "chemprop_status"])
            if len(r) != len(flags) or not r.molecule_id.equals(c.molecule_id):
                raise ValueError(f"Score row mismatch: {rs['file']}")
            for stage, mask in (("eligible", flags != 255), ("qualified", flags == 15)):
                counts, rvalues, cvalues = stages[stage]
                if (c.loc[mask, "chemprop_status"] != "scored").any() or (r.loc[mask, "scaffold"] == "").any():
                    raise ValueError(f"Incomplete eligible score or scaffold: {rs['file']}")
                counts.update(r.loc[mask, "scaffold"])
                rvalues.append(r.loc[mask, "predicted_pIC50"].to_numpy(dtype=float))
                cvalues.append(c.loc[mask, "chemprop_pIC50"].to_numpy(dtype=float))
    archived = pd.read_csv(library / "selection/diversity.csv").set_index("stage")
    rows = []
    for stage, (counts, rvalues, cvalues) in stages.items():
        total = sum(counts.values())
        target = archived.loc[{"eligible": "unique_external_parents", "qualified": "qualifying_parents"}[stage]]
        if (total, len(counts)) != (target.molecules, target.scaffold_groups):
            raise ValueError(f"ChEMBL {stage} counts differ from independent release summary")
        rows.append(dict(stage=stage, parents=total, scaffolds=len(counts),
                         scaffold_size_frequencies=sorted(Counter(counts.values()).items()),
                         **quantiles(np.concatenate(rvalues), "rf"),
                         **quantiles(np.concatenate(cvalues), "chemprop")))
    out = dict(rf_manifest_sha256=digest(rf_path.read_bytes()), chemprop_manifest_sha256=digest(cp_path.read_bytes()),
               gate_cache_sha256=gate_manifest["gate_cache_sha256"], shards=len(rf["shards"]), stages=rows)
    (HERE / "chembl_baseline.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print([(r["stage"], r["parents"], r["scaffolds"]) for r in rows])


if __name__ == "__main__":
    build()
