"""Apply the three fixed synthetic-accessibility scores to the archived GlyT1 selections."""
import argparse
import gzip
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Contrib.SA_Score import sascorer
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
EXT = ("drugbank", "coconut", "enamine", "zinc")
TABLE = "qualified_scores.csv.gz"
META = "score_manifest.json"
SCORES = ["scscore", "rascore", "sa_score"]
FIELDS = ["cohort", "molecule_id", "name", "smiles", "scaffold", "qualified_rank", "representative",
          "rf_pic50", "external_connectivity", "new_scaffold_leader", "external_new_scaffold", "b6_top3"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return pd.read_csv(path, keep_default_na=False)


def inputs():
    plan = json.loads((HERE / "protocol.json").read_bytes())
    for f, checksum in plan["input_sha256"].items():
        if digest(EXP / f) != checksum:
            raise ValueError(f"Original screening input changed: {f}")
    chembl = read(EXP / "full_library/selection/qualified.csv.gz").assign(cohort="chembl")
    alt = read(EXP / "model_comparison/b6/scaffold_top3.csv")
    chembl["b6_top3"] = chembl.molecule_id.isin(alt.molecule_id)
    if (chembl.loc[chembl.b6_top3, ["molecule_id", "smiles"]].sort_values("molecule_id").to_numpy()
            != alt[["molecule_id", "smiles"]].sort_values("molecule_id").to_numpy()).any():
        raise ValueError("B-6 alternative structures differ from the original pool")
    gen = read(EXP / "generative/scores.csv").query("qualified").assign(cohort="reinvent")
    generated_sa = gen.set_index("molecule_id").sa_score
    novel = read(EXP / "external_libraries/new_scaffold_leaders.csv")
    if len(novel) != 102 or not novel.scaffold.is_unique:
        raise ValueError("Expected 102 previously selected, distinct new external scaffolds")
    frames = [chembl, gen]
    for cohort in EXT:
        ext = read(EXP / "external_libraries/scored" / cohort / "parents.csv.gz").query("qualified").copy()
        rows = novel[novel.cohort.eq(cohort)]
        actual = ext[ext.source_id.isin(rows.source_id)].sort_values("source_id")
        fields = ["source_id", "smiles", "scaffold"]
        if not np.array_equal(actual[fields], rows.sort_values("source_id")[fields]):
            raise ValueError(f"Prior external new scaffold representatives differ: {cohort}")
        ext["new_scaffold_leader"] = ext.source_id.isin(rows.source_id)
        ext["external_new_scaffold"] = ext.scaffold.isin(novel.scaffold)
        frames.append(ext.rename(columns={"source_id": "molecule_id", "connectivity": "external_connectivity"}))
    ref = read(EXP / "screening/reference.csv").assign(cohort="reference", representative=False)
    frames.append(ref)
    for index, source in enumerate(frames):
        frame = source.rename(columns={"predicted_pIC50": "rf_pic50"})
        frames[index] = frame
        for flag in ("new_scaffold_leader", "external_new_scaffold", "b6_top3"):
            if flag not in frame:
                frame[flag] = False
        for field in ("name", "external_connectivity"):
            if field not in frame:
                frame[field] = ""
    panel = pd.concat([f.reindex(columns=FIELDS) for f in frames], ignore_index=True)
    panel["qualified_rank"] = pd.to_numeric(panel.qualified_rank).astype("Int64")
    if (panel.cohort.value_counts().to_dict() != plan["cohorts"]
            or panel.duplicated(["cohort", "molecule_id"]).any()
            or panel.smiles.isna().any() or panel.smiles.eq("").any()):
        raise ValueError("Invalid input identity or cohort counts")
    for cohort, g in panel[panel.cohort.ne("reference")].groupby("cohort", sort=False):
        ranked = g.sort_values("qualified_rank")
        if (ranked.qualified_rank.tolist() != list(range(1, len(g)+1))
                or ranked[ranked.representative].molecule_id.tolist()
                != ranked.drop_duplicates("scaffold").head(3).molecule_id.tolist()):
            raise ValueError(f"Input rank or original scaffold cap mismatch: {cohort}")
    return panel, generated_sa


def run():
    from rascore.rascore_model import score_smiles as ra
    from scscore.scscore_model import score_smiles as sc
    started = time.monotonic()
    panel, generated_sa = inputs()
    structures = panel[["smiles"]].drop_duplicates().reset_index(drop=True)
    with threadpool_limits(limits=2, user_api="blas"):
        structures["scscore"] = sc(structures.smiles)
        structures["rascore"] = ra(structures.smiles)
    structures["sa_score"] = [sascorer.calculateScore(Chem.MolFromSmiles(s)) for s in structures.smiles]
    if not all(structures[col].between(lo, hi).all() for col, lo, hi in
               (("scscore", 1, 5), ("rascore", 0, 1), ("sa_score", 1, 10))):
        raise ValueError("Invalid model output")
    panel = panel.merge(structures, on="smiles", validate="many_to_one", sort=False)
    original = read(EXP / "generative/lead_profiles.csv")
    original["cohort"] = original.cohort.map({"ChEMBL": "chembl", "generated_release_unmatched": "reinvent"})
    check = original.merge(panel, on=["cohort", "molecule_id", "smiles"], validate="one_to_one", suffixes=("_e1", ""))
    if len(check) != len(original):
        raise ValueError("Missing E-1 checkpoints")
    np.testing.assert_allclose(check.sa_score, check.sa_score_e1, atol=1e-9, rtol=0)
    computed = panel[panel.cohort.eq("reinvent")].set_index("molecule_id")
    delta = (computed.sa_score - generated_sa.loc[computed.index]).abs().max()
    if delta > 1e-9:
        raise ValueError("E-1 generated SA values differ from replay")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp)
        with (stage / TABLE).open("wb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as out:
            panel.to_csv(out, index=False, lineterminator="\n")
        files = [HERE / "protocol.json", Path(__file__), HERE / "rascore/rascore_model.py",
                 HERE / "scscore/scscore_model.py", HERE / "rascore/chembl_fcfp6.npz",
                 HERE / "scscore/model.ckpt-10654.as_numpy.json.gz"]
        meta = {"cohort_rows": panel.cohort.value_counts().to_dict(), "membership_rows": len(panel),
                "distinct_isomeric_smiles": len(structures), "elapsed_seconds": round(time.monotonic()-started, 2),
                "rdkit_version": rdBase.rdkitVersion, "numpy_version": np.__version__, "python": sys.version.split()[0],
                "replayed_generated_sa_rows": len(computed), "e1_max_abs_sa_error": float(delta),
                "support_sha256": {p.relative_to(HERE).as_posix(): digest(p) for p in files},
                "output_sha256": digest(stage / TABLE),
                "rdkit_sa_fragment_weights_sha256": digest(Path(sascorer.__file__).with_name("fpscores.pkl.gz"))}
        (stage / META).write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        for filename in (TABLE, META):
            (stage / filename).replace(HERE / filename)


def verify():
    from rascore.rascore_model import score_smiles as ra
    from scscore.scscore_model import score_smiles as sc
    meta = json.loads((HERE / META).read_bytes())
    if digest(HERE / TABLE) != meta["output_sha256"] or any(
            digest(HERE / p) != h for p, h in meta["support_sha256"].items()):
        raise ValueError("B-5 implementation, protocol or results have changed")
    if digest(Path(sascorer.__file__).with_name("fpscores.pkl.gz")) != meta["rdkit_sa_fragment_weights_sha256"]:
        raise ValueError("RDKit SA fragment weights have changed")
    source, _ = inputs()
    data = pd.read_csv(HERE / TABLE, keep_default_na=False, dtype={"qualified_rank": "str"})
    if not data[["cohort", "molecule_id", "smiles"]].equals(source[["cohort", "molecule_id", "smiles"]]):
        raise ValueError("Source-to-score membership changed")
    special = data.representative | data.b6_top3 | data.new_scaffold_leader | data.cohort.eq("reference")
    sample = pd.concat([data[special], data.iloc[::253]]).drop_duplicates("smiles")
    with threadpool_limits(limits=2, user_api="blas"):
        np.testing.assert_allclose(ra(sample.smiles), sample.rascore, rtol=0, atol=2e-6)
        np.testing.assert_allclose(sc(sample.smiles), sample.scscore, rtol=0, atol=1e-9)
    np.testing.assert_allclose([sascorer.calculateScore(Chem.MolFromSmiles(s)) for s in sample.smiles],
                               sample.sa_score, rtol=0, atol=1e-9)
    print(f"Verified {len(data):,} memberships and three-score replay for {len(sample)} structures.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        verify()
    else:
        run()
