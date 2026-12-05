"""Fit and replay the frozen B-6 LightGBM descriptor model."""
import argparse
import gzip
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors


HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
PROTOCOL = HERE / "protocol.json"
COHORT_FILES = {
    "split": "model_results/splits.csv",
    "qualified": "full_library/selection/qualified.csv.gz",
    "patent": "week2_validation/predictions.csv",
}
OUTPUT_FILES = {"split": "split_predictions.csv", "qualified": "qualified_predictions.csv.gz",
                "patent": "patent_predictions.csv"}
SCORE = "lightgbm_pic50"


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_table(frame, path, index=False):
    if path.suffix == ".gz":
        with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                                                    compresslevel=6, mtime=0) as stream:
            frame.to_csv(stream, index=index, lineterminator="\n")
    else:
        frame.to_csv(path, index=index, lineterminator="\n")


def read_table(path):
    return pd.read_csv(path, float_precision="round_trip")


def source_data(plan):
    cohorts = {}
    for group, name in COHORT_FILES.items():
        path = EXP / name
        if sha256(path) != plan["sources_sha256"][name]:
            raise ValueError(f"Archived source changed: {name}")
        columns = ["molecule_id", "smiles"]
        if group == "split":
            columns += ["scaffold", "pIC50", "split"]
        data = pd.read_csv(path, usecols=columns, float_precision="round_trip")[columns]
        cohorts[group] = data.set_index("molecule_id", verify_integrity=True)
    split = cohorts["split"]
    if split.groupby("scaffold", dropna=False).split.nunique().max() != 1:
        raise ValueError("Original scaffold split overlaps")
    labels = pd.concat([split.split,
                        *[pd.Series(name, index=cohorts[name].index) for name in ("qualified", "patent")]])
    if not labels.index.is_unique or labels.value_counts().to_dict() != plan["counts"]:
        raise ValueError("Unexpected cohort size or overlapping molecule IDs")
    return cohorts, labels


def calculate_descriptors(smiles, names):
    functions = [(name, getattr(Descriptors, name)) for name in names]
    values = np.full((len(smiles), len(names)), np.nan)
    for i, (molecule_id, structure) in enumerate(smiles.items()):
        mol = Chem.MolFromSmiles(structure)
        if mol is None:
            raise ValueError(f"RDKit could not parse {molecule_id}")
        for j, (_, calculate) in enumerate(functions):
            try:
                values[i, j] = calculate(mol)
            except (ValueError, RuntimeError, OverflowError, ZeroDivisionError):
                continue
    values[~np.isfinite(values)] = np.nan
    return pd.DataFrame(values, columns=names, index=smiles.index)


def fit_preprocessing(raw, labels):
    train = raw.loc[labels.eq("train")]
    features = pd.DataFrame({
        "train_median": train.median(), "train_min": train.min(), "train_max": train.max(),
        "retained": train.nunique().ge(2),
    }).rename_axis("descriptor")
    for cohort, rows in labels.groupby(labels):
        features[f"missing_{cohort}"] = raw.loc[rows.index].isna().sum()
    return features


def transform(raw, features):
    used = features.loc[features.retained]
    matrix = raw.loc[:, used.index].fillna(used.train_median)
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Non-finite post-imputation values")
    return matrix


def train_model(plan, split, matrix):
    training = split.query("split == 'train'")
    validation = split.query("split == 'validation'")
    train = lgb.Dataset(matrix.loc[training.index], label=training.pIC50)
    target = validation.pIC50.to_numpy()
    candidates = []
    models = {}
    for leaves in plan["num_leaves"]:
        booster = lgb.train({**plan["parameters"], "num_leaves": leaves}, train,
                            num_boost_round=max(plan["rounds"]))
        models[leaves] = booster
        for rounds in plan["rounds"]:
            values = booster.predict(matrix.loc[validation.index], num_iteration=rounds, num_threads=1)
            candidates.append({"num_leaves": leaves, "rounds": rounds,
                               "validation_mae": float(np.mean(np.abs(target - values)))})
    best = min(candidates, key=lambda row: (row["validation_mae"], row["rounds"], row["num_leaves"]))
    chosen = models[best["num_leaves"]]
    table = pd.DataFrame(candidates)
    table["selected"] = table.num_leaves.eq(best["num_leaves"]) & table.rounds.eq(best["rounds"])
    return chosen, table, best


def score(booster, matrix):
    return booster.predict(matrix, num_threads=1, validate_features=True)


def run():
    started = time.perf_counter()
    plan = json.loads(PROTOCOL.read_bytes())
    cohorts, labels = source_data(plan)
    structures = pd.concat([frame.smiles for frame in cohorts.values()])
    raw = calculate_descriptors(structures, plan["descriptors"])
    features = fit_preprocessing(raw, labels)
    matrix = transform(raw, features)
    chosen, grid, best = train_model(plan, cohorts["split"], matrix)
    with tempfile.TemporaryDirectory(dir=HERE) as stage:
        stage = Path(stage)
        path = stage / "booster.txt"
        path.write_text(chosen.model_to_string(num_iteration=best["rounds"]), encoding="utf-8")
        frozen = lgb.Booster(model_str=path.read_text(encoding="utf-8"))
        scores = pd.Series(score(frozen, matrix), index=matrix.index)
        original = chosen.predict(matrix, num_iteration=best["rounds"], num_threads=1)
        if not np.isfinite(scores).all() or not np.array_equal(scores, original):
            raise ValueError("Saved booster did not reproduce selected tree prefix")
        for kind in ("gain", "split"):
            column = "gain" if kind == "gain" else "splits"
            features[column] = pd.Series(frozen.feature_importance(kind), index=frozen.feature_name()).reindex(
                features.index, fill_value=0)
        for name, cohort in cohorts.items():
            result = cohort.copy()
            result[SCORE] = scores.loc[cohort.index]
            write_table(result, stage / OUTPUT_FILES[name], index=True)
        write_table(matrix, stage / "descriptors.csv.gz", index=True)
        write_table(features, stage / "features.csv", index=True)
        write_table(grid, stage / "validation_grid.csv")
        manifest = {"selected": best, "n_selected_trees": frozen.num_trees(), "counts": plan["counts"],
                    "requested_descriptors": len(features), "retained_descriptors": int(features.retained.sum()),
                    "missing_retained_values": int(raw.loc[:, features.index[features.retained]].isna().sum().sum()),
                    "elapsed_seconds": round(time.perf_counter() - started, 3),
                    "runtime": {"python": sys.version.split()[0], "lightgbm": lgb.__version__,
                                "rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "pandas": pd.__version__},
                    "protocol_sha256": sha256(PROTOCOL), "fit_script_sha256": sha256(Path(__file__)),
                    "sources_sha256": plan["sources_sha256"],
                    "outputs_sha256": {f.name: sha256(f) for f in sorted(stage.iterdir())},
                    "checkpoint_replay_max_abs_error": float(np.abs(original - scores).max())}
        path = stage / "model_manifest.json"
        path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in manifest["outputs_sha256"]:
            (stage / name).replace(HERE / name)
        path.replace(HERE / path.name)
    print(json.dumps(manifest, indent=2), flush=True)


def verify():
    plan = json.loads(PROTOCOL.read_bytes())
    manifest = json.loads((HERE / "model_manifest.json").read_bytes())
    for path, expected in [(PROTOCOL, manifest["protocol_sha256"]), (Path(__file__), manifest["fit_script_sha256"]),
                           *[(HERE / p, v) for p, v in manifest["outputs_sha256"].items()]]:
        if sha256(path) != expected:
            raise ValueError(f"Output or support file changed: {path.name}")
    cohorts, labels = source_data(plan)
    matrix = read_table(HERE / "descriptors.csv.gz").set_index("molecule_id", verify_integrity=True)
    features = read_table(HERE / "features.csv").set_index("descriptor", verify_integrity=True)
    frozen = lgb.Booster(model_str=(HERE / "booster.txt").read_text(encoding="utf-8"))
    if (not matrix.index.equals(labels.index) or matrix.columns.tolist() != frozen.feature_name()
            or list(features.index[features.retained]) != frozen.feature_name()
            or not np.isfinite(matrix.to_numpy()).all()):
        raise ValueError("Saved molecular features or IDs disagree")
    pred = pd.Series(score(frozen, matrix), index=matrix.index)
    for name, cohort in cohorts.items():
        saved = read_table(HERE / OUTPUT_FILES[name]).set_index("molecule_id", verify_integrity=True)
        pd.testing.assert_frame_equal(saved[cohort.columns], cohort, check_exact=True)
        np.testing.assert_allclose(pred.loc[cohort.index], saved[SCORE], rtol=0, atol=1e-12)
    # Recompute every training and held-out structure, all patents, and a fixed spread of qualified structures.
    q = cohorts["qualified"]
    controls = pd.concat([cohorts["split"].smiles, cohorts["patent"].smiles,
                          q.iloc[np.linspace(0, len(q)-1, 50, dtype=int)].smiles])
    raw = calculate_descriptors(controls, plan["descriptors"])
    check = fit_preprocessing(raw, labels.loc[controls.index])
    pd.testing.assert_frame_equal(check[["retained", "train_median", "train_min", "train_max"]],
                                  features[["retained", "train_median", "train_min", "train_max"]], check_exact=True)
    np.testing.assert_allclose(transform(raw, features), matrix.loc[controls.index], atol=1e-12, rtol=0)
    print(f"Verified booster on {len(pred):,} archived IDs and recalculated descriptors for {len(controls)} structures.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Replay the selected model and verify archived outputs")
    if parser.parse_args().verify:
        verify()
    else:
        run()
