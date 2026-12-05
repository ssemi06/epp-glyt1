"""Split-conformal intervals around the predictions used in the published GlyT1 screen."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
MODELS = ["RandomForest", "Chemprop"]
TARGET = Fraction(9, 10)
CAL_SCAFFOLDS = 9
SPREAD_FLOOR = 0.05
SOURCES = {
    "model_protocol": EXP / "model_protocol.json",
    "model_selection": EXP / "model_results/selection.json",
    "splits": EXP / "model_results/splits.csv",
    "scores": EXP / "model_results/predictions.csv",
    "neighbors": EXP / "feedback/selection_heldout_neighbors.csv",
    "candidates": EXP / "full_library/selection/representatives_all_models.csv",
    "screen_audit": EXP / "full_library/selection/selection_audit.json",
    "screen_protocol": EXP / "screening/protocol.json",
}


def read(path):
    return pd.read_csv(path)


def prepare():
    # Draw on sorted unique scaffolds, without access to outcomes or predictions.
    splits = read(SOURCES["splits"])
    holdout = splits.loc[splits.split.eq("test"), ["molecule_id", "smiles", "scaffold"]].copy()
    seed = json.loads(SOURCES["model_protocol"].read_text(encoding="utf-8"))["seed"]
    scaffold_pool = sorted(holdout.scaffold.unique())
    if len(holdout) != 46 or len(scaffold_pool) != 17 or not splits.molecule_id.is_unique:
        raise ValueError("Original test cohort changed")
    cal = set(np.random.default_rng(seed).permutation(scaffold_pool)[:CAL_SCAFFOLDS])
    holdout["split"] = np.where(holdout.scaffold.isin(cal), "calibration", "test")
    train = splits.loc[splits.split.eq("train")]
    development = splits.loc[splits.split.ne("test")]
    if set(holdout.scaffold) & set(development.scaffold):
        raise ValueError("Held-out scaffolds overlap original fit or validation")

    scores = read(SOURCES["scores"]).query("split == 'test'").drop(columns="split")
    distances = read(SOURCES["neighbors"]).query("split == 'test'")
    if set(holdout.molecule_id) != set(scores.molecule_id) or set(holdout.molecule_id) != set(distances.molecule_id):
        raise ValueError("The test IDs differ between split, archived scores, and training neighbors")
    holdout = holdout.merge(scores, on=["molecule_id", "smiles", "scaffold"], validate="one_to_one")
    if len(holdout) != len(scores):
        raise ValueError("Archived structures differ")
    holdout = holdout.merge(distances[["molecule_id", "nearest_train_id", "nearest_train_similarity"]],
                            on="molecule_id", validate="one_to_one")
    scores_from_neighbor_audit = distances.set_index("molecule_id").loc[holdout.molecule_id, ["pIC50", *MODELS]]
    np.testing.assert_allclose(holdout[["pIC50", *MODELS]], scores_from_neighbor_audit, rtol=0, atol=1e-12)
    holdout = holdout.rename(columns={"pIC50": "observed"})
    candidate = read(SOURCES["candidates"]).sort_values("qualified_rank")
    selected = json.loads(SOURCES["screen_audit"].read_text(encoding="utf-8"))["selected_ids"]
    if candidate.molecule_id.tolist() != selected or not candidate.selected_model.eq("RandomForest").all():
        raise ValueError("Original shortlist or selected model differs")
    candidate = candidate.rename(columns={"predicted_pIC50": "RandomForest", "chemprop_pIC50": "Chemprop"})
    candidate["observed"] = np.nan
    candidate["split"] = "candidate"
    cols = ["molecule_id", "split", "smiles", "scaffold", "nearest_train_similarity", "nearest_train_id", "observed"]
    wide = pd.concat([holdout, candidate], ignore_index=True)
    if (not wide.molecule_id.is_unique or not wide.smiles.is_unique or not wide.nearest_train_id.isin(train.molecule_id).all()
            or not np.isfinite(wide[MODELS]).all().all() or not wide.nearest_train_similarity.between(0, 1).all()):
        raise ValueError("Invalid original points or neighbor data")
    points = wide.melt(id_vars=cols, value_vars=MODELS, var_name="model", value_name="prediction")
    points = points.sort_values(["split", "molecule_id", "model"]).reset_index(drop=True)
    points.to_csv(HERE / "frozen_points.csv", index=False)
    counts = wide.groupby("split").agg(molecules=("molecule_id", "size"), scaffolds=("scaffold", "nunique"))
    protocol = {
        "prediction_target": "pIC50 of human GlyT1 cellular glycine uptake inhibition",
        "nominal_coverage": float(TARGET),
        "points": "Frozen model_results checkpoints and original full-library top three. Training 213; validation 46 used for model selection and Chemprop early stopping.",
        "calibration_split": "Uniformly permute the sorted list of unique original test scaffolds with numpy.default_rng(seed). Put the first nine entire scaffolds in calibration and assess on the other eight. Original test outcomes were reported in prior work; this allocation is blind to outcomes and calibration uses only its own labels.",
        "seed": seed, "calibration_scaffold_count": CAL_SCAFFOLDS, "counts": counts.to_dict(orient="index"),
        "methods": {
            "absolute": "Order statistic of pooled calibration molecule absolute residuals. Interval half-width is q.",
            "scaled": "Order statistic of abs(residual)/max(spread, floor) over calibration molecules. Half-width is q times max(spread, floor). RF spread is tree SD; Chemprop spread is MC-dropout SD. Center remains the archived deterministic prediction.",
            "scaffold_absolute": "Maximum absolute residual per calibration scaffold before ordering. Half-width q targets simultaneous coverage of the members of one future exchangeable scaffold.",
        },
        "order_statistic": "k = ceil((n+1)*0.90), 1-indexed; +infinity if k>n. Compare against closed intervals.",
        "scaled_spread_floor_pIC50": SPREAD_FLOOR,
        "interpretation": "Molecule intervals assume exchangeability of individual scores; molecules cluster in scaffolds and documents. Scaffold maxima require exchangeable scaffolds with comparable membership sampling. The selected external candidates are not a random sample from the holdout, and independent labels for them are unavailable.",
        "reference": "https://doi.org/10.1080/01621459.2017.1307116",
        "source_sha256": {str(path.relative_to(EXP).as_posix()): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in SOURCES.values()},
    }
    (HERE / "frozen_protocol.json").write_text(json.dumps(protocol, indent=2) + "\n", encoding="utf-8")
    return points


def quantile(scores):
    scores = np.sort(np.asarray(scores, dtype=float))
    if not np.isfinite(scores).all() or np.any(scores < 0):
        raise ValueError("Invalid calibration scores")
    rank = math.ceil((len(scores) + 1) * TARGET)
    return rank, float(scores[rank - 1]) if rank <= len(scores) else np.inf


def calibrate(points):
    spread = read(HERE / "spread.csv")
    keys = ["molecule_id", "model"]
    if set(map(tuple, points[keys].to_numpy())) != set(map(tuple, spread[keys].to_numpy())):
        raise ValueError("Spread rows differ from frozen points")
    points = points.merge(spread[[*keys, "spread", "deterministic_prediction"]], on=keys, validate="one_to_one")
    np.testing.assert_allclose(points.deterministic_prediction, points.prediction, rtol=0, atol=1e-5)
    if not np.isfinite(points.spread).all() or (points.spread < 0).any():
        raise ValueError("Nonfinite or negative ensemble dispersion")
    rows, quantiles = [], []
    for model, group in points.groupby("model", sort=False):
        for method in ("absolute", "scaled", "scaffold_absolute"):
            frame = group.drop(columns="deterministic_prediction").copy()
            frame["method"] = method
            frame["scale"] = frame.spread.clip(lower=SPREAD_FLOOR) if method == "scaled" else 1.0
            residuals = (frame.observed - frame.prediction).abs() / frame.scale
            scores = residuals.loc[frame.split.eq("calibration")]
            if method == "scaffold_absolute":
                scores = scores.groupby(frame.loc[scores.index, "scaffold"]).max()
            k, q = quantile(scores)
            frame["q"] = q
            radius = q * frame.scale
            frame["lower"] = frame.prediction - radius
            frame["upper"] = frame.prediction + radius
            frame["width"] = 2 * radius
            frame["covered"] = frame.observed.between(frame.lower, frame.upper).astype("boolean").mask(frame.observed.isna())
            frame["score"] = residuals
            rows.append(frame)
            quantiles.append({"model": model, "method": method, "unit": "scaffold" if method == "scaffold_absolute" else "molecule",
                              "n_calibration": len(scores), "k": k, "q": q})
    result = pd.concat(rows, ignore_index=True)
    result.to_csv(HERE / "intervals.csv", index=False)
    candidates = result.loc[result.split.eq("candidate"), [
        "molecule_id", "model", "method", "nearest_train_similarity", "prediction", "lower", "upper", "width"
    ]].merge(read(SOURCES["candidates"])[["molecule_id", "qualified_rank"]], on="molecule_id", validate="many_to_one")
    activity = json.loads(SOURCES["screen_protocol"].read_text(encoding="utf-8"))["min_predicted_pIC50"]
    candidates["activity_threshold_pIC50"] = activity
    candidates["threshold_relation"] = np.select(
        [candidates.lower.ge(activity), candidates.upper.lt(activity)], ["entirely_at_or_above", "entirely_below"],
        default="spans_threshold",
    )
    rank = candidates.pop("qualified_rank")
    candidates.insert(0, "qualified_rank", rank)
    candidates.sort_values(["qualified_rank", "model", "method"]).to_csv(HERE / "candidate_intervals.csv", index=False)
    pd.DataFrame(quantiles).to_csv(HERE / "frozen_quantiles.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["points", "intervals"], nargs="?", default="intervals")
    args = parser.parse_args()
    points = prepare()
    if args.stage == "intervals":
        calibrate(points)
