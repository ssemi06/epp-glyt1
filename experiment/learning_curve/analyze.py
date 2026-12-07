"""동결된 기준대로 학습 자료를 줄여 가며 두 갈래의 학습 곡선을 그린다."""
import argparse
import json
import sys
import time
from math import ceil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M

PROTOCOL = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
FRACTIONS = PROTOCOL["fractions"]
REPEATS = PROTOCOL["repeats"]
SEED = PROTOCOL["seed"]
ANCHOR_TOLERANCE = 1e-9
# 파이썬의 문자열 hash는 실행마다 달라지므로 씨앗에 쓰지 않는다.
ARM_CODE = {"molecules": 1, "scaffolds": 2}


def draw_molecules(train, size, rng):
    return rng.choice(train.index.to_numpy(), size=size, replace=False)


def draw_scaffolds(train, size, rng):
    """골격 그룹을 통째로 뽑는다. 목표 분자 수에 처음 도달한 지점에서 멈춘다."""
    groups = train.groupby("scaffold").groups
    order = rng.permutation(sorted(groups))
    chosen, total = [], 0
    for scaffold in order:
        chosen.append(groups[scaffold])
        total += len(groups[scaffold])
        if total >= size:
            break
    return np.concatenate([np.asarray(part) for part in chosen])


def evaluate(forest, features, truth, median):
    out = {}
    for name in ("validation", "test"):
        pred = forest.predict(features[name])
        out[f"{name}_MAE"] = float(mean_absolute_error(truth[name], pred))
        out[f"{name}_median_MAE"] = float(
            mean_absolute_error(truth[name], np.full(len(truth[name]), median)))
        if name == "test":
            out["test_spearman"] = float(spearmanr(truth[name], pred).statistic)
    return out


def main(smoke=0):
    repeats = smoke or REPEATS
    started = time.time()
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    parts = {name: splits[splits.split.eq(name)] for name in ("train", "validation", "test")}
    for name in parts:
        if len(parts[name]) != PROTOCOL["populations"][name]:
            raise ValueError(f"{name} 집단이 동결 기록과 다르다")
    train = parts["train"].reset_index(drop=True)
    truth = {name: parts[name].pIC50.to_numpy(dtype=float) for name in ("validation", "test")}
    features = {name: M.fingerprint_matrix(parts[name].smiles) for name in parts}
    train_X, train_y = features["train"], train.pIC50.to_numpy(dtype=float)

    frozen_test_mae = pd.read_csv(EXP / "model_results/metrics.csv").set_index(
        ["split", "model"]).MAE[("test", "RandomForest")]
    cfg = M.PROTOCOL["random_forest"]

    def fit(indices):
        forest = RandomForestRegressor(
            n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
            random_state=M.SEED, n_jobs=-1).fit(train_X[indices], train_y[indices])
        return evaluate(forest, features, truth, float(np.median(train_y[indices])))

    rows = []
    for arm in PROTOCOL["arms"]:
        if arm == "comparison":
            continue
        draw = draw_molecules if arm == "molecules" else draw_scaffolds
        for fraction in FRACTIONS:
            size = ceil(fraction * len(train))
            for replicate in range(1, repeats + 1):
                rng = np.random.default_rng([SEED, ARM_CODE[arm],
                                             int(fraction * 1000), replicate])
                indices = np.sort(draw(train, size, rng))
                row = fit(indices)
                row.update(arm=arm, fraction=fraction, target_size=size,
                           molecules=len(indices),
                           scaffolds=int(train.scaffold.iloc[indices].nunique()),
                           replicate=replicate)
                rows.append(row)
            print(f"  {arm} {fraction:.1f} · {time.time() - started:.0f}초", flush=True)
    curve = pd.DataFrame(rows)

    full = curve[curve.fraction.eq(1.0)]
    if full.molecules.nunique() != 1 or full.molecules.iloc[0] != len(train):
        raise ValueError("비율 1.0에서 학습 집합 전체가 쓰이지 않았다")
    if (full.test_MAE - frozen_test_mae).abs().max() > ANCHOR_TOLERANCE:
        raise ValueError("비율 1.0이 동결된 시험 MAE를 재현하지 못했다")

    grouped = curve.groupby(["arm", "fraction"])
    summary = grouped.agg(
        molecules=("molecules", "median"), scaffolds=("scaffolds", "median"),
        test_MAE_median=("test_MAE", "median"),
        test_MAE_p10=("test_MAE", lambda s: s.quantile(0.10)),
        test_MAE_p90=("test_MAE", lambda s: s.quantile(0.90)),
        validation_MAE_median=("validation_MAE", "median"),
        test_spearman_median=("test_spearman", "median"),
        test_median_MAE_median=("test_median_MAE", "median"),
    ).reset_index()

    curated = pd.read_csv(EXP / "data/curated.csv")
    replicated = curated[curated.n_measurements > 1].copy()
    replicated["spread"] = replicated.pIC50_max - replicated.pIC50_min
    reproducibility = {
        "molecules": int(len(replicated)),
        "measurements": int(replicated.n_measurements.sum()),
        "spread_median": float(replicated.spread.median()),
        "spread_min": float(replicated.spread.min()),
        "spread_max": float(replicated.spread.max()),
        "half_spread_median": float((replicated.spread / 2).median()),
        "caveat": PROTOCOL["secondary_observation"]["caveat"],
    }

    def at(arm, fraction, column):
        row = summary[summary.arm.eq(arm) & summary.fraction.eq(fraction)]
        return float(row[column].iloc[0])

    slope = {
        arm: {
            "test_MAE_at_20pct": at(arm, 0.2, "test_MAE_median"),
            "test_MAE_at_100pct": at(arm, 1.0, "test_MAE_median"),
            "improvement": at(arm, 0.2, "test_MAE_median") - at(arm, 1.0, "test_MAE_median"),
            "scaffolds_at_20pct": at(arm, 0.2, "scaffolds"),
            "molecules_at_20pct": at(arm, 0.2, "molecules"),
        } for arm in ("molecules", "scaffolds")
    }
    diversity_gap = {
        f"{fraction:.1f}": {
            "molecules_arm_scaffolds": at("molecules", fraction, "scaffolds"),
            "scaffolds_arm_scaffolds": at("scaffolds", fraction, "scaffolds"),
            "molecules_arm_test_MAE": at("molecules", fraction, "test_MAE_median"),
            "scaffolds_arm_test_MAE": at("scaffolds", fraction, "test_MAE_median"),
            "gap": at("scaffolds", fraction, "test_MAE_median")
                   - at("molecules", fraction, "test_MAE_median"),
        } for fraction in FRACTIONS
    }
    out = {
        "question": PROTOCOL["question"],
        "status": "completed_under_the_frozen_protocol",
        "protocol_sha256": (HERE / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0],
        "repeats": repeats, "fractions": FRACTIONS,
        "frozen_test_MAE_reproduced_at_fraction_1": True,
        "frozen_test_MAE": float(frozen_test_mae),
        "slope": slope,
        "diversity_gap_at_matched_fraction": diversity_gap,
        "label_reproducibility": reproducibility,
        "runtime_seconds": round(time.time() - started, 1),
    }
    if not smoke:
        curve.to_csv(HERE / "learning_curve.csv", index=False)
        summary.to_csv(HERE / "curve_summary.csv", index=False)
        (HERE / "summary.json").write_text(
            json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print()
    for arm in ("molecules", "scaffolds"):
        print(f"[{arm}]")
        for fraction in FRACTIONS:
            print(f"  {fraction:.1f} · 분자 {at(arm, fraction, 'molecules'):.0f} "
                  f"골격 {at(arm, fraction, 'scaffolds'):.0f} · "
                  f"시험 MAE {at(arm, fraction, 'test_MAE_median'):.3f} "
                  f"[{at(arm, fraction, 'test_MAE_p10'):.3f}, "
                  f"{at(arm, fraction, 'test_MAE_p90'):.3f}] · "
                  f"중앙값 기준선 {at(arm, fraction, 'test_median_MAE_median'):.3f}")
    print(f"\n라벨 재현성 · 반복 측정 분자 {reproducibility['molecules']}개 · "
          f"범위 중앙값 {reproducibility['spread_median']:.3f} pIC50")
    print(f"{time.time() - started:.0f}초")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", type=int, default=0, help="배관 확인용 반복 수")
    main(cli.parse_args().smoke)
