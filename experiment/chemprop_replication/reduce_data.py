"""동결된 기준대로 Chemprop의 학습 자료를 줄여 가며 두 갈래의 학습 곡선을 그린다."""
import argparse
import json
import sys
import time
from math import ceil
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import RDLogger
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M
from learning_curve.analyze import ARM_CODE, draw_molecules, draw_scaffolds

RDLogger.DisableLog("rdApp.*")
PROTOCOL = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
CFG = PROTOCOL["learning_curve"]
FRACTIONS = CFG["fractions"]
REPEATS = CFG["repeats"]
SEED = CFG["seed"]
ANCHOR_TOLERANCE = 1e-9


def main(smoke=0):
    repeats = smoke or REPEATS
    started = time.time()
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    parts = {name: splits[splits.split.eq(name)] for name in ("train", "validation", "test")}
    for name, want in PROTOCOL["populations"].items():
        if len(parts[name]) != want:
            raise ValueError(f"{name} 집단이 동결 기록과 다르다")
    if ARM_CODE != CFG["arm_codes"]:
        raise ValueError("갈래 부호가 동결 기록과 다르다")
    train = parts["train"].reset_index(drop=True)
    truth = {n: parts[n].pIC50.to_numpy(dtype=float) for n in ("validation", "test")}
    graph = {n: M.graphs(parts[n].smiles) for n in ("validation", "test")}
    frozen_test_mae = pd.read_csv(EXP / "model_results/metrics.csv").set_index(
        ["split", "model"]).MAE[("test", "Chemprop")]
    print(f"그래프 특징화 완료 · {time.time() - started:.0f}초", flush=True)

    def fit(indices):
        subset = train.iloc[indices]
        net, pack, _ = M.fit_chemprop(subset, parts["validation"])
        out = {}
        for name in ("validation", "test"):
            pred = M.graph_predict(net, graph[name], pack["mean"], pack["scale"])
            out[f"{name}_MAE"] = float(mean_absolute_error(truth[name], pred))
            if name == "test":
                out["test_spearman"] = float(spearmanr(truth[name], pred).statistic)
        median = float(np.median(subset.pIC50.to_numpy(dtype=float)))
        out["test_median_MAE"] = float(
            mean_absolute_error(truth["test"], np.full(len(truth["test"]), median)))
        out["best_epoch"] = int(pack["epoch"])
        return out

    rows = []
    for arm in CFG["arms"]:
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
    anchor = float((full.test_MAE - frozen_test_mae).abs().max())
    if anchor > ANCHOR_TOLERANCE:
        raise ValueError(f"비율 1.0이 동결된 시험 MAE를 재현하지 못했다 (차이 {anchor:.3g})")

    summary = curve.groupby(["arm", "fraction"]).agg(
        molecules=("molecules", "median"), scaffolds=("scaffolds", "median"),
        test_MAE_median=("test_MAE", "median"),
        test_MAE_p10=("test_MAE", lambda s: s.quantile(0.10)),
        test_MAE_p90=("test_MAE", lambda s: s.quantile(0.90)),
        validation_MAE_median=("validation_MAE", "median"),
        test_spearman_median=("test_spearman", "median"),
        test_median_MAE_median=("test_median_MAE", "median"),
        best_epoch_median=("best_epoch", "median"),
    ).reset_index()

    def at(arm, fraction, column):
        row = summary[summary.arm.eq(arm) & summary.fraction.eq(fraction)]
        return float(row[column].iloc[0])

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
        "protocol_sha256": (HERE / "decision_protocol.sha256").read_text(
            encoding="utf-8").split()[0],
        "model": "Chemprop D-MPNN, frozen hyperparameters",
        "repeats": repeats, "fractions": FRACTIONS,
        "frozen_test_MAE_reproduced_at_fraction_1": True,
        "anchor_max_abs_difference": anchor,
        "frozen_test_MAE": float(frozen_test_mae),
        "slope": {arm: {"test_MAE_at_20pct": at(arm, 0.2, "test_MAE_median"),
                        "test_MAE_at_100pct": at(arm, 1.0, "test_MAE_median"),
                        "improvement": at(arm, 0.2, "test_MAE_median")
                                       - at(arm, 1.0, "test_MAE_median")}
                  for arm in CFG["arms"]},
        "diversity_gap_at_matched_fraction": diversity_gap,
        "runtime_seconds": round(time.time() - started, 1),
    }
    if not smoke:
        curve.to_csv(HERE / "learning_curve.csv", index=False)
        summary.to_csv(HERE / "curve_summary.csv", index=False)
        (HERE / "learning_curve_summary.json").write_text(
            json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print()
    for arm in CFG["arms"]:
        print(f"[{arm}]")
        for fraction in FRACTIONS:
            print(f"  {fraction:.1f} · 분자 {at(arm, fraction, 'molecules'):.0f} "
                  f"골격 {at(arm, fraction, 'scaffolds'):.0f} · "
                  f"시험 MAE {at(arm, fraction, 'test_MAE_median'):.3f} "
                  f"[{at(arm, fraction, 'test_MAE_p10'):.3f}, "
                  f"{at(arm, fraction, 'test_MAE_p90'):.3f}] · "
                  f"검증 MAE {at(arm, fraction, 'validation_MAE_median'):.3f}")
    print(f"\n{time.time() - started:.0f}초")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", type=int, default=0, help="배관 확인용 반복 수")
    main(cli.parse_args().smoke)
