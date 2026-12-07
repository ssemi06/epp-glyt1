"""동결된 기준과 수정안 01대로 라벨을 섞은 모델을 학습하고 우리 모델과 비교한다."""
import argparse
import json
import sys
import time
from math import ceil
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, roc_auc_score, root_mean_squared_error

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M

PROTOCOL = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
AMENDMENT = json.loads((HERE / "amendment_01.json").read_text(encoding="utf-8"))
AMENDMENT2 = json.loads((HERE / "amendment_02.json").read_text(encoding="utf-8"))
PERMUTATIONS = PROTOCOL["null"]["permutations"]
SEED = PROTOCOL["null"]["seed"]
PRIMARY = PROTOCOL["endpoints"]["primary"]
LOWER = set(PROTOCOL["statistic"]["lower_is_better"])
HIGHER = set(PROTOCOL["statistic"]["higher_is_better"])
ALPHA = 0.05
if f"p < {ALPHA}" not in PROTOCOL["statistic"]["decision"]:
    raise SystemExit("동결된 판정 기준의 alpha가 이 스크립트와 다르다")


def enrichment(scores, active, fraction=0.01):
    """상위 1%에 활성이 몇 배로 몰리는지. 분모는 패널 전체의 활성 비율이다."""
    k = ceil(fraction * len(scores))
    top = np.argsort(-scores, kind="stable")[:k]
    hits = int(active[top].sum())
    return (hits / k) / float(active.mean()), hits, k


def metrics(predictions, panel_scores, panel_active, truth):
    """한 모델의 평가지표 묶음. predictions는 분할 이름 → 예측 배열이다."""
    out = {}
    for name in ("validation", "test"):
        out[f"{name}_MAE"] = float(mean_absolute_error(truth[name], predictions[name]))
        out[f"{name}_RMSE"] = float(root_mean_squared_error(truth[name], predictions[name]))
    out["test_spearman"] = float(spearmanr(truth["test"], predictions["test"]).statistic)
    out["random_panel_AUROC"] = float(roc_auc_score(panel_active, panel_scores))
    ratio, hits, k = enrichment(panel_scores, panel_active)
    out["random_panel_EF_1pct"] = float(ratio)
    out["random_panel_top1pct_hits"] = int(hits)
    out["random_panel_top1pct_k"] = int(k)
    return out


def load_panel():
    """회수 패널을 수정안 01대로 만든다. 지문은 모델의 생성기로 새로 만든다."""
    replay = pd.read_csv(EXP / "retrospective_enrichment/replay_scores.csv.gz", low_memory=False)
    replay = replay[replay.panel.eq("random")].reset_index(drop=True)
    if len(replay) != PROTOCOL["populations"]["random_panel"]:
        raise ValueError("회수 패널이 동결 기록과 다르다")
    smiles = pd.concat([
        pd.read_csv(EXP / "retrospective_enrichment/background.csv.gz",
                    usecols=["molecule_id", "smiles"], low_memory=False),
        pd.read_csv(EXP / "retrospective_enrichment/cohort.csv", usecols=["molecule_id", "smiles"]),
    ]).drop_duplicates("molecule_id").set_index("molecule_id").smiles
    parsed = [Chem.MolFromSmiles(s) for s in replay.molecule_id.map(smiles)]
    keep = [i for i, mol in enumerate(parsed) if mol is not None]
    removed = replay.loc[list(set(range(len(replay))) - set(keep))]
    effect = AMENDMENT["effect"]
    if len(removed) != effect["structures_removed"] or sorted(removed.molecule_id) != effect["removed_ids"]:
        raise ValueError("수정안 01이 기록한 제외 대상과 다르다")
    if removed.is_active.any():
        raise ValueError("수정안 01은 배경 구조만 제외해야 한다")
    generator = M.rdFingerprintGenerator.GetMorganGenerator(
        radius=M.PROTOCOL["random_forest"]["fingerprint_radius"],
        fpSize=M.PROTOCOL["random_forest"]["fingerprint_bits"],
        includeChirality=M.PROTOCOL["random_forest"]["include_chirality"])
    features = np.stack([generator.GetFingerprintAsNumPy(parsed[i]) for i in keep])
    return replay.iloc[keep].reset_index(drop=True), features, len(removed)


def main(smoke=0):
    """smoke > 0이면 치환 수를 줄여 배관만 확인하고 아무 파일도 쓰지 않는다."""
    replicates = smoke or PERMUTATIONS
    started = time.time()
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    parts = {name: splits[splits.split.eq(name)] for name in ("train", "validation", "test")}
    for name in parts:
        if len(parts[name]) != PROTOCOL["populations"][name]:
            raise ValueError(f"{name} 집단이 동결 기록과 다르다")
    truth = {name: parts[name].pIC50.to_numpy(dtype=float) for name in ("validation", "test")}
    features = {name: M.fingerprint_matrix(parts[name].smiles) for name in parts}

    panel, panel_X, dropped = load_panel()
    panel_active = panel.is_active.to_numpy(dtype=bool)
    print(f"회수 패널 {len(panel):,} (제외 {dropped} · 활성 {int(panel_active.sum())}) · "
          f"{time.time() - started:.0f}초", flush=True)

    # 저장된 모델로 패널을 다시 점수화해 기록과 일치하는지 먼저 확인한다.
    stored = joblib.load(EXP / "model_results/random_forest.joblib")
    rescored = stored.predict(panel_X)
    gap = np.abs(rescored - panel.rf_pic50.to_numpy(dtype=float))
    limits = AMENDMENT2["abort_thresholds"]
    disagree = int((gap > AMENDMENT["effect"]["replay_tolerance"]).sum())
    if disagree / len(gap) > limits["max_disagreement_fraction"]:
        raise ValueError(f"저장된 점수와 어긋난 구조가 너무 많다 ({disagree}/{len(gap)})")
    if gap.max() > limits["max_absolute_disagreement_pIC50"]:
        raise ValueError(f"저장된 점수와의 차이가 너무 크다 (최대 {gap.max():.3g})")
    replay_check = {"structures": int(len(gap)), "reproduced_exactly": int(len(gap) - disagree),
                    "disagreeing": disagree, "max_abs_pIC50": float(gap.max()),
                    "disagreeing_ids": sorted(panel.molecule_id[gap > AMENDMENT["effect"]["replay_tolerance"]]),
                    "disagreeing_actives": int(panel.is_active[gap > AMENDMENT["effect"]["replay_tolerance"]].sum())}
    print(f"재현 진단 · {replay_check['reproduced_exactly']:,}/{len(gap):,} 정확히 일치 · "
          f"불일치 {disagree}개 (최대 {gap.max():.3f} pIC50)", flush=True)

    observed = metrics({n: stored.predict(features[n]) for n in ("validation", "test")},
                       rescored, panel_active, truth)
    recorded = pd.read_csv(EXP / "model_results/metrics.csv").set_index(["split", "model"]).MAE
    for name in ("validation", "test"):
        if abs(observed[f"{name}_MAE"] - recorded[(name, "RandomForest")]) > 1e-9:
            raise ValueError(f"{name} MAE가 기록과 다르다")
    median = float(parts["train"].pIC50.median())
    baseline = {name: float(mean_absolute_error(truth[name], np.full(len(truth[name]), median)))
                for name in ("validation", "test")}

    cfg = M.PROTOCOL["random_forest"]
    y_train = parts["train"].pIC50.to_numpy(dtype=float)
    rng = np.random.default_rng(SEED)
    rows = []
    for replicate in range(1, replicates + 1):
        shuffled = rng.permutation(y_train)
        if float(np.median(shuffled)) != median:
            raise ValueError("치환이 학습 중앙값을 바꿨다 — 불변량이 깨졌다")
        forest = RandomForestRegressor(
            n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
            random_state=M.SEED, n_jobs=-1).fit(features["train"], shuffled)
        row = metrics({n: forest.predict(features[n]) for n in ("validation", "test")},
                      forest.predict(panel_X), panel_active, truth)
        row["replicate"] = replicate
        rows.append(row)
        if replicate % 25 == 0:
            print(f"  {replicate}/{replicates} · {time.time() - started:.0f}초", flush=True)
    null = pd.DataFrame(rows)

    summary_rows = []
    for metric in sorted(LOWER | HIGHER):
        values = null[metric].to_numpy(dtype=float)
        seen = observed[metric]
        extreme = int((values <= seen).sum() if metric in LOWER else (values >= seen).sum())
        summary_rows.append({
            "metric": metric, "observed": seen,
            "null_median": float(np.median(values)),
            "null_p5": float(np.percentile(values, 5)),
            "null_p95": float(np.percentile(values, 95)),
            "null_min": float(values.min()), "null_max": float(values.max()),
            "replicates_at_least_as_extreme": extreme,
            "p_value": (1 + extreme) / (replicates + 1),
            "direction": "lower_is_better" if metric in LOWER else "higher_is_better",
        })
    table = pd.DataFrame(summary_rows)
    primary = table[table.metric.eq(PRIMARY)].iloc[0]
    summary = {
        "question": PROTOCOL["question"],
        "status": "completed_under_the_frozen_protocol_and_amendment_01",
        "protocol_sha256": (HERE / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0],
        "amendment_01_sha256": (HERE / "amendment_01.sha256").read_text(encoding="utf-8").split()[0],
        "permutations": replicates,
        "random_panel_scored": int(len(panel)),
        "random_panel_dropped": int(dropped),
        "amendment_02_sha256": (HERE / "amendment_02.sha256").read_text(encoding="utf-8").split()[0],
        "replay_check": replay_check,
        "stored_random_panel_AUROC": float(roc_auc_score(panel_active, panel.rf_pic50)),
        "train_median_pIC50": median,
        "train_median_invariant_under_permutation": True,
        "train_median_MAE": baseline,
        "observed": observed,
        "primary_endpoint": PRIMARY,
        "primary_p_value": float(primary.p_value),
        "alpha": ALPHA,
        "primary_verdict": ("signal_detected" if primary.p_value < ALPHA
                            else "not_distinguishable_from_shuffled_labels"),
        "per_metric": {row["metric"]: {k: v for k, v in row.items() if k != "metric"}
                       for row in summary_rows},
        "runtime_seconds": round(time.time() - started, 1),
    }
    if not smoke:
        null.to_csv(HERE / "null_distribution.csv", index=False)
        table.to_csv(HERE / "null_comparison.csv", index=False)
        (HERE / "summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print()
    print(f"학습 중앙값 기준선 MAE · 검증 {baseline['validation']:.3f} · 시험 {baseline['test']:.3f} "
          f"(치환해도 변하지 않는다)")
    for row in summary_rows:
        print(f"{row['metric']:>22}  관측 {row['observed']:+.4f}  "
              f"귀무 중앙 {row['null_median']:+.4f} "
              f"[{row['null_p5']:+.4f}, {row['null_p95']:+.4f}]  p = {row['p_value']:.4f}")
    print(f"\n주 평가지표 {PRIMARY} · p = {primary.p_value:.4f} → {summary['primary_verdict']}")
    print(f"{time.time() - started:.0f}초")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", type=int, default=0,
                     help="배관 확인용 치환 수. 결과 파일을 쓰지 않는다.")
    main(cli.parse_args().smoke)
