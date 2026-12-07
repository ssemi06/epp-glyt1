"""동결된 기준대로 Chemprop의 학습 라벨을 500번 섞어 귀무분포를 만든다."""
import argparse
import json
import sys
import time
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M
from y_randomization.analyze import metrics as metric_set

RDLogger.DisableLog("rdApp.*")
PROTOCOL = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
AMENDMENT = json.loads((HERE / "amendment_01.json").read_text(encoding="utf-8"))
REPRODUCTION_TOLERANCE = AMENDMENT["to"]   # 1e-9 → 1e-6, float32 추론에 맞춘 값
CFG = PROTOCOL["y_randomization"]
SEED = CFG["seed"]
PERMUTATIONS = CFG["permutations"]
LOWER_IS_BETTER = ("validation_MAE", "validation_RMSE", "test_MAE", "test_RMSE")
PAIRING_REPLICATES = 5


def load_panel():
    """RF 귀무분포가 쓴 것과 같은 30,069개를 같은 순서로 세운다."""
    replay = pd.read_csv(EXP / "retrospective_enrichment/replay_scores.csv.gz", low_memory=False)
    replay = replay[replay.panel.eq("random")].reset_index(drop=True)
    replay = replay[~replay.molecule_id.isin(CFG["panel"]["excluded"])].reset_index(drop=True)
    if len(replay) != CFG["panel"]["molecules"]:
        raise ValueError("패널 크기가 동결 기록과 다르다")
    smiles = pd.concat([
        pd.read_csv(EXP / "retrospective_enrichment/background.csv.gz",
                    usecols=["molecule_id", "smiles"], low_memory=False),
        pd.read_csv(EXP / "retrospective_enrichment/cohort.csv", usecols=["molecule_id", "smiles"]),
    ]).drop_duplicates("molecule_id").set_index("molecule_id").smiles
    sequence = replay.molecule_id.map(smiles)
    if sequence.isna().any() or any(Chem.MolFromSmiles(s) is None for s in sequence):
        raise ValueError("패널 구조를 읽지 못했다")
    return replay, sequence


def verify_pairing(features, truth, panel_X, panel_active, y_train, replicates):
    """같은 씨앗이 RF가 쓴 것과 같은 치환을 주는지 실제로 확인한다."""
    stored = pd.read_csv(EXP / "y_randomization/null_distribution.csv").set_index("replicate")
    cfg = M.PROTOCOL["random_forest"]
    rng = np.random.default_rng(SEED)
    worst = 0.0
    for replicate in range(1, replicates + 1):
        shuffled = rng.permutation(y_train)
        forest = RandomForestRegressor(
            n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
            random_state=M.SEED, n_jobs=-1).fit(features["train"], shuffled)
        row = metric_set({n: forest.predict(features[n]) for n in ("validation", "test")},
                         forest.predict(panel_X), panel_active, truth)
        for key, value in row.items():
            if key in stored.columns:
                worst = max(worst, abs(value - float(stored.loc[replicate, key])))
    if worst > 1e-9:
        raise ValueError(f"치환열이 RF 실행과 다르다 — 짝이 아니다 (최대 차이 {worst:.3g})")
    return worst


def main(smoke=0):
    import torch

    replicates = smoke or PERMUTATIONS
    started = time.time()
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    parts = {name: splits[splits.split.eq(name)] for name in ("train", "validation", "test")}
    for name, want in PROTOCOL["populations"].items():
        if len(parts[name]) != want:
            raise ValueError(f"{name} 집단이 동결 기록과 다르다")
    truth = {n: parts[n].pIC50.to_numpy(dtype=float) for n in ("validation", "test")}
    y_train = parts["train"].pIC50.to_numpy(dtype=float)
    median = float(parts["train"].pIC50.median())
    baseline = {n: float(mean_absolute_error(truth[n], np.full(len(truth[n]), median)))
                for n in ("validation", "test")}

    replay, panel_smiles = load_panel()
    panel_active = replay.is_active.to_numpy()
    print(f"패널 {len(replay):,} (활성 {int(panel_active.sum())}) · "
          f"{time.time() - started:.0f}초", flush=True)

    # 짝 검증은 Morgan 특징이 필요하다. Chemprop을 하나도 적합하기 전에 한다.
    features = {n: M.fingerprint_matrix(parts[n].smiles) for n in parts}
    panel_X = M.fingerprint_matrix(panel_smiles)
    # 동결 기록의 pairing_verification이 정한 수다.
    gap = verify_pairing(features, truth, panel_X, panel_active, y_train, PAIRING_REPLICATES)
    print(f"짝 검증 통과 — RF 앞선 5개 치환과 최대 차이 {gap:.3g}", flush=True)

    graph = {n: M.graphs(parts[n].smiles) for n in parts}
    panel_graphs = M.graphs(panel_smiles)
    print(f"그래프 특징화 완료 · {time.time() - started:.0f}초", flush=True)

    bundle = torch.load(EXP / "model_results/chemprop.pt", map_location="cpu", weights_only=False)
    frozen = M.graph_model()
    frozen.load_state_dict(bundle["state"])
    observed = metric_set(
        {n: M.graph_predict(frozen, graph[n], bundle["mean"], bundle["scale"])
         for n in ("validation", "test")},
        M.graph_predict(frozen, panel_graphs, bundle["mean"], bundle["scale"]),
        panel_active, truth)
    recorded = pd.read_csv(EXP / "model_results/metrics.csv").set_index(["split", "model"]).MAE
    for name in ("validation", "test"):
        if abs(observed[f"{name}_MAE"] - recorded[(name, "Chemprop")]) > REPRODUCTION_TOLERANCE:
            raise ValueError(f"{name} MAE가 동결 기록과 다르다")
    print(f"동결 Chemprop 재현 · 검증 {observed['validation_MAE']:.6f} · "
          f"시험 {observed['test_MAE']:.6f}", flush=True)

    rng = np.random.default_rng(SEED)
    frame = parts["train"].copy()
    rows = []
    for replicate in range(1, replicates + 1):
        shuffled = rng.permutation(y_train)
        if float(np.median(shuffled)) != median:
            raise ValueError("치환이 학습 중앙값을 바꿨다 — 불변량이 깨졌다")
        frame = frame.assign(pIC50=shuffled)
        net, pack, _ = M.fit_chemprop(frame, parts["validation"])
        row = metric_set(
            {n: M.graph_predict(net, graph[n], pack["mean"], pack["scale"])
             for n in ("validation", "test")},
            M.graph_predict(net, panel_graphs, pack["mean"], pack["scale"]),
            panel_active, truth)
        row["replicate"] = replicate
        row["best_epoch"] = int(pack["epoch"])
        rows.append(row)
        if replicate % 10 == 0 or replicate == replicates:
            print(f"  {replicate}/{replicates} · {time.time() - started:.0f}초", flush=True)
    null = pd.DataFrame(rows)

    # 비교할 지표는 RF 쪽 대조표에서 그대로 읽는다 — 고르지 않는다.
    wanted = sorted(pd.read_csv(EXP / "y_randomization/null_comparison.csv").metric)
    comparison = []
    for metric, value in observed.items():
        if metric not in wanted or metric not in null.columns:
            continue
        values = null[metric].to_numpy(dtype=float)
        extreme = int((values <= value).sum() if metric in LOWER_IS_BETTER
                      else (values >= value).sum())
        comparison.append({
            "metric": metric, "observed": value,
            "null_median": float(np.median(values)),
            "null_p5": float(np.percentile(values, 5)),
            "null_p95": float(np.percentile(values, 95)),
            "null_min": float(values.min()), "null_max": float(values.max()),
            "replicates_at_least_as_extreme": extreme,
            "p_value": (1 + extreme) / (len(values) + 1),
            "lower_is_better": metric in LOWER_IS_BETTER,
        })
    comparison = pd.DataFrame(comparison).sort_values("metric").reset_index(drop=True)
    if sorted(comparison.metric) != wanted:
        raise ValueError("RF와 비교한 지표 집합이 다르다 — 글자 그대로의 반복이 아니다")
    per_metric = comparison.set_index("metric").to_dict(orient="index")
    primary = per_metric[CFG["primary"]]

    out = {
        "question": PROTOCOL["question"],
        "status": "completed_under_the_frozen_protocol",
        "protocol_sha256": (HERE / "decision_protocol.sha256").read_text(
            encoding="utf-8").split()[0],
        "model": "Chemprop D-MPNN (experiment/model_results/chemprop.pt)",
        "permutations": replicates, "seed": SEED,
        "primary_endpoint": CFG["primary"],
        "primary_verdict": ("signal_detected" if primary["p_value"] < CFG["alpha"]
                            else "not_distinguishable_from_shuffled_labels"),
        "paired_with_random_forest": True,
        "pairing_max_abs_difference": gap,
        "observed": observed,
        "train_median_MAE": baseline,
        "per_metric": per_metric,
        "median_best_epoch_under_the_null": float(null.best_epoch.median()),
        "frozen_best_epoch": int(bundle["epoch"]),
        "runtime_seconds": round(time.time() - started, 1),
    }
    if not smoke:
        null.to_csv(HERE / "null_distribution.csv", index=False)
        comparison.to_csv(HERE / "null_comparison.csv", index=False)
        (HERE / "y_randomization_summary.json").write_text(
            json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print()
    for row in comparison.itertuples():
        print(f"{row.metric:<24} 관측 {row.observed:>8.3f} · 귀무 중앙 {row.null_median:>8.3f} "
              f"[{row.null_p5:>7.3f}, {row.null_p95:>7.3f}] · 따라온 모델 "
              f"{row.replicates_at_least_as_extreme:>3}/{replicates} · p = {row.p_value:.3f}")
    print(f"\n{time.time() - started:.0f}초")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", type=int, default=0, help="배관 확인용 치환 수")
    main(cli.parse_args().smoke)
