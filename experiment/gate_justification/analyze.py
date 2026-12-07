"""도킹 이전 각 선별 기준이 무엇을 얼마나 걸렀는지, 그리고 그 근거가 자료로 지지되는지 본다.

세 가지를 따로 센다.

  1) 단계별 제거량 — 순서대로 적용했을 때 각 기준이 떨어뜨린 수.
  2) 기준 고유 기여 — 그 기준만이 떨어뜨리는 수(다른 세 기준은 통과시키는 분자).
     순차 퍼널은 앞 기준이 먼저 걸러내므로, 순서가 바뀌면 "이 기준이 X개를 걸렀다"는
     문장이 통째로 달라진다. 고유 기여는 순서와 무관하다.
  3) 학습 유사도 하한 0.30이 실제로 오차를 가르는가 — 보류한 92개(검증 46 + 시험 46)에서
     최근접 학습 유사도와 절대 오차의 관계를 직접 잰다.

기준값은 전부 동결된 experiment/screening/protocol.json에서 읽는다. 새로 정하지 않는다.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.select_features import MORGAN

RDLogger.DisableLog("rdApp.*")
SECONDARY_EDGES = [0.0, 0.2, 0.3, 0.4, 0.5, 1.0]   # 둥근 소수. 주 비교는 동결된 0.30 하나다.
MODELS = ("TrainMedian", "RandomForest", "Chemprop")
BOOTSTRAP, SEED = 2000, 20261207


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fingerprints(smiles):
    return [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def mae_interval(values, rng):
    draws = [float(np.mean(rng.choice(values, len(values), replace=True)))
             for _ in range(BOOTSTRAP)]
    return float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))


def gate_audit():
    """단계별 제거량과 기준 고유 기여를 이미 동결된 집계에서 읽는다."""
    funnel = pd.read_csv(EXP / "scaffold_quota/screening_funnel.csv")
    orders = pd.read_csv(EXP / "filter_ablation/order_summary.csv")
    orders = orders[orders.cohort.eq("library") & orders.source.eq("all")]

    sequential = []
    rows = funnel.set_index("stage")
    chain = ["unique_external_parents", "predicted_activity", "bitopertin_dissimilarity",
             "nearest_train_support", "physicochemical", "ro5_pass", "ro5_cap3"]
    for before, after in zip(chain[:-1], chain[1:]):
        start = int(rows.loc[before, "unique_parents"])
        end = int(rows.loc[after, "unique_parents"])
        sequential.append({
            "stage": after, "input": start, "output": end, "removed": start - end,
            "removed_fraction_of_input": (start - end) / start,
            "scaffolds_before": int(rows.loc[before, "scaffold_groups"]),
            "scaffolds_after": int(rows.loc[after, "scaffold_groups"]),
        })
    sequential = pd.DataFrame(sequential)

    unique = orders[["gate", "input_parents", "final_parents", "original_first_fail",
                     "first_fail_min", "first_fail_max", "sole_failure"]].copy()
    unique["sole_fraction_of_library"] = unique.sole_failure / unique.input_parents
    unique["attribution_range"] = unique.first_fail_max - unique.first_fail_min
    return sequential, unique


def domain_evidence():
    """학습 유사도 하한 0.30이 보류 자료에서 오차를 실제로 가르는지 본다."""
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    predictions = pd.read_csv(EXP / "model_results/predictions.csv")
    train = splits[splits.split.eq("train")].reset_index(drop=True)
    train_fps = fingerprints(train.smiles)

    # 학습 집합 자체의 LOO 최근접 이웃 유사도 — 문헌이 권하는 자료 기반 문턱의 재료다.
    loo = []
    for index, fingerprint in enumerate(train_fps):
        others = train_fps[:index] + train_fps[index + 1:]
        loo.append(max(DataStructs.BulkTanimotoSimilarity(fingerprint, others)))
    loo = np.array(loo)

    held = predictions[predictions.split.isin(("validation", "test"))].reset_index(drop=True)
    held_fps = fingerprints(held.smiles)
    held["nearest_train_similarity"] = [
        max(DataStructs.BulkTanimotoSimilarity(f, train_fps)) for f in held_fps]
    for model in MODELS:
        held[f"abs_error_{model}"] = (held[model] - held.pIC50).abs()

    rng = np.random.default_rng(SEED)
    gate = 0.30
    primary = {}
    for side, mask in (("below_gate", held.nearest_train_similarity < gate),
                       ("at_or_above_gate", held.nearest_train_similarity >= gate)):
        group = held[mask]
        entry = {"n": int(len(group))}
        for model in MODELS:
            if len(group):
                values = group[f"abs_error_{model}"].to_numpy()
                low, high = mae_interval(values, rng)
                entry[model] = {"MAE": float(values.mean()), "lo95": low, "hi95": high}
            else:
                entry[model] = None
        primary[side] = entry

    bands = []
    for low, high in zip(SECONDARY_EDGES[:-1], SECONDARY_EDGES[1:]):
        mask = (held.nearest_train_similarity >= low) & (
            held.nearest_train_similarity < high if high < 1.0
            else held.nearest_train_similarity <= 1.0)
        group = held[mask]
        entry = {"band": f"[{low:.1f}, {high:.1f})" if high < 1.0 else f"[{low:.1f}, 1.0]",
                 "n": int(len(group))}
        for model in MODELS:
            entry[model] = float(group[f"abs_error_{model}"].mean()) if len(group) else None
        bands.append(entry)

    correlation = {}
    for model in MODELS:
        joint = held[["nearest_train_similarity", f"abs_error_{model}"]].dropna()
        correlation[model] = {
            "spearman": float(joint.corr(method="spearman").iloc[0, 1]),
            "pearson": float(joint.corr(method="pearson").iloc[0, 1]),
        }

    held.to_csv(HERE / "heldout_similarity_error.csv", index=False)
    return loo, held, primary, bands, correlation


def main():
    HERE.mkdir(exist_ok=True)
    rules = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))
    gate = rules["min_nearest_train_similarity"]
    if gate != 0.30:
        raise ValueError("동결된 학습 유사도 하한이 0.30이 아니다.")

    sequential, unique = gate_audit()
    sequential.to_csv(HERE / "sequential_stages.csv", index=False)
    unique.to_csv(HERE / "gate_unique_contribution.csv", index=False)

    loo, held, primary, bands, correlation = domain_evidence()
    percentiles = {f"p{p}": float(np.percentile(loo, p)) for p in (1, 5, 10, 25, 50, 75, 95)}
    below_gate = float((loo < gate).mean())

    summary = {
        "question": ("Gate by gate, what did each pre-docking filter actually remove, and does the "
                     "project's own held-out data support the thresholds that were used?"),
        "status": "declared_post_hoc_audit_of_a_frozen_screen_no_reranking",
        "thresholds_read_from": "experiment/screening/protocol.json (frozen before external predictions)",
        "frozen_thresholds": {
            "min_predicted_pIC50": rules["min_predicted_pIC50"],
            "max_bitopertin_similarity": rules["max_bitopertin_similarity"],
            "min_nearest_train_similarity": gate,
            "max_mw_da": rules["max_mw_da"], "logP": [rules["min_logP"], rules["max_logP"]],
            "max_tpsa_A2": rules["max_tpsa_A2"],
            "min_esol_logS_mol_L": rules["min_esol_logS_mol_L"],
            "max_representatives": rules["max_representatives"],
        },
        "sequential_stages": sequential.to_dict("records"),
        "gate_unique_contribution": unique.to_dict("records"),
        "order_dependence": ("A sequential funnel attributes every rejection to whichever gate comes "
                             "first. Across all 24 orders of the four molecular gates the survivor "
                             "set is identical, but the count credited to a single gate moves by as "
                             "much as the attribution_range column shows. Only sole_failure - the "
                             "parents that no other gate would have caught - is order-free."),
        "applicability_domain": {
            "reference_set": "the 213 training-split parents, Morgan r=2 / 2048 bits / achiral",
            "loo_nearest_neighbour_percentiles": percentiles,
            "training_parents_below_gate": below_gate,
            "note": ("A data-derived domain threshold is normally taken from the training set's own "
                     "leave-one-out nearest-neighbour distances. Reporting where 0.30 falls on that "
                     "distribution says whether the frozen value was strict, permissive or arbitrary."),
        },
        "heldout_error_vs_similarity": {
            "n": int(len(held)),
            "similarity_range": [float(held.nearest_train_similarity.min()),
                                 float(held.nearest_train_similarity.max())],
            "primary_comparison": primary,
            "secondary_bands": bands,
            "correlation": correlation,
            "reading": ("The gate claims that predictions below 0.30 are not worth keeping. The "
                        "direct test is whether held-out error is actually larger below 0.30. "
                        "Held-out molecules are few, so intervals are wide and that width is part "
                        "of the answer."),
        },
        "source_sha256": {
            "experiment/screening/protocol.json": digest(EXP / "screening/protocol.json"),
            "experiment/scaffold_quota/screening_funnel.csv": digest(
                EXP / "scaffold_quota/screening_funnel.csv"),
            "experiment/filter_ablation/order_summary.csv": digest(
                EXP / "filter_ablation/order_summary.csv"),
            "experiment/model_results/predictions.csv": digest(EXP / "model_results/predictions.csv"),
            "experiment/model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
        },
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print("단계별 제거 (순서대로 적용)")
    print(f"{'단계':26s} {'입력':>11s} {'출력':>11s} {'제거':>11s} {'제거율':>7s} {'골격':>18s}")
    for row in sequential.itertuples():
        print(f"{row.stage:26s} {row.input:11,d} {row.output:11,d} {row.removed:11,d} "
              f"{row.removed_fraction_of_input*100:6.2f}% "
              f"{row.scaffolds_before:8,d}→{row.scaffolds_after:<9,d}")
    print("\n기준 고유 기여 (그 기준만 떨어뜨리는 분자 · 순서와 무관)")
    print(f"{'기준':16s} {'고유 제거':>11s} {'라이브러리 대비':>9s} {'순서별 귀속 폭':>22s}")
    for row in unique.itertuples():
        print(f"{row.gate:16s} {row.sole_failure:11,d} {row.sole_fraction_of_library*100:8.2f}% "
              f"{row.first_fail_min:11,d} ~ {row.first_fail_max:<11,d}")
    print(f"\n학습 집합 LOO 최근접 이웃 유사도 (n={len(loo)})")
    print("  " + " · ".join(f"{k} {v:.3f}" for k, v in percentiles.items()))
    print(f"  0.30 미만인 학습 분자 비율 {below_gate*100:.1f}%")
    print(f"\n보류 92개의 최근접 학습 유사도 {held.nearest_train_similarity.min():.3f}~"
          f"{held.nearest_train_similarity.max():.3f}")
    print(f"{'구간':14s} {'n':>4s} " + " ".join(f"{m:>12s}" for m in MODELS))
    for side, entry in primary.items():
        cells = " ".join(f"{entry[m]['MAE']:12.3f}" if entry[m] else f"{'-':>12s}" for m in MODELS)
        print(f"{side:14s} {entry['n']:4d} {cells}")
    for band in bands:
        cells = " ".join(f"{band[m]:12.3f}" if band[m] is not None else f"{'-':>12s}" for m in MODELS)
        print(f"{band['band']:14s} {band['n']:4d} {cells}")
    print("\n유사도와 절대오차의 상관 (음수면 멀수록 오차가 큼)")
    for model, values in correlation.items():
        print(f"  {model:14s} Spearman {values['spearman']:+.3f} · Pearson {values['pearson']:+.3f}")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
