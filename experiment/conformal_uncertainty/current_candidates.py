"""동결된 분위수를 현재 최종 후보에 적용해 90% 예측구간을 구한다.

frozen.py가 만든 candidate_intervals.csv는 초기 전수 선별의 세 후보를 대상으로 한다.
이후 선별이 갱신되면서 최종 후보가 바뀌었으므로, 같은 보정 집합에서 이미 확정한
분위수 q를 그대로 적용해 현재 후보의 구간을 기록한다.

모델을 다시 학습하지 않고 보정 집합도 건드리지 않는다. frozen_protocol.json의
분할·순서통계량·명목 신뢰수준이 그대로 적용된다. 분산 기반 scaled 방식은 분자별
앙상블 산포가 필요한데 현재 후보에는 보관된 값이 없어 제외하고, 상수 q만으로
정의되는 absolute와 scaffold_absolute만 계산한다.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
METHODS = ("absolute", "scaffold_absolute")
EXTRA = "CHEMBL4545680"  # Chemprop으로 선별·정렬했을 때의 1위. 모델 간 비교용으로 함께 본다.


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    quantiles = pd.read_csv(HERE / "frozen_quantiles.csv")
    quantiles = quantiles[quantiles.method.isin(METHODS)]
    threshold = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))["min_predicted_pIC50"]

    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = finalists[finalists.scenario.eq("fixed")][["molecule_id", "panel_rank", "scaffold"]]
    parents = pd.read_csv(EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz",
                          usecols=["molecule_id", "RF", "Chemprop", "nearest_train_similarity"])
    wanted = list(finalists.molecule_id) + [EXTRA]
    points = parents[parents.molecule_id.isin(wanted)].merge(finalists, on="molecule_id", how="left")
    points["role"] = np.where(points.molecule_id.eq(EXTRA), "chemprop_first", "fixed_admet_finalist")
    if len(points) != len(wanted):
        raise ValueError("현재 후보의 모델 예측값을 모두 찾지 못했다.")

    long = points.melt(id_vars=["molecule_id", "role", "panel_rank", "scaffold", "nearest_train_similarity"],
                       value_vars=["RF", "Chemprop"], var_name="model", value_name="prediction")
    long["model"] = long.model.replace({"RF": "RandomForest"})
    rows = long.merge(quantiles[["model", "method", "unit", "n_calibration", "k", "q"]],
                      on="model", validate="many_to_many")
    rows["lower"] = rows.prediction - rows.q
    rows["upper"] = rows.prediction + rows.q
    rows["width"] = 2 * rows.q
    rows["activity_threshold_pIC50"] = threshold
    rows["threshold_relation"] = np.select(
        [rows.lower.ge(threshold), rows.upper.lt(threshold)],
        ["entirely_at_or_above", "entirely_below"], default="spans_threshold")

    order = ["molecule_id", "role", "panel_rank", "model", "method", "prediction", "lower", "upper",
             "width", "q", "unit", "n_calibration", "k", "activity_threshold_pIC50",
             "threshold_relation", "nearest_train_similarity", "scaffold"]
    rows = rows[order].sort_values(["role", "panel_rank", "molecule_id", "model", "method"])
    rows.to_csv(HERE / "current_candidate_intervals.csv", index=False)

    spans = rows.threshold_relation.eq("spans_threshold").sum()
    summary = {
        "purpose": ("Apply the quantiles frozen in frozen_protocol.json to the candidates the current "
                    "selection returns. No refitting, no change to the calibration split."),
        "nominal_coverage": 0.9,
        "methods_applied": list(METHODS),
        "methods_excluded": {"scaled": "Needs per-molecule ensemble spread, which is not archived "
                                       "for these molecules."},
        "activity_threshold_pIC50": threshold,
        "molecules": sorted(points.molecule_id),
        "intervals": len(rows),
        "intervals_spanning_activity_threshold": int(spans),
        "intervals_entirely_at_or_above": int(rows.threshold_relation.eq("entirely_at_or_above").sum()),
        "intervals_entirely_below": int(rows.threshold_relation.eq("entirely_below").sum()),
        "nearest_train_similarity_range": [float(points.nearest_train_similarity.min()),
                                           float(points.nearest_train_similarity.max())],
        "source_sha256": {
            "frozen_quantiles.csv": digest(HERE / "frozen_quantiles.csv"),
            "frozen_protocol.json": digest(HERE / "frozen_protocol.json"),
            "selection_audit/finalist_decisions.csv": digest(EXP / "selection_audit/finalist_decisions.csv"),
            "screening/protocol.json": digest(EXP / "screening/protocol.json"),
        },
    }
    (HERE / "current_candidate_intervals.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"활성 기준 pIC50 >= {threshold} · 명목 신뢰수준 90%\n")
    show = rows[rows.method.eq("absolute")]
    print(f"{'분자':16s} {'구분':20s} {'모델':14s} {'예측':>7s} {'하한':>7s} {'상한':>7s}  판정")
    for r in show.itertuples(index=False):
        verdict = {"spans_threshold": "기준 포함 — 활성 단정 불가",
                   "entirely_at_or_above": "전 구간 기준 이상",
                   "entirely_below": "전 구간 기준 미만"}[r.threshold_relation]
        print(f"{r.molecule_id:16s} {r.role:20s} {r.model:14s} "
              f"{r.prediction:7.3f} {r.lower:7.3f} {r.upper:7.3f}  {verdict}")
    print(f"\n구간 {len(rows)}개 중 활성 기준을 포함하는 구간 {spans}개")
    print(f"학습 구조와의 최근접 유사도 "
          f"{points.nearest_train_similarity.min():.3f}~{points.nearest_train_similarity.max():.3f}")
    print(f"\n저장: {HERE / 'current_candidate_intervals.csv'}")


if __name__ == "__main__":
    main()
