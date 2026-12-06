"""알려진 활성 회수율을 '학습 화학과의 거리'로 나눠 보는 기준을 먼저 동결한다.

experiment/retrospective_enrichment는 회수율을 출처(scaffold_test / external_patent)로
갈라 보았다. 여기서는 같은 동결 산출물을 거리로 가른다. 질문은 하나다.

    우리 최종 후보 3개가 앉아 있는 학습 거리에서, 이 모델의 회수율은 얼마인가?

구간 경계는 자료를 보기 전에 정한 둥근 소수이며, 결과를 본 뒤 움직이지 않는다.
새로 학습하거나 새로 점수를 매기지 않는다. 선언된 사후 층화이고 후보 순위를 바꾸지 않는다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
SOURCE = EXP / "retrospective_enrichment"

# 둥근 소수로 미리 자른다. 자료를 본 뒤 조정하지 않는다.
BAND_EDGES = [0.0, 0.3, 0.4, 0.5, 0.6, 1.0]


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "recovery_by_distance.csv").exists():
        raise SystemExit("이미 결과가 있다. 동결은 그 전에만 할 수 있다.")

    parents = pd.read_csv(EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz",
                          usecols=["molecule_id", "nearest_train_similarity"])
    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = sorted(finalists[finalists.scenario.eq("fixed")].molecule_id)
    anchor = parents[parents.molecule_id.isin(finalists)].set_index("molecule_id")
    bitopertin = json.loads((EXP / "positive_control_bitopertin/summary.json")
                            .read_text(encoding="utf-8"))

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_computing_any_band_metric",
        "question": ("At the distance from training chemistry where this project's three finalists "
                     "actually sit, what is the model's recovery rate for known human GlyT1 actives?"),
        "why": ("The existing retrospective_enrichment experiment splits recovery by source. Source "
                "and distance are different things, and the decision the project actually makes - "
                "trusting a prediction for a molecule far from training - depends on distance. This "
                "re-reads the same frozen replay without rescoring anything."),
        "design": "declared_post_hoc_stratification_of_an_existing_frozen_replay",
        "band_edges": BAND_EDGES,
        "band_rule": ("Half-open [lo, hi) on nearest_train_similarity, except the last band which "
                      "closes at 1.0. Edges are round decimals chosen before reading any band "
                      "metric and are not moved afterwards."),
        "distance_variable": ("nearest_train_similarity as already stored in "
                              "retrospective_enrichment/replay_scores.csv.gz - Morgan r=2, 2048 "
                              "bits, includeChirality=False, maximum Tanimoto to any training "
                              "parent. Not recomputed here."),
        "panels": {"primary": "random (30,000 unlabeled ChEMBL background parents)",
                   "secondary": "matched (3,500 property-matched background parents)"},
        "methods": {"primary": "rf_pic50", "secondary": "chemprop_pic50"},
        "metrics": {
            "AUROC": "Rank-based separation of measured actives from unlabeled background inside "
                     "one band. Ties receive average ranks. Reported only when the band holds at "
                     "least 3 actives and at least 30 background structures.",
            "auroc_ci": "Stratified bootstrap over actives and background separately, 2000 "
                        "resamples, percentile 2.5 and 97.5, seed 20261206.",
            "EF_1pct": "k = ceil(0.01 * n_band); hits = measured actives among the top k by score; "
                       "EF = (hits / k) / (n_active / n_band). Reported with k.",
            "cascade_retention": "Fraction of the band's measured actives with passes_cascade true, "
                                 "using the frozen screening gates exactly as stored.",
        },
        "anchors": {
            "finalists": {mid: float(anchor.loc[mid, "nearest_train_similarity"])
                          for mid in finalists},
            "bitopertin_nearest_train_similarity":
                float(bitopertin["training_support"]["nearest_train_similarity"]),
            "note": ("Anchors are read here only to name which band each one falls in. No band edge "
                     "was chosen to place an anchor anywhere."),
        },
        "prohibitions": [
            "Moving a band edge after reading any band metric.",
            "Refitting or rescoring any model.",
            "Recomputing the candidate ranking.",
            "Reading an unlabeled background structure as a measured inactive.",
            "Reporting AUROC for a band below the minimum counts.",
            "Pooling the random and matched panels into one number.",
        ],
        "limits": ("Background activity is unknown, not measured inactive, so AUROC here is "
                   "recovery against unlabeled chemistry. Bands far from training hold few measured "
                   "actives, so their intervals are wide and that width is the result, not a "
                   "nuisance."),
        "inputs_sha256": {
            "experiment/retrospective_enrichment/replay_scores.csv.gz": digest(
                SOURCE / "replay_scores.csv.gz"),
            "experiment/retrospective_enrichment/protocol.json": digest(SOURCE / "protocol.json"),
            "experiment/retrospective_enrichment/cohort.csv": digest(SOURCE / "cohort.csv"),
            "experiment/selection_audit/whole_library_model_comparison/parents.csv.gz": digest(
                EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz"),
        },
    }
    HERE.mkdir(exist_ok=True)
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"구간 경계 {BAND_EDGES}")
    print("최종 후보 학습 최근접 유사도 "
          + " · ".join(f"{m} {v:.3f}" for m, v in protocol['anchors']['finalists'].items()))
    print(f"비토퍼틴 {protocol['anchors']['bitopertin_nearest_train_similarity']}")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
