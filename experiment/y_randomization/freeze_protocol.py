"""라벨을 섞은 모델과 우리 모델을 같은 잣대로 비교하는 기준을 먼저 동결한다.

지금까지의 점검은 전부 "이 모델을 어디까지 믿을 수 있는가"를 물었다. 그런데
한 단계 앞의 질문이 비어 있다.

    이 모델은 구조-활성 관계를 **조금이라도** 배웠는가?

표준적인 답은 y-무작위화(y-randomization)다. 학습 분자의 pIC50 라벨만 서로 섞어
같은 하이퍼파라미터로 다시 학습하고, 그렇게 만든 '아무것도 배울 수 없는 모델'의
성능 분포를 우리 모델의 성능과 비교한다. 우리 성능이 그 분포 안에 들어가면
0.981이라는 시험 MAE는 구조를 읽어서 나온 값이 아니다.

이 설계의 좋은 점이 하나 있다. 학습 라벨을 섞어도 **학습 중앙값은 그대로다**
(같은 값들의 순서만 바뀌므로). 따라서 중앙값 기준선은 귀무분포에서 변하지 않고,
우리 모델과 귀무 모델의 차이는 오직 '구조를 읽는 부분'에서만 나온다.

새 하이퍼파라미터를 고르지 않는다. 분할도 바꾸지 않는다. 후보 순위도 바꾸지 않는다.
선언된 사후 검증이다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent

# 자료를 보기 전에 정한다. 결과를 본 뒤 늘리거나 줄이지 않는다.
PERMUTATIONS = 500
SEED = 20261207
PRIMARY_ENDPOINT = "test_MAE"
ALPHA = 0.05


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "null_distribution.csv").exists():
        raise SystemExit("이미 결과가 있다. 동결은 그 전에만 할 수 있다.")

    splits = pd.read_csv(EXP / "model_results/splits.csv")
    counts = splits.split.value_counts().to_dict()
    panel = pd.read_csv(EXP / "retrospective_enrichment/replay_scores.csv.gz",
                        usecols=["panel", "is_active"])
    panel = panel[panel.panel.eq("random")]

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_fitting_any_permuted_model",
        "question": ("Does the frozen Random Forest read structure at all, or is its held-out "
                     "performance reachable by a model trained on shuffled labels?"),
        "why": ("Every other check in this project asks how far the model can be trusted. This one "
                "asks the prior question - whether there is any signal to trust. Without it, a test "
                "MAE of 0.981 cannot be distinguished from what the split, the fingerprint and the "
                "label distribution give for free."),
        "design": "declared_post_hoc_y_randomization_of_a_frozen_model",
        "null": {
            "what_is_permuted": ("The 213 training-split pIC50 values are permuted among the 213 "
                                 "training molecules. Nothing else changes."),
            "what_is_held_fixed": [
                "The scaffold split and its membership (213 / 46 / 46).",
                "Validation and test labels, which are never touched.",
                "Morgan r=2, 2048 bits, includeChirality=true, exactly as model_protocol.json.",
                "RandomForestRegressor trees=300, min_samples_leaf=2, random_state=20261121.",
                "The retrospective enrichment random panel and its active labels.",
            ],
            "invariant": ("Permuting training labels leaves the training median unchanged, so the "
                          "TrainMedian reference is identical under the null. Any gap between the "
                          "observed model and the null is attributable to reading structure."),
            "permutations": PERMUTATIONS,
            "seed": SEED,
            "generator": "numpy.random.default_rng(seed).permutation applied once per replicate",
        },
        "endpoints": {
            "primary": PRIMARY_ENDPOINT,
            "primary_rationale": ("Test is scaffold-disjoint from training and was frozen before "
                                  "any label was read, so it is the project's generalization claim."),
            "secondary_declared": ["validation_MAE", "test_spearman", "random_panel_AUROC",
                                   "random_panel_EF_1pct"],
            "multiplicity": ("No correction is applied. The primary endpoint is declared here "
                             "before any permuted model is fitted; the secondary endpoints are "
                             "descriptive and are reported with their own p-values uncorrected."),
        },
        "statistic": {
            "lower_is_better": ["validation_MAE", "test_MAE", "test_RMSE"],
            "higher_is_better": ["test_spearman", "random_panel_AUROC", "random_panel_EF_1pct"],
            "p_value": ("One-sided empirical p. For a lower-is-better metric "
                        "p = (1 + #{null <= observed}) / (N + 1); for higher-is-better "
                        "p = (1 + #{null >= observed}) / (N + 1). The +1 counts the observed "
                        "model itself, so p is never zero."),
            "decision": (f"Signal is declared for the primary endpoint when p < {ALPHA}. A result "
                         "inside the null distribution is reported as 'not distinguishable from a "
                         "model trained on shuffled labels', never as evidence of no signal."),
        },
        "observed_from": {
            "model": "experiment/model_results/random_forest.joblib (the frozen selection winner)",
            "metrics": "experiment/model_results/metrics.csv",
            "panel_scores": "experiment/retrospective_enrichment/replay_scores.csv.gz rf_pic50",
            "replay_check": ("Before any permutation, the stored model is used to re-score the "
                             "random panel from parent_connectivity. The re-scored values must "
                             "match the stored rf_pic50 to within 1e-6, otherwise the run aborts."),
        },
        "populations": {
            "train": int(counts["train"]), "validation": int(counts["validation"]),
            "test": int(counts["test"]),
            "random_panel": int(len(panel)), "random_panel_actives": int(panel.is_active.sum()),
        },
        "prohibitions": [
            "Changing the number of permutations after reading any null value.",
            "Changing the primary endpoint after reading any null value.",
            "Re-tuning any hyperparameter, including under the null.",
            "Re-drawing the scaffold split.",
            "Using a permuted model to score, rank or re-rank any candidate.",
            "Reading a null distribution that excludes the observed model as if it included it.",
            "Reporting a p-value above alpha as proof that the model learned nothing.",
        ],
        "limits": ("Chemprop is not permuted: torch and chemprop are not installed in this "
                   "environment, so only the Random Forest - the frozen selection winner that "
                   "produced every candidate ranking - is tested. The screening gate "
                   "'predicted pIC50 >= 6.5' is model-dependent, but re-screening 2.6 M parents "
                   "per replicate is out of reach, so the null is evaluated on the held-out splits "
                   "and the 30,070-molecule enrichment panel only."),
        "inputs_sha256": {
            "experiment/model_protocol.json": digest(EXP / "model_protocol.json"),
            "experiment/model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
            "experiment/model_results/metrics.csv": digest(EXP / "model_results/metrics.csv"),
            "experiment/model_results/random_forest.joblib": digest(
                EXP / "model_results/random_forest.joblib"),
            "experiment/retrospective_enrichment/replay_scores.csv.gz": digest(
                EXP / "retrospective_enrichment/replay_scores.csv.gz"),
        },
    }
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"치환 {PERMUTATIONS}회 · 씨앗 {SEED} · 주 평가지표 {PRIMARY_ENDPOINT} · alpha {ALPHA}")
    print(f"학습 {counts['train']} · 검증 {counts['validation']} · 시험 {counts['test']} · "
          f"회수 패널 {len(panel):,} (활성 {int(panel.is_active.sum())})")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
