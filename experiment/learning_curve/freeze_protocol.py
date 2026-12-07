"""학습 자료를 줄여 가며 성능을 재는 기준을 먼저 동결한다.

이 프로젝트의 학습 집합은 213개다. 적용 범위 감사에서 드러난 문제는 전부 이 수와
이 다양성에서 나온다. 그래서 물어야 할 질문은 하나 더 있다.

    더 많은 자료가 있었다면 나아졌을까? 그렇다면 **어떤** 자료가 더 필요한가?

두 갈래로 나눠 묻는다. 같은 분자 수를 유지하면서 뽑는 방법만 바꾼다.

  · 분자 단위 표본 — 분자를 고르게 뽑는다. "측정이 더 많았다면"에 해당한다.
  · 골격 단위 표본 — 골격 그룹을 통째로 뽑는다. 같은 분자 수에서 골격 수가 더 적다.
    "화학이 덜 다양했다면"에 해당한다.

같은 분자 수에서 두 갈래의 차이가 곧 **골격 다양성의 값**이다. 시험 집합은 학습과
골격이 겹치지 않으므로, 새 골격으로 일반화하는 능력을 직접 재는 셈이다.

하이퍼파라미터를 다시 고르지 않는다. 분할도 바꾸지 않는다. 후보 순위도 바꾸지 않는다.
선언된 사후 분석이다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent

# 자료를 보기 전에 정한다. 결과를 본 뒤 더하거나 빼지 않는다.
FRACTIONS = [0.2, 0.4, 0.6, 0.8, 1.0]
REPEATS = 25
SEED = 20261207
ARMS = ("molecules", "scaffolds")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "learning_curve.csv").exists():
        raise SystemExit("이미 결과가 있다. 동결은 그 전에만 할 수 있다.")

    splits = pd.read_csv(EXP / "model_results/splits.csv")
    train = splits[splits.split.eq("train")]
    curated = pd.read_csv(EXP / "data/curated.csv")
    replicated = curated[curated.n_measurements > 1]

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_fitting_any_reduced_model",
        "question": ("Would more training data have helped, and if so, more measurements or more "
                     "distinct chemistry?"),
        "why": ("The applicability-domain audit showed the frozen screen trusts predictions far "
                "outside the 213 training molecules. Whether that is fixable by collecting more "
                "data, and what kind, is a different question from how well the current model "
                "does, and the project has never asked it."),
        "design": "declared_post_hoc_learning_curve_on_a_frozen_split",
        "arms": {
            "molecules": ("Draw ceil(fraction * 213) training molecules uniformly without "
                          "replacement. Scaffold groups are broken up freely."),
            "scaffolds": ("Draw whole training scaffold groups in random order until the retained "
                          "molecule count first reaches ceil(fraction * 213). Groups are never "
                          "split, so the retained molecule count can overshoot the target and is "
                          "recorded per replicate."),
            "comparison": ("Both arms are plotted against the molecules actually retained. At a "
                           "matched molecule count the scaffolds arm holds fewer distinct "
                           "scaffolds, so the gap between the arms is the value of scaffold "
                           "diversity rather than of sample size."),
        },
        "fractions": FRACTIONS,
        "repeats": REPEATS,
        "seed": SEED,
        "anchor": ("At fraction 1.0 both arms are the full training set, so every replicate must "
                   "reproduce the frozen test MAE exactly. The run aborts if it does not."),
        "held_fixed": [
            "The scaffold split and its membership (213 / 46 / 46).",
            "Validation and test molecules and labels, which are never subsampled.",
            "Morgan r=2, 2048 bits, includeChirality=true, as model_protocol.json.",
            "RandomForestRegressor trees=300, min_samples_leaf=2, random_state=20261121.",
        ],
        "metrics": {
            "test_MAE": "Primary. Test is scaffold-disjoint, so this is generalization to new chemistry.",
            "validation_MAE": "Reported for continuity with model selection.",
            "test_spearman": "Rank agreement, which is what the screen actually uses.",
            "train_median_MAE": ("The constant baseline refit on each subsample. Unlike the "
                                 "y-randomization null this one does move, because a smaller "
                                 "sample has a different median."),
            "retained": "Molecules and distinct scaffolds actually kept, recorded per replicate.",
        },
        "uncertainty": (f"{REPEATS} independent draws per arm per fraction. Reported as the median "
                        "and the 10th-90th percentile across draws, not as a confidence interval "
                        "for a population parameter."),
        "secondary_observation": {
            "what": ("The experimental reproducibility of the labels themselves, as an upper bound "
                     "on what any model could reach."),
            "source": "experiment/data/curated.csv pIC50_min and pIC50_max",
            "molecules_with_more_than_one_measurement": int(len(replicated)),
            "caveat": ("This count is small, so the spread is reported as an observation with its "
                       "n stated, never as an estimated noise floor with an interval."),
        },
        "prohibitions": [
            "Changing the fractions, repeats or seed after reading any curve value.",
            "Re-tuning any hyperparameter at any training size.",
            "Re-drawing the scaffold split.",
            "Using a reduced model to score, rank or re-rank any candidate.",
            "Extrapolating the curve past 213 molecules as if it were a measurement.",
            "Reading the replicate spread of 9 molecules as a noise floor for all 305.",
        ],
        "limits": ("Only the Random Forest is curved: torch and chemprop are not installed in this "
                   "environment. The curve removes training molecules but cannot add any, so it "
                   "says which direction the slope points, not where the curve would level off."),
        "populations": {"train": int(len(train)),
                        "train_scaffolds": int(train.scaffold.nunique()),
                        "validation": int((splits.split == "validation").sum()),
                        "test": int((splits.split == "test").sum())},
        "inputs_sha256": {
            "experiment/model_protocol.json": digest(EXP / "model_protocol.json"),
            "experiment/model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
            "experiment/model_results/metrics.csv": digest(EXP / "model_results/metrics.csv"),
            "experiment/data/curated.csv": digest(EXP / "data/curated.csv"),
        },
    }
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"비율 {FRACTIONS} · 갈래 {ARMS} · 반복 {REPEATS} · 씨앗 {SEED}")
    print(f"학습 {len(train)}개 · 골격 {train.scaffold.nunique()}개")
    print(f"반복 측정이 있는 분자 {len(replicated)}개 (부차 관찰)")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
