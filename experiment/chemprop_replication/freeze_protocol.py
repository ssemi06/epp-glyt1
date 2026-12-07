"""같은 두 검정을 두 번째 모델에 그대로 반복하기 전에 기준을 동결한다.

[y-무작위화](../y_randomization/)와 [학습 곡선](../learning_curve/)은 둘 다 같은 한계를
달고 끝났다 — "Chemprop은 치환하지 못했다. 이 환경에 torch와 chemprop이 없다."

이제 설치했다. 격리된 가상환경(.venvs/chemprop)에 torch 2.15.0+cpu와 chemprop 2.3.1을
깔았고, 동결된 `model_results/chemprop.pt`가 검증 MAE 0.786213 · 시험 MAE 1.062909를
**1e-9 안에서 재현**했다. 처음부터 다시 학습해도 시험 MAE가 **차이 0.0으로** 같다.
학습 1회가 10.5초이므로 치환 500회와 축소 250회가 모두 현실적이다.

그러므로 이 실험은 새 질문을 묻지 않는다. **이미 동결해 둔 두 설계를 두 번째 모델에
글자 그대로 반복한다.** 치환 수, 씨앗, 비율, 반복, 지표, 주 평가지표, 금지사항을
전부 그대로 가져온다. 바뀌는 것은 모델 하나뿐이다.

짝을 맞추는 것이 핵심이다. 같은 씨앗으로 같은 방식으로 뽑으면 **Random Forest가 쓴
것과 글자 그대로 같은 500개의 치환**이 나온다. 그러면 두 귀무분포를 치환 하나하나로
짝지어 읽을 수 있다. 말로만 주장하지 않는다 — 앞선 5개 치환으로 Random Forest를
다시 적합해서 저장된 귀무값과 정확히 일치하는지 확인하고, 어긋나면 중단한다.

한 가지는 두 모델이 다르다는 것을 미리 적어 둔다. Chemprop은 **검증 MAE로 조기
종료**한다(patience 10). 검증 라벨은 섞지 않으므로, 치환 모델도 섞이지 않은 검증
집합을 보고 가장 좋은 에폭을 고를 수 있다. Random Forest에는 이에 해당하는 선택이
없었다. 이것은 귀무 모델에게 **유리하게** 작용하므로, 시험 지표에서 신호를 찾으면
그만큼 더 강한 결과이고, 검증 MAE가 귀무분포 안에 들어가면 그만큼 덜 결정적이다.
설계를 바꾸지 않고 읽는 법만 이렇게 정한다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent

# 앞선 두 실험에서 글자 그대로 가져온다. 새로 고른 값은 하나도 없다.
PERMUTATIONS = 500
SEED = 20261207
PRIMARY_ENDPOINT = "test_MAE"
ALPHA = 0.05
FRACTIONS = [0.2, 0.4, 0.6, 0.8, 1.0]
REPEATS = 25
ARMS = ("molecules", "scaffolds")
PAIRING_CHECK_REPLICATES = 5


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "null_distribution.csv").exists():
        raise SystemExit("이미 결과가 있다. 동결은 그 전에만 할 수 있다.")

    source = {name: json.loads((EXP / name / "decision_protocol.json").read_text(encoding="utf-8"))
              for name in ("y_randomization", "learning_curve")}
    if source["y_randomization"]["null"]["permutations"] != PERMUTATIONS:
        raise ValueError("치환 수가 원 설계와 다르다")
    if source["learning_curve"]["fractions"] != FRACTIONS:
        raise ValueError("비율이 원 설계와 다르다")
    amendment = json.loads((EXP / "y_randomization/amendment_01.json").read_text(encoding="utf-8"))
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    counts = splits.split.value_counts().to_dict()

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_fitting_any_permuted_or_reduced_chemprop",
        "question": ("Do the two frozen checks - y-randomization and the learning curve - give the "
                     "same answers for the D-MPNN as they gave for the Random Forest?"),
        "why": ("Both earlier protocols closed with the same limit: torch and chemprop were absent, "
                "so only the Random Forest could be tested. The environment now has them, the "
                "frozen checkpoint reproduces its recorded metrics to 1e-9, and a fresh fit "
                "reproduces the frozen test MAE exactly, so the limit can be removed rather than "
                "restated."),
        "design": "literal_repetition_of_two_frozen_designs_on_the_second_model",
        "nothing_new_is_chosen": ("Permutation count, seed, primary endpoint, alpha, fractions, "
                                  "repeats, arms, metric set and prohibitions are copied from the "
                                  "two source protocols. Only the model changes."),
        "source_protocols": {
            name: {"sha256": (EXP / name / "decision_protocol.sha256").read_text(
                encoding="utf-8").split()[0], "recorded_utc": body["recorded_utc"]}
            for name, body in source.items()},
        "environment": {
            "interpreter": r"C:\Users\DS\.venvs\chemprop\Scripts\python.exe",
            "isolated_from": "the anaconda base environment, which is left unchanged",
            "torch": "2.15.0+cpu", "chemprop": "2.3.1",
            "checkpoint_reproduction": {
                "validation_MAE": 0.7862127325501831, "test_MAE": 1.0629092807554772,
                "tolerance": 1e-9,
                "note": ("Verified before this protocol was written. A fresh fit under the frozen "
                         "hyperparameters also reproduced the test MAE with difference 0.0."),
            },
            "seconds_per_fit": 10.5,
        },
        "y_randomization": {
            "permutations": PERMUTATIONS, "seed": SEED,
            "primary": PRIMARY_ENDPOINT, "alpha": ALPHA,
            "what_is_permuted": "the 213 training pIC50 values, nothing else",
            "paired_null": ("numpy.random.default_rng(SEED) drawing permutation(y_train) once per "
                            "replicate - the same construction the Random Forest run used on the "
                            "same label vector in the same order, so replicate k is the same "
                            "permutation for both models and the two nulls are paired."),
            "pairing_verification": (
                f"Before any Chemprop model is fitted, the first {PAIRING_CHECK_REPLICATES} "
                "permutations are used to refit the Random Forest and the resulting metrics must "
                "equal the stored y_randomization/null_distribution.csv rows to within 1e-9. "
                "Mismatch aborts the run."),
            "panel": {
                "molecules": amendment["effect"]["panel_after"],
                "actives": amendment["effect"]["actives_after"],
                "excluded": amendment["effect"]["removed_ids"],
                "why": ("The same panel the Random Forest null used, so the two null distributions "
                        "are computed on identical molecules. The excluded structure is a "
                        "background compound the frozen Morgan generator could not read."),
            },
            "early_stopping_asymmetry": (
                "Chemprop stops on validation MAE with patience 10 and the validation labels are "
                "not permuted, so a permuted model may choose a lucky epoch. The Random Forest had "
                "no such selection. This favours the null: signal found on the test metrics is "
                "therefore stronger, and a validation MAE inside the null is less conclusive."),
        },
        "learning_curve": {
            "fractions": FRACTIONS, "repeats": REPEATS, "arms": list(ARMS), "seed": SEED,
            "arm_codes": {"molecules": 1, "scaffolds": 2},
            "anchor": ("At fraction 1.0 both arms are the full training set and must reproduce the "
                       "frozen Chemprop test MAE 1.0629092807554772 to within 1e-9."),
        },
        "populations": {"train": int(counts["train"]), "validation": int(counts["validation"]),
                        "test": int(counts["test"])},
        "prohibitions": [
            "Changing any value copied from the two source protocols.",
            "Re-tuning any Chemprop hyperparameter, including under the null.",
            "Re-drawing the scaffold split.",
            "Using a permuted or reduced model to score, rank or re-rank any candidate.",
            "Re-opening the frozen model selection. RandomForest won on validation MAE under the "
            "frozen tie rule and that decision stands whatever this run reports.",
            "Reporting a p-value above alpha as proof that Chemprop learned nothing.",
            "Overwriting, amending or re-running the two source experiments.",
        ],
        "what_this_cannot_settle": (
            "This cannot decide which model is better. The validation MAE gap that selected the "
            "Random Forest was 0.005 and y-randomization already showed that metric cannot "
            "separate models. Running the same checks on Chemprop tells us whether the second "
            "model reads structure and what it needed, not which model to have picked."),
        "inputs_sha256": {
            "experiment/model_protocol.json": digest(EXP / "model_protocol.json"),
            "experiment/model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
            "experiment/model_results/metrics.csv": digest(EXP / "model_results/metrics.csv"),
            "experiment/model_results/chemprop.pt": digest(EXP / "model_results/chemprop.pt"),
            "experiment/y_randomization/null_distribution.csv": digest(
                EXP / "y_randomization/null_distribution.csv"),
            "experiment/learning_curve/curve_summary.csv": digest(
                EXP / "learning_curve/curve_summary.csv"),
        },
    }
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"치환 {PERMUTATIONS}회 · 비율 {FRACTIONS} · 반복 {REPEATS} · 씨앗 {SEED}")
    print(f"짝 검증 — 앞선 {PAIRING_CHECK_REPLICATES}개 치환으로 RF를 다시 적합해 대조")
    print(f"패널 {protocol['y_randomization']['panel']['molecules']:,}개 "
          f"(활성 {protocol['y_randomization']['panel']['actives']})")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
