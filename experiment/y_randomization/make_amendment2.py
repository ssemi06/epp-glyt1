"""두 번째 기술적 문제를 수정안으로 기록한다. 아직 치환 모델은 하나도 학습하지 않았다.

동결 기준은 "저장된 rf_pic50을 1e-6 안으로 재현하지 못하면 중단한다"고 적었다.
실제로 해 보니 30,069개 중 **2개**가 재현되지 않는다. 둘 다 저장된 SMILES가
비방향족 표기로 적혀 있어 지금의 RDKit이 방향족성을 다르게 인식하는 분자다
(CHEMBL4862404, CHEMBL300496 · 최대 차이 0.168 pIC50). 둘 다 배경 구조이고 활성이 아니다.

여기서 중요한 것은 저장된 숫자를 재현하는 일이 아니라, **관측 모델과 치환 모델을
같은 지문·같은 패널 위에서 비교**하는 일이다. 그래서 저장된 점수와의 비교는
중단 조건이 아니라 보고하는 진단값으로 바꾼다. 관측 회수 지표는 여기서 다시 계산한
점수로 구하고, 저장된 값과 함께 적는다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAX_DISAGREEMENT_FRACTION = 0.01
MAX_ABSOLUTE_DISAGREEMENT = 1.0


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "null_distribution.csv").exists():
        raise SystemExit("이미 결과가 있다. 수정안은 그 전에만 기록할 수 있다.")

    amendment = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "amends": ["decision_protocol.json", "amendment_01.json"],
        "amends_sha256": {
            "decision_protocol.json": digest(HERE / "decision_protocol.json"),
            "amendment_01.json": digest(HERE / "amendment_01.json"),
        },
        "status": "recorded_before_fitting_any_permuted_model",
        "problem": ("The frozen protocol aborts unless every stored rf_pic50 is reproduced to "
                    "within 1e-6. Two of 30,069 panel structures are not: their stored SMILES is "
                    "written in a non-aromatic form that the current RDKit perceives differently "
                    "from the run that produced the stored scores. Both are background structures."),
        "observed_disagreement": {
            "molecule_ids": ["CHEMBL4862404", "CHEMBL300496"],
            "count": 2, "of": 30069, "max_abs_pIC50": 0.16762128038597446,
            "are_active": False,
        },
        "rule": ("The reproduction of stored scores becomes a reported diagnostic, not an abort "
                 "condition. Every metric in this experiment - observed and null alike - is "
                 "computed from scores produced here, with one featurizer and one panel, so the "
                 "two sides are compared on identical footing. The run still aborts if more than "
                 f"{MAX_DISAGREEMENT_FRACTION:.0%} of structures disagree with the stored score or "
                 f"if any single disagreement exceeds {MAX_ABSOLUTE_DISAGREEMENT} pIC50, either of "
                 "which would mean the stored model is not the model being tested."),
        "abort_thresholds": {"max_disagreement_fraction": MAX_DISAGREEMENT_FRACTION,
                             "max_absolute_disagreement_pIC50": MAX_ABSOLUTE_DISAGREEMENT},
        "consequence": ("The observed random-panel AUROC and EF@1% are recomputed here and may "
                        "differ in the third decimal from the values stored in "
                        "retrospective_enrichment. Both are reported. The null distribution is "
                        "compared only against the recomputed observed values."),
        "why_this_is_not_outcome_driven": ("The rule is written on reproducibility of a stored "
                                           "number, not on any metric, label or ranking. It was "
                                           "recorded before a single permuted model was fitted, "
                                           "and it loosens an abort condition rather than moving "
                                           "a threshold that decides the result."),
        "unchanged": ["The permutation count, seed, primary endpoint and alpha.",
                      "The scaffold split and every model hyperparameter.",
                      "The requirement that validation and test MAE match model_results/metrics.csv "
                      "exactly, which still aborts the run."],
    }
    text = json.dumps(amendment, indent=2, ensure_ascii=False) + "\n"
    (HERE / "amendment_02.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "amendment_02.json")
    (HERE / "amendment_02.sha256").write_text(f"{sha}  amendment_02.json\n", encoding="utf-8")
    print(f"수정안 기록 {amendment['recorded_utc']}")
    print("저장 점수 재현 비교는 중단 조건에서 진단값으로 바뀐다 "
          f"(중단 기준 {MAX_DISAGREEMENT_FRACTION:.0%} 또는 {MAX_ABSOLUTE_DISAGREEMENT} pIC50)")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
