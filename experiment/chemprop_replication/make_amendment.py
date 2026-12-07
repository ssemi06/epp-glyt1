"""수정안 01 — 동결 재현 허용오차를 float32 추론에 맞게 고친다.

동결 기록에 체크포인트 재현 허용오차를 **1e-9**로 적었다. 이 값은 Random Forest
쪽에서 쓰던 감각을 그대로 옮긴 것이고, 배정밀도 산술에는 맞지만 **float32로 추론하는
신경망에는 맞지 않는다.**

실제로 재어 보니 동결된 `chemprop.pt`는 기록된 지표를 이만큼 재현한다.

    검증 MAE  1.236e-09      검증 RMSE  4.103e-11
    시험 MAE  7.063e-10      시험 RMSE  2.271e-09

최대 2.3e-9이다. 모델도 가중치도 분할도 그대로이며, 차이는 BLAS 커널과 누산 순서에서
나오는 부동소수점 잡음이다. 1e-9이라는 숫자를 잘못 고른 것이지 재현이 실패한 것이
아니다.

허용오차를 **1e-6**으로 고친다. 그래도 여섯 자리까지 일치를 요구하므로 가중치가
바뀌거나 분할이 어긋나면 반드시 걸린다.

**이 수정은 귀무 비교에 아무 영향이 없다.** 관측 모델과 치환 모델 500개를 모두 같은
환경에서 같은 코드로 점수화하므로, 저장된 숫자와의 미세한 차이는 양쪽에 똑같이 들어간다.

**치환 Chemprop을 하나도 학습하기 전에 기록한다.** 원 동결 기록은 덮어쓰지 않는다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent

MEASURED = {"validation_MAE": 1.236e-09, "validation_RMSE": 4.103e-11,
            "test_MAE": 7.063e-10, "test_RMSE": 2.271e-09}
NEW_TOLERANCE = 1e-6


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    if (HERE / "null_distribution.csv").exists():
        raise SystemExit("이미 치환 결과가 있다. 수정안은 그 전에만 기록할 수 있다.")
    protocol = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))

    amendment = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "recorded_before_fitting_any_permuted_chemprop",
        "amends": "decision_protocol.json",
        "amends_sha256": digest(HERE / "decision_protocol.json"),
        "amends_recorded_utc": protocol["recorded_utc"],
        "clause": "environment.checkpoint_reproduction.tolerance",
        "from": 1e-9,
        "to": NEW_TOLERANCE,
        "reason": ("1e-9 was carried over from the double-precision Random Forest checks. The "
                   "D-MPNN infers in float32, where BLAS kernels and accumulation order leave "
                   "noise around 1e-9. The checkpoint does reproduce; the threshold was chosen "
                   "wrongly."),
        "measured_absolute_differences": MEASURED,
        "max_measured": max(MEASURED.values()),
        "effect_on_the_null_comparison": (
            "None. The observed model and all 500 permuted models are scored in this same "
            "environment with the same code, so the offset against the stored numbers enters both "
            "sides identically. The comparison is between models fitted here, not against "
            "stored values."),
        "what_is_not_changed": [
            "The number of permutations, the seed and the permutation scheme.",
            "The primary endpoint, alpha and the metric set.",
            "The pairing verification against the Random Forest null, which passed at 8.88e-16 "
            "and stays at 1e-9.",
            "Any Chemprop hyperparameter, the scaffold split, or the panel.",
        ],
    }
    text = json.dumps(amendment, indent=2, ensure_ascii=False) + "\n"
    (HERE / "amendment_01.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "amendment_01.json")
    (HERE / "amendment_01.sha256").write_text(f"{sha}  amendment_01.json\n", encoding="utf-8")
    print(f"수정안 기록 {amendment['recorded_utc']}")
    print(f"허용오차 1e-9 → {NEW_TOLERANCE:g} · 실측 최대 {amendment['max_measured']:.3g}")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
