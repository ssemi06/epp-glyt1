"""결과를 본 뒤에 더한 기술 통계다. 동결 기준에 없었고, 어떤 판정에도 쓰지 않는다.

동결된 분석은 '읽히는 비트의 비율'과 상위 12비트까지를 정했다. 그 결과를 읽고 나니
한 가지가 더 궁금해졌다 — 점수를 올린 기여가 **흔한 부분구조**에서 왔는가, 아니면
**드문 부분구조**에서 왔는가. 흔한 쪽이라면 그 점수는 GlyT1에 대해 아무것도 말하지
않는다.

이 파일은 동결된 산출물(attribution.csv, coverage.csv, summary.json)을 덮어쓰지
않는다. 별도 파일에 쓰고, 보고서에서도 '사후 기술 통계'로만 인용한다.
"""
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M
from substructure_attribution.analyze import (CONTROL, FINALISTS, fingerprint_with_info,
                                              generator, occlude)

RDLogger.DisableLog("rdApp.*")

# 학습 213개 중 몇 개가 그 비트를 가졌는지로 나눈다.
BUCKETS = [("흔하다 (학습 50% 이상)", 107, 10**9),
           ("중간 (학습 10~106개)", 10, 106),
           ("드물다 (학습 1~9개)", 1, 9),
           ("보이지 않는다 (학습 0개)", 0, 0)]


def main():
    gen = generator()
    forest = joblib.load(EXP / "model_results/random_forest.joblib")
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    train = splits[splits.split.eq("train")].reset_index(drop=True)
    train_bits = np.stack([fingerprint_with_info(gen, s)[1] for s in train.smiles])
    train_count = train_bits.sum(axis=0)
    train_y = train.pIC50.to_numpy(dtype=float)

    finalists = pd.read_csv(EXP / "selection_audit/admet_finalists.csv")
    finalists = finalists[finalists.scenario.eq("fixed")].set_index("molecule_id")
    control = json.loads(
        (EXP / "positive_control_bitopertin/summary.json").read_text(encoding="utf-8"))
    targets = [(mid, finalists.loc[mid, "smiles"], "finalist") for mid in FINALISTS]
    targets.append((CONTROL, control["smiles"], "positive_control"))

    empty = float(forest.predict(np.zeros((1, train_bits.shape[1])))[0])
    rows, out = [], {}
    for mid, smiles, role in targets:
        _, bits, _ = fingerprint_with_info(gen, smiles)
        on = np.flatnonzero(bits)
        delta, base = occlude(forest, bits, on)
        positive = float(delta[delta > 0].sum())
        prevalence = train_count[on]
        shares = {}
        for name, low, high in BUCKETS:
            pick = (prevalence >= low) & (prevalence <= high)
            gained = float(delta[pick & (delta > 0)].sum())
            shares[name] = {
                "bits": int(pick.sum()),
                "positive_contribution": gained,
                "share_of_positive": float(gained / positive) if positive > 0 else 0.0,
            }
            rows.append({"molecule_id": mid, "role": role, "bucket": name,
                         "bits": int(pick.sum()), "positive_contribution": gained,
                         "share_of_positive": shares[name]["share_of_positive"]})
        out[mid] = {
            "role": role, "prediction": base,
            "structural_lift_over_empty_fingerprint": base - empty,
            "sum_positive_delta": positive, "buckets": shares,
        }

    context = {
        "label": "결과를 본 뒤에 더한 기술 통계 — 동결 기준에 없었고 어떤 판정에도 쓰지 않는다",
        "empty_fingerprint_prediction": empty,
        "train_pIC50_mean": float(train_y.mean()),
        "train_pIC50_median": float(np.median(train_y)),
        "screening_gate_pIC50": 6.5,
        "empty_fingerprint_passes_the_screening_gate": bool(empty >= 6.5),
        "note": ("The all-zero fingerprint is not a molecule. It is the forest's output when no "
                 "feature it can read is present, and it sits close to the training mean because "
                 "a regression forest averages leaf values. It is reported to show the size of "
                 "the structural lift, not as a prediction about any compound."),
        "molecules": out,
    }
    (HERE / "posthoc_descriptives.json").write_text(
        json.dumps(context, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    pd.DataFrame(rows).to_csv(HERE / "posthoc_contribution_by_prevalence.csv", index=False)

    print(f"빈 지문 예측 {empty:.3f} · 학습 평균 {train_y.mean():.3f} · "
          f"학습 중앙값 {np.median(train_y):.3f} · 선별 문턱 6.5")
    print(f"빈 지문이 선별 문턱을 통과하는가: {'그렇다' if empty >= 6.5 else '아니다'}")
    print()
    for mid, info in out.items():
        print(f"[{info['role']}] {mid} · 예측 {info['prediction']:.3f} · "
              f"빈 지문 대비 상승 {info['structural_lift_over_empty_fingerprint']:+.3f}")
        for name, _, _ in BUCKETS:
            share = info["buckets"][name]
            print(f"   {name:<24} 비트 {share['bits']:>3}개 · "
                  f"양의 기여의 {share['share_of_positive']:.1%}")


if __name__ == "__main__":
    main()
