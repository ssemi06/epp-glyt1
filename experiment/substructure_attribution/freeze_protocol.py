"""후보 3개의 예측을 무엇이 끌어올렸는지 묻기 전에, 묻는 방법을 먼저 동결한다.

y-무작위화는 "이 모델이 구조를 읽는가"에 답했다 — 읽는다. 학습 곡선은 "무엇이
모자랐는가"에 답했다 — 골격이 모자랐다. 그런데 이 프로젝트의 중심에 있는 긴장은
아직 그대로다.

    최종 후보 3개는 학습 최근접 유사도 0.306~0.329에 앉아 있다. 학습 자료가
    없는 거리다. 그런데 모델은 이들에게 높은 점수를 줬다. 무엇을 보고 줬는가?

랜덤 포레스트에는 이 질문에 정확히 답할 수 있는 성질이 있다. 트리는 학습 자료에서
**변하는** 특징으로만 가지를 친다. 학습 213개에서 한 번도 켜지지 않은 비트는
학습 내내 상수 0이므로 분기 후보가 될 수 없고, 따라서 그 비트가 켜지든 꺼지든
예측은 **정확히** 같다.

그러므로 후보 분자의 켜진 비트를 둘로 나눌 수 있다.

    읽히는 비트  — 학습에 한 번이라도 나온 비트. 예측에 영향을 줄 수 있다.
    보이지 않는 비트 — 학습에 한 번도 없는 비트. 모델에게 존재하지 않는다.

후보의 신규성(비토퍼틴과 다른 골격)은 바로 두 번째 쪽에 들어 있다. 이 실험은
그 비율을 재고, 읽히는 비트 중 무엇이 실제로 점수를 올렸는지 하나씩 꺼 보며
확인하고, 그 부분구조가 학습의 어떤 분자에서 왔는지까지 따라간다.

동결된 모델을 사후에 해부하는 것이다. 모델도 분할도 후보 순위도 바꾸지 않는다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent

# 자료를 보기 전에 정한다.
TOP_BITS_DECODED = 12          # 분자마다 기여 상위 몇 개를 부분구조로 풀어 쓸 것인가
PRIMARY_READOUT = "readable_on_bit_fraction"
POSITIVE_CONTROL = "CHEMBL1171829"   # 비토퍼틴 — 상위 0.0775%로 회수된 분자
FINALISTS = ["CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903"]


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "attribution.csv").exists():
        raise SystemExit("이미 결과가 있다. 동결은 그 전에만 할 수 있다.")

    splits = pd.read_csv(EXP / "model_results/splits.csv")
    counts = splits.split.value_counts().to_dict()
    finalists = pd.read_csv(EXP / "selection_audit/admet_finalists.csv")
    finalists = finalists[finalists.scenario.eq("fixed")]
    if sorted(finalists.molecule_id) != sorted(FINALISTS):
        raise ValueError("동결하려는 후보 목록이 selection_audit의 최종 3개와 다르다")

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_computing_any_attribution",
        "question": ("The three finalists sit at nearest-training Tanimoto 0.306-0.329, outside "
                     "the chemistry the model was fitted on, yet the frozen Random Forest scored "
                     "them highly. Which substructures carried that score, and are those "
                     "substructures present in the 213 training molecules?"),
        "why": ("Applicability-domain work in this project measured distance to training. It never "
                "asked what the model actually used. A tree can only split on a feature that varies "
                "in training, so a Morgan bit that is off in all 213 training molecules is constant "
                "under fitting, can never be a split, and therefore cannot move the prediction. "
                "That makes the readable/invisible partition exact rather than approximate, and it "
                "makes the novelty of a candidate - which lives in the invisible part - measurable."),
        "design": "declared_post_hoc_dissection_of_a_frozen_model",
        "method": {
            "model": "experiment/model_results/random_forest.joblib, unchanged",
            "features": ("Morgan r=2, 2048 bits, includeChirality=true, exactly as "
                         "model_protocol.json. The same featurizer that produced every score."),
            "occlusion": ("For each ON bit b of a molecule, set bit b to 0, re-predict, and record "
                          "delta_b = prediction(original) - prediction(bit b removed). A positive "
                          "delta means the bit raised the predicted pIC50. Exact, not sampled."),
            "readable_bit": "a bit that is ON in at least one of the 213 training molecules",
            "invisible_bit": "a bit that is OFF in all 213 training molecules",
            "forest_used_bit": ("a bit that appears as a split feature in at least one tree of the "
                                "fitted forest, read from tree_.feature"),
            "bit_decoding": (f"The top {TOP_BITS_DECODED} bits by |delta| per molecule are decoded "
                             "to their atom environments through the generator's bit-info map and "
                             "written as fragment SMILES."),
            "training_provenance": ("For every decoded bit, the number of training molecules "
                                    "carrying it and their pIC50 mean and range are recorded, so a "
                                    "contribution can be traced to the molecules that taught it."),
        },
        "endpoints": {
            "primary": PRIMARY_READOUT,
            "primary_definition": ("ON bits that are readable, divided by ON bits, per molecule. "
                                   "Reported for each finalist, for the positive control, and as a "
                                   "distribution over the frozen train / validation / test splits."),
            "primary_rationale": ("It is the fraction of a molecule's circular environments the "
                                  "model is able to see at all. It needs no approximation and no "
                                  "choice of attribution method."),
            "secondary_declared": [
                "per-bit occlusion delta and its decoded fragment",
                "share of the total positive contribution held by the top bit and the top 3 bits",
                "training provenance of each decoded bit",
                "prediction with every readable bit removed, as the forest's no-information output",
            ],
        },
        "verification_before_reading_results": [
            ("Every invisible bit must have delta exactly 0.0. This follows from the fitting rule "
             "and is checked for all invisible bits of all molecules in scope. A non-zero delta "
             "means the analysis is wrong and the run aborts."),
            ("Occlusion is not additive: the sum of per-bit deltas is not expected to equal the "
             "drop from removing all readable bits at once. The gap is recorded as a diagnostic, "
             "never hidden, and no result is stated as if the deltas summed."),
            ("Bit collisions are real at 2048 bits. The number of distinct atom environments "
             "mapping to each decoded bit is recorded, and a decoded fragment is described as one "
             "of possibly several environments on that bit, never as the bit's unique meaning."),
        ],
        "molecules_in_scope": {
            "finalists": FINALISTS,
            "finalists_source": "experiment/selection_audit/admet_finalists.csv scenario=fixed",
            "positive_control": POSITIVE_CONTROL,
            "positive_control_rationale": ("Bitopertin is held out of every label, was recovered at "
                                           "rank 2,246 of 2,897,798, and sits at nearest-training "
                                           "Tc 0.519. If the readable fraction means anything, it "
                                           "should be higher for bitopertin than for the three "
                                           "finalists at Tc 0.306-0.329."),
            "reference_distribution": "all train, validation and test molecules of the frozen split",
        },
        "populations": {
            "train": int(counts["train"]), "validation": int(counts["validation"]),
            "test": int(counts["test"]), "finalists": len(FINALISTS), "positive_control": 1,
        },
        "prohibitions": [
            "Using any attribution value to score, rank, re-rank, add or drop a candidate.",
            "Re-fitting, re-tuning or re-seeding the forest.",
            "Re-drawing the scaffold split or changing the featurizer.",
            f"Changing TOP_BITS_DECODED after reading any delta.",
            "Changing the primary readout after reading any attribution value.",
            ("Calling a decoded fragment the cause of the prediction. Occlusion measures what the "
             "fitted forest does, not what the chemistry does."),
            ("Reading a high readable fraction as evidence that a candidate is active, or a low one "
             "as evidence that it is inactive. Both are statements about model coverage only."),
        ],
        "limits": ("Only the Random Forest is dissected. It is the frozen selection winner that "
                   "produced every candidate ranking, and it is the only model whose features are "
                   "individually maskable - a D-MPNN learns its own representation, so the same "
                   "occlusion has no equivalent. Nothing here says whether the invisible part of a "
                   "candidate would raise or lower a true measurement; it says the model had no "
                   "access to it."),
        "inputs_sha256": {
            "experiment/model_protocol.json": digest(EXP / "model_protocol.json"),
            "experiment/model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
            "experiment/model_results/random_forest.joblib": digest(
                EXP / "model_results/random_forest.joblib"),
            "experiment/selection_audit/admet_finalists.csv": digest(
                EXP / "selection_audit/admet_finalists.csv"),
            "experiment/positive_control_bitopertin/summary.json": digest(
                EXP / "positive_control_bitopertin/summary.json"),
        },
    }
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"주 읽을거리 {PRIMARY_READOUT} · 상위 {TOP_BITS_DECODED}비트 해독")
    print(f"대상 후보 {', '.join(FINALISTS)} · 양성 대조 {POSITIVE_CONTROL}")
    print(f"학습 {counts['train']} · 검증 {counts['validation']} · 시험 {counts['test']}")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
