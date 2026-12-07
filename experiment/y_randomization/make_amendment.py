"""동결 이후, 어떤 치환 모델도 학습하기 전에 발견한 기술적 문제를 수정안으로 기록한다.

동결 기준은 회수 패널 30,070개를 '저장된 구조식에서 다시 지문을 만들어' 점수화한다고
적었다. 그런데 그중 한 구조는 저장된 SMILES가 현재 RDKit에서 다시 읽히지 않는다
(풀러렌 유도체의 방향족 표기를 kekulize할 수 없다). 원래 점수는 전수 선별 단계에서
만들어졌고 그 값은 남아 있지만, 같은 지문을 다시 만들 수 없으므로 치환 모델로는
점수를 매길 수 없다.

관측 모델과 귀무 모델을 **같은 패널 위에서** 비교해야 하므로, 양쪽 모두에서 이 구조를
제외한다. 제외 규칙은 결과와 무관하게 쓴다 — "동결된 지문 생성기로 다시 읽히지 않는
구조". 이 수정안은 치환 모델을 하나도 학습하기 전에 기록했고, 원 동결 기록은 그대로 둔다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
EXP = HERE.parent
TOLERANCE = 1e-6


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if (HERE / "null_distribution.csv").exists():
        raise SystemExit("이미 결과가 있다. 수정안은 그 전에만 기록할 수 있다.")

    replay = pd.read_csv(EXP / "retrospective_enrichment/replay_scores.csv.gz", low_memory=False)
    replay = replay[replay.panel.eq("random")].reset_index(drop=True)
    smiles = pd.concat([
        pd.read_csv(EXP / "retrospective_enrichment/background.csv.gz",
                    usecols=["molecule_id", "smiles"], low_memory=False),
        pd.read_csv(EXP / "retrospective_enrichment/cohort.csv", usecols=["molecule_id", "smiles"]),
    ]).drop_duplicates("molecule_id").set_index("molecule_id").smiles
    mapped = replay.molecule_id.map(smiles)
    if mapped.isna().any():
        raise ValueError("구조식을 찾지 못한 분자가 있다")
    removed = replay[[Chem.MolFromSmiles(s) is None for s in mapped]]

    amendment = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "amends": "decision_protocol.json",
        "amends_sha256": digest(HERE / "decision_protocol.json"),
        "status": "recorded_before_fitting_any_permuted_model",
        "problem": ("The frozen protocol scores the enrichment panel by rebuilding fingerprints "
                    "from stored structures. One stored structure no longer parses with the frozen "
                    "featurizer, so no permuted model can score it."),
        "rule": ("Drop any panel structure that the frozen featurizer cannot read, from both the "
                 "observed model and every permuted model, so that the two are compared on an "
                 "identical panel. The rule is written on parseability alone and does not look at "
                 "any score, label or metric."),
        "source_of_structures": ("molecule_id joined to the smiles column of "
                                 "retrospective_enrichment/background.csv.gz and cohort.csv. The "
                                 "replay's parent_connectivity column is a connectivity form and "
                                 "is not used for featurization."),
        "effect": {
            "panel_before": int(len(replay)),
            "structures_removed": int(len(removed)),
            "panel_after": int(len(replay) - len(removed)),
            "removed_ids": sorted(removed.molecule_id),
            "removed_actives": int(removed.is_active.sum()),
            "actives_after": int(replay.is_active.sum() - removed.is_active.sum()),
            "replay_tolerance": TOLERANCE,
        },
        "consequence": ("The observed enrichment numbers are recomputed on the reduced panel and "
                        "will differ slightly from the figures stored in retrospective_enrichment. "
                        "Both values are reported; the comparison against the null uses the "
                        "reduced panel on both sides."),
        "unchanged": ["The permutation count, seed, primary endpoint and alpha.",
                      "The scaffold split and every model hyperparameter.",
                      "The validation and test populations."],
    }
    text = json.dumps(amendment, indent=2, ensure_ascii=False) + "\n"
    (HERE / "amendment_01.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "amendment_01.json")
    (HERE / "amendment_01.sha256").write_text(f"{sha}  amendment_01.json\n", encoding="utf-8")
    print(f"수정안 기록 {amendment['recorded_utc']}")
    print(f"패널 {amendment['effect']['panel_before']:,} → "
          f"{amendment['effect']['panel_after']:,} · 제외 "
          f"{amendment['effect']['removed_ids']} (활성 {amendment['effect']['removed_actives']})")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
