"""양성 대조군 세 집단을 한 곳에서 정의한다.

  potent121   개발 305개 중 pIC50 >= 7.5인 강력 억제제 121개. 모델이 학습한 분자다.
  heldout183  보관 실측 183개. 원래 두 모델 어디에도 들어가지 않은 미학습 집단이다.
  bitopertin  임상에서 사람 GlyT1 억제가 확인된 기준 약물 1개.

누수 방지: 121개는 개발 집합에 들어 있으므로 학습 유사도는 자기 자신을 뺀 LOO 값으로 잰다.
RF 예측은 121개에서 학습 내 예측(과적합)이고 183개에서 미학습 예측이므로 늘 따로 집계한다.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]

POTENT_PIC50 = 7.5
COHORTS = ("potent121", "heldout183", "bitopertin")


def load_controls():
    """세 대조군을 molecule_key · cohort · smiles · pIC50 네 열로 모은다."""
    curated = pd.read_csv(EXP / "data/curated.csv")
    potent = curated[curated.pIC50 >= POTENT_PIC50].copy()
    potent = pd.DataFrame({"molecule_key": potent.molecule_id, "cohort": "potent121",
                           "smiles": potent.smiles, "pIC50": potent.pIC50})

    archived = pd.read_csv(EXP / "independent_glyt1_boundary/scored.csv")
    held = pd.DataFrame({"molecule_key": archived.molecule_id, "cohort": "heldout183",
                         "smiles": archived.smiles, "pIC50": archived.pIC50})

    reference = pd.read_csv(EXP / "full_library/selection/reference.csv")
    ref = pd.DataFrame({"molecule_key": reference.molecule_id, "cohort": "bitopertin",
                        "smiles": reference.smiles, "pIC50": pd.NA})

    controls = pd.concat([potent, held, ref], ignore_index=True)
    if len(potent) != 121 or len(held) != 183 or len(ref) != 1:
        raise ValueError(f"대조군 크기가 다르다: {len(potent)} / {len(held)} / {len(ref)}")
    if not controls.molecule_key.is_unique:
        raise ValueError("대조군 ID가 겹친다")
    if archived.in_original_305.any():
        raise ValueError("보관 실측 183개에 개발 305개가 섞여 있다")
    return controls.reset_index(drop=True)
