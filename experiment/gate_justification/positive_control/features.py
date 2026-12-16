"""관문 하나하나를 양성 대조군과 배경 모집단에 똑같이 적용하기 위한 분자별 값.

여기서 만드는 값은 전부 동결된 코드로 계산한다. 예측 활성은 `model_results/random_forest.joblib`,
유사도는 `full_library/select_features.MORGAN`, 물성은 `screen.descriptors`,
Lipinski는 `ro5_audit/calculate.py`와 같은 네 경계, SCScore는 `synthetic_accessibility/scscore`다.

누수 방지 두 가지를 여기서 처리한다.

  1) 기측정 분자 제외(exclude_known) 단계는 건너뛴다. 대조군은 전부 GlyT1 실측이 있는 분자이므로
     그 단계를 켜면 전원이 1단계에서 사라져 관문 비교 자체가 성립하지 않는다.
  2) 학습 유사도는 자기 자신(같은 ID 또는 같은 표준화 구조)을 뺀 LOO 최근접 유사도로 잰다.
"""
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Lipinski

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(EXP))
# scscore 패키지만 뒤에서 찾는다. 앞에 두면 synthetic_accessibility/screen.py가 experiment/screen.py를 가린다.
sys.path.append(str(EXP / "synthetic_accessibility"))

RDLogger.DisableLog("rdApp.*")

import model as glyt1_model  # noqa: E402
from chemistry import scaffold_smiles  # noqa: E402
from full_library.select_features import MORGAN, chemical_scope  # noqa: E402
from screen import descriptors  # noqa: E402
from scscore.scscore_model import score_smiles as scscore_smiles  # noqa: E402
from cohorts import load_controls  # noqa: E402

RO5_LIMITS = (("MW", 500), ("logP", 5), ("HBD", 5), ("HBA", 10))
ADMET_ENDPOINTS = ("hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB")


def train_reference():
    """학습 분할 213개. 선별에서 최근접 학습 유사도를 재던 바로 그 기준 집합이다."""
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    train = splits[splits.split.eq("train")].sort_values("molecule_id").reset_index(drop=True)
    fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in train.smiles]
    return train.molecule_id.tolist(), train.smiles.tolist(), fps


def bitopertin_reference():
    reference = pd.read_csv(EXP / "full_library/selection/reference.csv").iloc[0]
    mol = Chem.MolFromSmiles(reference.smiles)
    return MORGAN.GetFingerprint(mol), scaffold_smiles(reference.smiles)


def control_features():
    """대조군 305개에 모든 관문 입력값을 붙인다."""
    controls = load_controls()
    smiles = controls.smiles.tolist()
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    if any(mol is None for mol in mols):
        raise ValueError("대조군에 읽을 수 없는 구조가 있다")

    train_ids, train_smiles, train_fps = train_reference()
    ref_fp, ref_scaffold = bitopertin_reference()
    fps = [MORGAN.GetFingerprint(mol) for mol in mols]

    loo_similarity, loo_id, self_excluded = [], [], []
    for key, smile, fp in zip(controls.molecule_key, smiles, fps):
        values = np.array(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
        keep = np.array([i != key and s != smile for i, s in zip(train_ids, train_smiles)])
        self_excluded.append(bool((~keep).any()))
        values = np.where(keep, values, -1.0)
        best = int(values.argmax())
        loo_similarity.append(float(values[best]))
        loo_id.append(train_ids[best])

    table = controls.copy()
    table["chemical_scope"] = [chemical_scope(mol) for mol in mols]
    table["RF"] = joblib.load(EXP / "model_results/random_forest.joblib").predict(
        glyt1_model.fingerprint_matrix(smiles))
    table["in_train_split"] = self_excluded
    table["nearest_train_similarity"] = loo_similarity
    table["nearest_train_id"] = loo_id
    table["bitopertin_similarity"] = DataStructs.BulkTanimotoSimilarity(ref_fp, fps)
    table["scaffold"] = [scaffold_smiles(s) for s in smiles]
    table["same_bitopertin_scaffold"] = table.scaffold.eq(ref_scaffold)
    table = pd.concat([table, pd.DataFrame([descriptors(mol) for mol in mols])], axis=1)
    table["rotatable_bonds"] = [Lipinski.NumRotatableBonds(mol) for mol in mols]
    table["hbd"] = [Lipinski.NumHDonors(mol) for mol in mols]
    table["hba"] = [Lipinski.NumHAcceptors(mol) for mol in mols]
    table["ro5_violations"] = ro5_violations(table)
    table["scscore"] = np.asarray(scscore_smiles(smiles), dtype=float)

    admet = pd.read_csv(HERE / "controls_admet.csv")
    table = table.merge(admet[["molecule_key", *ADMET_ENDPOINTS]], on="molecule_key",
                        how="left", validate="one_to_one")
    if table[list(ADMET_ENDPOINTS)].isna().any().any():
        raise ValueError("대조군 ADMET 값이 비어 있다. admet_controls.py를 먼저 실행한다.")
    return table


def ro5_violations(table):
    counts = np.zeros(len(table), dtype=int)
    for column, limit in zip(("mw_da", "logP", "hbd", "hba"), [v for _, v in RO5_LIMITS]):
        counts += (table[column].to_numpy() > limit).astype(int)
    return counts


def qualified_features():
    """통과군 24,962개. 물성 이후 관문(Lipinski·Veber·ADMET·SCScore)의 배경 모집단이다."""
    pool = pd.read_csv(EXP / "full_library/selection/qualified.csv.gz")
    mols = [Chem.MolFromSmiles(s) for s in pool.smiles]
    pool["rotatable_bonds"] = [Lipinski.NumRotatableBonds(mol) for mol in mols]
    pool["hbd"] = [Lipinski.NumHDonors(mol) for mol in mols]
    pool["hba"] = [Lipinski.NumHAcceptors(mol) for mol in mols]
    pool["ro5_violations"] = ro5_violations(pool)

    scores = pd.read_csv(EXP / "synthetic_accessibility/qualified_scores.csv.gz")
    scores = scores.loc[scores.cohort.eq("chembl"), ["molecule_id", "scscore"]]
    pool = pool.merge(scores, on="molecule_id", validate="one_to_one")

    admet = pd.read_csv(EXP / "admet_full/predictions.csv.gz")
    admet = admet.loc[admet.role.eq("qualified"), ["molecule_id", *ADMET_ENDPOINTS]]
    pool = pool.merge(admet, on="molecule_id", validate="one_to_one")
    if len(pool) != 24962:
        raise ValueError(f"통과군이 24,962개가 아니다: {len(pool)}")
    return pool
