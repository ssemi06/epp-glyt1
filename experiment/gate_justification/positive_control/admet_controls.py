"""양성 대조군 305개의 ADMET-AI 값을 계산해 저장한다.

제출본의 ADMET는 통과군 24,962개와 비토퍼틴에만 계산돼 있다. 고정 ADMET 다섯 관문을
양성 대조군에 적용하려면 같은 앙상블로 계산한 값이 있어야 하므로 여기서 대조군만 추가한다.

admet-ai는 RDKit을 2026.9.2로 올리므로 제출본 재현이 깨진다. 따라서 저장소 바로 위
`.venv-admet`(또는 EPP_ADMET_PYTHON)의 인터프리터를 subprocess로 불러 쓴다.
비토퍼틴을 함께 계산해 제출본에 저장된 값과 일치하는지 확인한다 — 같은 앙상블·같은 가중치라는
증거이며, 일치하지 않으면 중단한다.

    python -X utf8 experiment/gate_justification/positive_control/admet_controls.py
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cohorts import EXP, load_controls  # noqa: E402

OUTPUT = HERE / "controls_admet.csv"
GATE_ENDPOINTS = ("hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB")
CHUNK = 64

BRIDGE = r"""
import json, sys
from admet_ai import ADMETModel
smiles = json.loads(sys.stdin.read())
m = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
p = m.predict(smiles=smiles)
rows = [p.iloc[i].to_dict() for i in range(len(smiles))] if hasattr(p, "iloc") else [p]
sys.stdout.write("@@ADMET@@" + json.dumps([{k: float(v) for k, v in r.items()} for r in rows]))
"""


def admet_python():
    override = os.environ.get("EPP_ADMET_PYTHON")
    if override:
        return Path(override) if Path(override).is_file() else None
    for rel in (".venv-admet/Scripts/python.exe", ".venv-admet/bin/python"):
        candidate = EXP.parents[1] / rel
        if candidate.is_file():
            return candidate
    return None


def predict(executable, smiles):
    environment = dict(os.environ, PYTHONUTF8="1", PYTHONIOENCODING="utf-8")
    rows = []
    for start in range(0, len(smiles), CHUNK):
        batch = smiles[start:start + CHUNK]
        proc = subprocess.run([str(executable), "-X", "utf8", "-c", BRIDGE],
                              input=json.dumps(batch), capture_output=True,
                              text=True, encoding="utf-8", env=environment)
        marker = proc.stdout.find("@@ADMET@@")
        if marker < 0:
            raise RuntimeError(f"admet-ai 호출 실패 (exit={proc.returncode})\n{proc.stderr[-2000:]}")
        got = json.loads(proc.stdout[marker + len("@@ADMET@@"):])
        if len(got) != len(batch):
            raise RuntimeError("admet-ai 결과 행 수가 입력과 다르다")
        rows.extend(got)
        print(f"  {min(start + CHUNK, len(smiles)):4d}/{len(smiles)}", flush=True)
    return rows


def main():
    executable = admet_python()
    if executable is None:
        raise SystemExit("admet-ai venv를 찾을 수 없다. EPP_ADMET_PYTHON에 인터프리터 경로를 준다.")
    controls = load_controls()
    print(f"admet-ai 인터프리터: {executable}")
    print(f"대조군 {len(controls)}개 계산")
    values = pd.DataFrame(predict(executable, controls.smiles.tolist()))
    table = pd.concat([controls[["molecule_key", "cohort", "smiles"]], values], axis=1)

    saved = pd.read_csv(EXP / "admet_full/predictions.csv.gz")
    saved = saved.loc[saved.role.eq("bitopertin")].iloc[0]
    fresh = table.loc[table.cohort.eq("bitopertin")].iloc[0]
    shared = [c for c in values.columns if c in saved.index]
    stored = saved[shared].to_numpy(float)
    # 제출본 CSV는 유효숫자 일곱 자리로 저장돼 있다. 저장 반올림만큼은 허용하고 그 이상은 막는다.
    difference = float((np.abs(fresh[shared].to_numpy(float) - stored)
                        / np.maximum(1.0, np.abs(stored))).max())
    if difference > 1e-6:
        raise ValueError(f"비토퍼틴 ADMET가 제출본 값과 다르다 (최대 상대차 {difference:.3g})")
    print(f"비토퍼틴 대조 확인: 제출본 값과 최대 상대차 {difference:.3g} ({len(shared)}개 종말점)")

    table.to_csv(OUTPUT, index=False, lineterminator="\n")
    print(f"저장: {OUTPUT}")
    for name, group in table.groupby("cohort", sort=False):
        passes = np.ones(len(group), dtype=bool)
        for endpoint in GATE_ENDPOINTS[:4]:
            passes &= group[endpoint].to_numpy() < 0.5
        passes &= group["Solubility_AqSolDB"].to_numpy() >= -5.0
        print(f"  {name:11s} n={len(group):3d}  고정 ADMET 5종 통과 {int(passes.sum()):3d}개")


if __name__ == "__main__":
    main()
