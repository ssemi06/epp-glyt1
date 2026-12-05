"""기존 8WFJ 자세에 같은 세 기하 조건을 적용해 배경 통과율을 구한다.

40개 패널의 통과율 87.5%만으로는 그 값이 높은지 알 수 없어, 같은 수용체·같은 기준으로
이미 계산해 둔 기존 후보 589개의 통과율을 비교 기준선으로 삼는다. 새 도킹은 실행하지
않고 보관된 자세 SDF와 점수표만 읽는다.

이 비교는 40개 결과를 본 뒤에 정의한 사후 분석이다. decision_protocol.json의 사전
판정에 포함되지 않으며, 후보 순위에 사용하지 않는다.
"""
import csv
import glob
import json
import sys
from collections import Counter
from math import comb, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
RDLogger.DisableLog("rdApp.*")

from docking_8wfj.inspect_site import CONTACT_A, receptor_heavy_atoms, pocket_contacts
from week3_docking.assess_pose import read_poses

RULES = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8-sig"))["pocket_rule"]
MIN_SHARED = RULES["min_shared_native_residues"]
MIN_DIST = RULES["min_protein_ligand_heavy_distance_A"]
MAX_OVERRUN = RULES["max_box_overrun_A"]


def wilson(k, n, z=1.96):
    p, d = k / n, 1 + z * z / n
    centre = p + z * z / (2 * n)
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (centre - half) / d * 100, (centre + half) / d * 100


def main():
    print(f"적용 기준: 공유 잔기 >= {MIN_SHARED} · 최단거리 >= {MIN_DIST} A · "
          f"상자 이탈 <= {MAX_OVERRUN} A (접촉 정의 {CONTACT_A} A)")

    native, = read_poses(EXP / "docking_validation_followup/second_structure/alx5407_native.sdf")
    native_xyz = native.GetConformer().GetPositions()
    protein, residues = receptor_heavy_atoms()
    reference, _ = pocket_contacts(native_xyz, protein, residues)
    if len(reference) != RULES["native_contact_residues_expected"]:
        raise ValueError("기준 리간드 접촉 잔기 수가 사전 판정 기준과 다르다.")
    print(f"기준 리간드 ALX-5407 접촉 잔기 {len(reference)}개\n")

    overrun = {}
    for path in glob.glob(str(EXP / "docking_8wfj*/**/pose_scores.csv"), recursive=True):
        with open(path, encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle):
                if int(row["mode"]) == 1:
                    overrun.setdefault(row["molecule_id"], float(row["max_box_overrun_A"]))

    pool = set(pd.read_csv(EXP / "full_library/selection/qualified.csv.gz",
                           usecols=["molecule_id"]).molecule_id)
    with open(HERE / "candidate_scores.csv", encoding="utf-8-sig") as handle:
        panel40 = {row["molecule_id"] for row in csv.DictReader(handle)}

    seen = {}
    for path in sorted(glob.glob(str(EXP / "docking_8wfj*/**/poses/CHEMBL*.sdf"), recursive=True)):
        seen.setdefault(Path(path).stem, Path(path))
    print(f"고유 자세 파일 {len(seen):,}개 · mode 1 상자 이탈값 {len(overrun):,}개")

    rows, skipped = [], []
    for mid, path in seen.items():
        with path.open("rb") as handle:
            mol = next(Chem.ForwardSDMolSupplier(handle, sanitize=False, removeHs=False), None)
        if mol is None or mol.GetNumConformers() != 1:
            skipped.append((mid, "자세를 읽을 수 없음"))
            continue
        heavy = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1]
        xyz = mol.GetConformer().GetPositions()[heavy]
        if not heavy or not np.isfinite(xyz).all():
            skipped.append((mid, "좌표 이상"))
            continue
        if mid not in overrun:
            skipped.append((mid, "상자 이탈값 없음"))
            continue
        contacts, closest = pocket_contacts(xyz, protein, residues)
        shared = len(reference & contacts)
        rows.append({
            "molecule_id": mid,
            "group": "disagreement_40" if mid in panel40
                     else ("prior_candidate" if mid in pool else "control"),
            "shared_native_residues": shared,
            "closest_protein_ligand_heavy_A": round(closest, 4),
            "max_box_overrun_A": overrun[mid],
            "meets": int(shared >= MIN_SHARED and closest >= MIN_DIST
                         and overrun[mid] <= MAX_OVERRUN),
            "source": str(path.relative_to(EXP)).replace("\\", "/"),
        })
    if skipped:
        print(f"제외 {len(skipped)}개: {skipped[:5]}")

    with (HERE / "background_rate.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print("\n=== 집단별 통과율 ===")
    counts = {}
    for group in ("prior_candidate", "disagreement_40", "control"):
        sub = [r for r in rows if r["group"] == group]
        meets = sum(r["meets"] for r in sub)
        counts[group] = (meets, len(sub))
        shared = [r["shared_native_residues"] for r in sub]
        low, high = wilson(meets, len(sub))
        print(f"  {group:18s} {meets:4d}/{len(sub):4d} = {meets/len(sub)*100:5.1f}%  "
              f"95% 구간 [{low:.1f}%, {high:.1f}%]  "
              f"공유 잔기 중앙값 {int(np.median(shared)):2d} 범위 {min(shared)}~{max(shared)}")

    (pm, pn), (dm, dn) = counts["prior_candidate"], counts["disagreement_40"]
    base = pm / pn
    tail = sum(comb(dn, i) * base ** i * (1 - base) ** (dn - i) for i in range(dm, dn + 1))
    print(f"\n배경 {pm}/{pn} = {base*100:.1f}%  대비  패널 {dm}/{dn} = {dm/dn*100:.1f}%  "
          f"({dm/dn*100 - base*100:+.1f}%p)")
    print(f"배경 비율에서 {dn}개 중 기대 통과 {dn*base:.1f}개 · {dm}개 이상일 확률 {tail*100:.1f}%")

    failures = Counter()
    for row in rows:
        if row["group"] == "prior_candidate" and not row["meets"]:
            if row["shared_native_residues"] < MIN_SHARED:
                failures["공유 잔기 미달"] += 1
            if row["closest_protein_ligand_heavy_A"] < MIN_DIST:
                failures["최단 거리 미달"] += 1
            if row["max_box_overrun_A"] > MAX_OVERRUN:
                failures["상자 이탈"] += 1
    print(f"기존 후보 미달 {pn-pm}개의 사유: {dict(failures)}")
    print(f"\n저장: {HERE / 'background_rate.csv'}")


if __name__ == "__main__":
    main()
