"""동결된 등급 정의를 헴 합성 경로 7개 효소의 ChEMBL 기록에 그대로 적용한다.

동결 이후 한 글자도 바꾸지 않은 기준을 쓴다. 구조 일치는 입체화학을 무시한 모분자
표준형으로, 유사체는 Morgan r=2 / 2048비트 / 비키랄 지문의 Tanimoto 0.70으로 판정한다.
0.50 이상 0.70 미만 구간은 별도 열에만 기록하고 절대 D로 올리지 않는다.

등급 A와 B는 합치지 않는다. 등급 E는 "근거 부족 · 측정 필요"이지 "문제 없음"이 아니다.
효소마다 동결해 둔 direction_if_inhibited 라벨을 그대로 달고 나가며, less_PPIX는 유익의
근거가 아니라 PPIX가 어느 쪽으로 움직이는지를 가리키는 말이다.
"""
import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from chemistry import standardize_smiles
from full_library.select_features import MORGAN

RDLogger.DisableLog("rdApp.*")

# 등급 A로 인정하는 기능적 억제 지표. 결합 Kd, 결합 EC50, Delta Tm, Km, kcat은 들어가지 않는다.
FUNCTIONAL_TYPES = {"IC50", "Ki"}
POTENCY_UNITS = {"nM", "uM", "ug ml-1"}
BOUNDED_RELATIONS = {"=", "<", "<="}
ACTIVE_COMMENTS = {"Active"}
INACTIVE_COMMENTS = {"Inactive", "Not Active"}
GRADE_LABEL = {
    "A": "확인된 억제",
    "B": "1차 스크리닝 양성",
    "C": "비활성 명시",
    "D": "유사체에 A/B",
    "E": "근거 부족 · 측정 필요",
}
DIRECTION_LABEL = {"less_PPIX": "PPIX 감소 방향", "more_PPIX": "PPIX 증가 방향"}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def id_hash(ids):
    return hashlib.sha256(("\n".join(sorted(ids)) + "\n").encode("utf-8")).hexdigest()


def load_protocol():
    path = HERE / "decision_protocol.json"
    expected = (HERE / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0]
    if digest(path) != expected:
        raise ValueError("동결 이후 판정 기준이 바뀌었다. 더 진행할 수 없다.")
    return json.loads(path.read_text(encoding="utf-8")), expected


def load_records(protocol, protocol_sha):
    """원본 바이트의 SHA-256을 다시 확인하고 활성 기록을 읽는다."""
    manifest = json.loads((HERE / "source/manifest.json").read_text(encoding="utf-8"))
    if manifest["protocol_sha256"] != protocol_sha:
        raise ValueError("원자료가 다른 판정 기준으로 수집되었다.")
    frozen = datetime.strptime(protocol["recorded_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(
        tzinfo=timezone.utc)
    by_file = {}
    for entry in manifest["files"]:
        path = (HERE / "source" / entry["file"]).resolve()
        if not path.is_relative_to((HERE / "source").resolve()):
            raise ValueError(f"목록 밖 경로: {entry['file']}")
        if digest(path) != entry["sha256"] or path.stat().st_size != entry["bytes"]:
            raise ValueError(f"원본 바이트가 바뀌었다: {entry['file']}")
        received = datetime.strptime(entry["retrieved_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(
            tzinfo=timezone.utc)
        if received < frozen:
            raise ValueError(f"기준 동결보다 먼저 받은 파일이다: {entry['file']}")
        by_file[entry["file"]] = path

    rows = []
    for enzyme in protocol["pathway"]:
        tid = enzyme["target_chembl_id"]
        seen = set()
        for name, path in sorted(by_file.items()):
            if not name.startswith(f"activity_{tid}_"):
                continue
            for record in json.loads(path.read_text(encoding="utf-8"))["activities"]:
                if record["activity_id"] in seen:
                    continue
                seen.add(record["activity_id"])
                if record.get("target_chembl_id") != tid:
                    raise ValueError(f"{tid} 파일에 다른 표적 기록이 있다.")
                rows.append({"symbol": enzyme["symbol"], "target_chembl_id": tid,
                             "origin_file": name, **record})
        expected = manifest["counts"][enzyme["symbol"]]["activities"]
        if len(seen) != expected:
            raise ValueError(f"{enzyme['symbol']}: 기록 수 불일치 {len(seen)} != {expected}")
    return pd.DataFrame(rows)


def text(record, field):
    """pandas가 결측을 float NaN으로 바꾸므로 문자열만 통과시킨다."""
    value = record.get(field)
    return value.strip() if isinstance(value, str) else ""


def classify(record):
    """동결된 정의에 따라 기록 하나를 A / B / C / U로 나눈다. U는 등급이 아니라 '판정 불가'다."""
    comment = text(record, "activity_comment")
    stype = text(record, "standard_type")
    units = text(record, "standard_units")
    relation = text(record, "standard_relation")
    value = record.get("standard_value")
    validity = text(record, "data_validity_comment")

    numeric = pd.to_numeric(value, errors="coerce")
    functional = (stype in FUNCTIONAL_TYPES and units in POTENCY_UNITS
                  and pd.notna(numeric) and float(numeric) > 0
                  and (relation in BOUNDED_RELATIONS or relation == "")
                  and not validity)
    if functional and comment not in INACTIVE_COMMENTS:
        return "A", f"{stype} {relation or '='} {float(numeric):g} {units}"
    if comment in INACTIVE_COMMENTS:
        return "C", f"activity_comment={comment}"
    if comment in ACTIVE_COMMENTS:
        return "B", f"activity_comment={comment} · {stype} {units or '-'}"
    reason = f"{stype or '?'} {units or '-'}"
    if comment:
        reason += f" · activity_comment={comment}"
    if validity:
        reason += f" · {validity}"
    return "U", reason


def parent_key(smiles):
    """입체화학을 지운 모분자 표준형. 양쪽에 같은 변환을 쓴다."""
    standardized = standardize_smiles(smiles)
    if not standardized:
        return None
    mol = Chem.MolFromSmiles(standardized)
    if mol is None or not mol.GetNumAtoms():
        return None
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False) or None


def parent_keys(smiles_list, workers=6):
    unique = sorted({s for s in smiles_list if isinstance(s, str) and s.strip()})
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return dict(zip(unique, pool.map(parent_key, unique, chunksize=200)))


def candidate_sets(protocol):
    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = finalists[finalists.scenario.eq("fixed")]
    parents = pd.read_csv(EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz",
                          usecols=["molecule_id", "smiles"]).drop_duplicates("molecule_id")
    pool = pd.read_csv(EXP / "full_library/selection/qualified.csv.gz",
                       usecols=["molecule_id", "smiles"]).drop_duplicates("molecule_id")
    lookup = dict(zip(parents.molecule_id, parents.smiles))
    lookup.update(zip(pool.molecule_id, pool.smiles))

    import glob
    docked = set()
    for path in glob.glob(str(EXP / "docking_8wfj*/**/gnina_runs.json"), recursive=True):
        docked |= {j["id"] for j in json.loads(Path(path).read_text(encoding="utf-8"))["jobs"]
                   if j.get("id")}
    docked &= set(pool.molecule_id)

    sets = {"finalist": sorted(finalists.molecule_id), "docked": sorted(docked),
            "qualified": sorted(parents.molecule_id)}
    for name, ids in sets.items():
        frozen = protocol["sets"][name]
        if len(ids) != frozen["n"] or id_hash(ids) != frozen["ids_sha256"]:
            raise ValueError(f"{name} 집합이 동결 당시와 다르다.")
    return sets, lookup


def main():
    protocol, protocol_sha = load_protocol()
    threshold = protocol["structure_matching"]["analog_tanimoto_min"]
    band_low = 0.50
    if threshold != 0.70:
        raise ValueError("동결된 유사체 문턱이 0.70이 아니다.")

    records = load_records(protocol, protocol_sha)
    grades, reasons = zip(*(classify(r) for r in records.to_dict("records")))
    records["record_grade"] = grades
    records["record_reason"] = reasons
    print(f"활성 기록 {len(records):,}건 · 기록 등급 "
          + " · ".join(f"{g} {c:,}" for g, c in sorted(Counter(grades).items())))

    sets, lookup = candidate_sets(protocol)
    every = sorted(set(records.canonical_smiles.dropna())
                   | {lookup[m] for ids in sets.values() for m in ids})
    print(f"구조 표준화 {len(every):,}개 …")
    keys = parent_keys(every)

    records["parent_key"] = records.canonical_smiles.map(lambda s: keys.get(s))
    unmatchable = records[records.parent_key.isna()]

    # 효소별로 모분자 한 개에 최선 등급을 모은다. A > B > C > U 순서이며 A와 B는 합치지 않는다.
    order = {"A": 0, "B": 1, "C": 2, "U": 3}
    best, evidence = {}, defaultdict(list)
    for row in records.dropna(subset=["parent_key"]).itertuples():
        pair = (row.symbol, row.parent_key)
        if pair not in best or order[row.record_grade] < order[best[pair][0]]:
            best[pair] = (row.record_grade, row.molecule_chembl_id, row.record_reason)
        evidence[pair].append(row.record_grade)

    # D 판정과 참고 구간에 쓸 A/B 모분자의 지문.
    ab_fps, ab_ids = defaultdict(list), defaultdict(list)
    for (symbol, key), (grade, cid, _) in best.items():
        if grade in ("A", "B"):
            mol = Chem.MolFromSmiles(key)
            if mol is not None:
                ab_fps[symbol].append(MORGAN.GetFingerprint(mol))
                ab_ids[symbol].append((cid, grade))

    pathway = {e["symbol"]: e for e in protocol["pathway"]}
    candidate_keys = {m: keys.get(lookup[m]) for ids in sets.values() for m in ids}
    fp_cache = {}
    for mid, key in candidate_keys.items():
        if key and key not in fp_cache:
            mol = Chem.MolFromSmiles(key)
            fp_cache[key] = MORGAN.GetFingerprint(mol) if mol is not None else None

    rows = []
    for name, ids in sets.items():
        for mid in ids:
            key = candidate_keys[mid]
            for symbol, enzyme in pathway.items():
                direct = best.get((symbol, key)) if key else None
                nearest_tc, nearest_id, nearest_grade = 0.0, "", ""
                if ab_fps[symbol] and key and fp_cache.get(key) is not None:
                    scores = DataStructs.BulkTanimotoSimilarity(fp_cache[key], ab_fps[symbol])
                    index = max(range(len(scores)), key=scores.__getitem__)
                    nearest_tc = float(scores[index])
                    nearest_id, nearest_grade = ab_ids[symbol][index]
                if direct and direct[0] in ("A", "B", "C"):
                    grade, basis = direct[0], direct[2]
                elif direct:                      # 시험은 됐으나 억제 여부를 판정할 근거가 없다
                    grade, basis = "E", f"시험됨 · 판정 불가 ({direct[2]})"
                elif nearest_tc >= threshold:
                    grade, basis = "D", f"유사체 {nearest_id} 등급 {nearest_grade} · Tc {nearest_tc:.4f}"
                else:
                    grade, basis = "E", "해당 모분자 기록 없음"
                rows.append({
                    "set": name, "molecule_id": mid, "symbol": symbol,
                    "step": enzyme["step"], "position": enzyme["position"],
                    "direction_if_inhibited": enzyme["direction_if_inhibited"],
                    "grade": grade, "grade_label": GRADE_LABEL[grade], "basis": basis,
                    "exact_parent_in_chembl": bool(direct),
                    "tested_but_indeterminate": bool(direct and direct[0] == "U"),
                    "matched_chembl_id": direct[1] if direct else "",
                    "nearest_ab_tanimoto": round(nearest_tc, 4),
                    "nearest_ab_id": nearest_id, "nearest_ab_grade": nearest_grade,
                    "reference_band": bool(not direct and band_low <= nearest_tc < threshold),
                })
    table = pd.DataFrame(rows)
    with gzip.open(HERE / "pathway_evidence.csv.gz", "wt", encoding="utf-8", newline="") as out:
        table.to_csv(out, index=False)
    records.drop(columns=["activity_properties", "ligand_efficiency"], errors="ignore").to_csv(
        HERE / "activity_grades.csv.gz", index=False, compression="gzip")

    per_set = {}
    for name in sets:
        sub = table[table["set"].eq(name)]
        per_set[name] = {
            "molecules": len(sets[name]),
            "rows": int(len(sub)),
            "grades": {g: int((sub.grade == g).sum()) for g in "ABCDE"},
            "molecules_with_any_A": int(sub[sub.grade.eq("A")].molecule_id.nunique()),
            "molecules_with_any_B": int(sub[sub.grade.eq("B")].molecule_id.nunique()),
            "molecules_all_E": int(sub.groupby("molecule_id").grade.apply(
                lambda s: bool((s == "E").all())).sum()),
            "reference_band_rows": int(sub.reference_band.sum()),
            "by_enzyme": {s: {g: int(((sub.symbol == s) & (sub.grade == g)).sum()) for g in "ABCDE"}
                          for s in pathway},
        }
    direction_rows = {
        d: {g: int(((table.direction_if_inhibited == d) & (table.grade == g)).sum()) for g in "ABCDE"}
        for d in ("less_PPIX", "more_PPIX")}

    summary = {
        "protocol_sha256": protocol_sha,
        "protocol_recorded_utc": protocol["recorded_utc"],
        "status": "declared_post_hoc_offtarget_annotation_no_reranking",
        "question": protocol["question"],
        "enzymes": [{"step": e["step"], "symbol": e["symbol"], "target_chembl_id": e["target_chembl_id"],
                     "position": e["position"], "direction_if_inhibited": e["direction_if_inhibited"],
                     "activity_records": int((records.symbol == e["symbol"]).sum()),
                     "molecules_in_chembl": int(records[records.symbol.eq(e["symbol"])]
                                                .molecule_chembl_id.nunique()),
                     "record_grades": {g: int(((records.symbol == e["symbol"])
                                               & (records.record_grade == g)).sum())
                                       for g in ("A", "B", "C", "U")}}
                    for e in protocol["pathway"]],
        "record_classification_rule": {
            "A": f"standard_type in {sorted(FUNCTIONAL_TYPES)} with a finite positive value in "
                 f"{sorted(POTENCY_UNITS)}, relation in {sorted(BOUNDED_RELATIONS)} or absent, no "
                 "data_validity_comment, and not marked inactive. Kd, binding EC50, Delta Tm, Km "
                 "and kcat are excluded by the frozen definition.",
            "B": f"activity_comment in {sorted(ACTIVE_COMMENTS)} without a qualifying A record.",
            "C": f"activity_comment in {sorted(INACTIVE_COMMENTS)}.",
            "U": "Tested but the outcome cannot be decided without inventing a numerical cutoff. "
                 "Reported as grade E with tested_but_indeterminate set, never as C.",
        },
        "per_set": per_set,
        "by_direction": direction_rows,
        "fech_alone": {name: {g: int(((table["set"] == name) & (table.symbol == "FECH")
                                      & (table.grade == g)).sum()) for g in "ABCDE"}
                       for name in sets},
        "structure_matching": protocol["structure_matching"],
        "unmatchable_chembl_records": int(len(unmatchable)),
        "unmatchable_record_ids": sorted(int(i) for i in unmatchable.activity_id),
        "reading": {
            "E": "근거 부족 · 측정 필요. 안전하다는 뜻이 아니다.",
            "less_PPIX": "억제되면 PPIX가 줄어드는 방향이라는 라벨일 뿐, 유익의 근거가 아니다. "
                         "상류 차단은 헴 합성 자체를 굶기며 다른 포르피린증의 기전이다.",
            "ranking": "후보 순위를 다시 계산하지 않는다. 선언된 사후 주석이다.",
        },
        "source_sha256": {"source/manifest.json": digest(HERE / "source/manifest.json"),
                          "decision_protocol.json": protocol_sha},
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print(f"\n{'효소':6s} {'단계':>3s} {'방향':12s} {'기록':>6s} {'A':>4s} {'B':>4s} {'C':>4s} {'U':>5s}")
    for e in summary["enzymes"]:
        g = e["record_grades"]
        print(f"{e['symbol']:6s} {e['step']:3d} {DIRECTION_LABEL[e['direction_if_inhibited']]:12s} "
              f"{e['activity_records']:6,d} {g['A']:4d} {g['B']:4d} {g['C']:4d} {g['U']:5d}")
    print(f"\n{'집합':10s} {'분자':>7s} {'A':>4s} {'B':>4s} {'C':>4s} {'D':>4s} {'E':>8s} {'참고구간':>7s}")
    for name, info in per_set.items():
        g = info["grades"]
        print(f"{name:10s} {info['molecules']:7,d} {g['A']:4d} {g['B']:4d} {g['C']:4d} "
              f"{g['D']:4d} {g['E']:8,d} {info['reference_band_rows']:7,d}")
    print(f"\n방향별 행  "
          + " · ".join(f"{DIRECTION_LABEL[d]} A{v['A']}/B{v['B']}/C{v['C']}/D{v['D']}"
                       for d, v in direction_rows.items()))
    print(f"구조를 읽지 못한 ChEMBL 기록 {len(unmatchable)}건")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
