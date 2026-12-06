"""헴 합성 경로 비의도적 억제 점검의 판정 기준을 자료 수집 전에 동결한다.

이 스크립트는 ChEMBL의 경로 효소 활성 기록을 단 한 줄도 읽지 않는다. 대상 분자 집합,
근거 등급, 유사도 문턱, 그리고 효소별 해석 방향을 먼저 파일로 쓰고 SHA-256을 남긴다.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent

# 헴 합성 8단계 중 ChEMBL에 사람 표적이 있는 효소. FECH는 이미 별도로 점검했다.
# direction_if_inhibited: 그 효소를 억제했을 때 적혈구 PPIX 축적이 어느 쪽으로 움직이는가.
PATHWAY = [
    {"step": 2, "symbol": "ALAD", "target_chembl_id": "CHEMBL3126",
     "name": "Delta-aminolevulinic acid dehydratase",
     "position": "upstream_of_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 3, "symbol": "PBGD", "target_chembl_id": "CHEMBL3988601",
     "name": "Porphobilinogen deaminase",
     "position": "upstream_of_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 4, "symbol": "UROS", "target_chembl_id": "CHEMBL4433",
     "name": "Uroporphyrinogen-III synthase",
     "position": "upstream_of_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 5, "symbol": "UROD", "target_chembl_id": "CHEMBL1681619",
     "name": "Uroporphyrinogen decarboxylase",
     "position": "upstream_of_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 6, "symbol": "CPOX", "target_chembl_id": "CHEMBL1681618",
     "name": "Oxygen-dependent coproporphyrinogen-III oxidase, mitochondrial",
     "position": "upstream_of_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 7, "symbol": "PPOX", "target_chembl_id": "CHEMBL1926488",
     "name": "Protoporphyrinogen oxidase",
     "position": "produces_PPIX", "direction_if_inhibited": "less_PPIX"},
    {"step": 8, "symbol": "FECH", "target_chembl_id": "CHEMBL3879831",
     "name": "Ferrochelatase, mitochondrial",
     "position": "consumes_PPIX", "direction_if_inhibited": "more_PPIX"},
]

GRADES = {
    "A": ("동일 모분자에 농도별 재시험으로 확인된 억제. 기능적 억제 IC50 또는 Ki의 유한한 "
          "양성값, 또는 문서화된 농도-반응 확인. 결합 Kd, 결합 EC50, 단일 농도 신호는 "
          "여기에 들어가지 않는다."),
    "B": "동일 모분자에 단일 농도 1차 스크리닝 양성만 있음.",
    "C": "동일 모분자가 해당 시험에서 비활성으로 명시됨.",
    "D": "동일 모분자 없음. Tanimoto >= 0.70인 유사체에 A 또는 B 기록이 있음.",
    "E": "위 어디에도 해당 없음. 근거 부족 · 측정 필요.",
}


def digest_bytes(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def id_hash(ids):
    return digest_bytes(("\n".join(sorted(ids)) + "\n").encode("utf-8"))


def main():
    if any((HERE / name).exists() for name in ("source", "pathway_evidence.csv")):
        raise SystemExit("이미 자료나 결과가 있다. 동결은 그 전에만 할 수 있다.")

    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = finalists[finalists.scenario.eq("fixed")]
    qualified = pd.read_csv(EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz",
                            usecols=["molecule_id"])
    import glob
    import io
    docked = set()
    for path in glob.glob(str(EXP / "docking_8wfj*/**/gnina_runs.json"), recursive=True):
        docked |= {j["id"] for j in json.load(io.open(path, encoding="utf-8")).get("jobs", [])
                   if j.get("id")}
    docked &= set(pd.read_csv(EXP / "full_library/selection/qualified.csv.gz",
                              usecols=["molecule_id"]).molecule_id)

    protocol = {
        "recorded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "frozen_before_retrieving_or_inspecting_pathway_assay_records",
        "question": ("Do the selected human GlyT1 candidates have evidence of unintended inhibition "
                     "anywhere in human haem biosynthesis, and does the direction of concern depend "
                     "on where in the pathway the enzyme sits?"),
        "why_direction_matters": (
            "EPP accumulates protoporphyrin IX because ferrochelatase, the last step, is deficient. "
            "Inhibiting FECH would add to that accumulation. Every enzyme upstream of PPIX instead "
            "feeds its production, so inhibiting one of those would lower PPIX. The same off-target "
            "finding therefore points in opposite directions depending on the enzyme, and the "
            "direction is fixed here before any record is read."),
        "direction_is_not_a_benefit_claim": (
            "A less_PPIX direction is not a claim of therapeutic benefit. Upstream blockade also "
            "starves haem synthesis and is the mechanism of other porphyrias. The label states which "
            "way PPIX would move, not whether that is good for a patient."),
        "prior_knowledge": ("Target ChEMBL IDs and species were resolved by name search before this "
                            "file was written. No activity, assay or molecule record for any of these "
                            "targets was retrieved or inspected."),
        "pathway": PATHWAY,
        "fech_already_checked": {
            "folder": "experiment/fech_offtarget",
            "note": ("FECH was checked separately against PubChem AID 1671448 and ChEMBL "
                     "CHEMBL3879831. Its ChEMBL records are re-acquired here for one consistent "
                     "pathway table; the earlier result stands on its own protocol."),
        },
        "sources": [{"provider": "ChEMBL", "target_chembl_id": e["target_chembl_id"],
                     "symbol": e["symbol"],
                     "scope": "Target metadata and all paginated activity records for this exact "
                              "target; assay and molecule metadata as needed. Verify target identity "
                              "and Homo sapiens before interpretation."} for e in PATHWAY],
        "preservation": ("Record UTC retrieval time, request URL, SHA-256 and size for every retained "
                         "response and keep its bytes as received. Identify incomplete acquisitions "
                         "and unmapped structures. Do not present unavailable data as negative "
                         "evidence."),
        "sets": {
            "finalist": {"n": len(finalists), "ids": sorted(finalists.molecule_id),
                         "ids_sha256": id_hash(finalists.molecule_id)},
            "docked": {"n": len(docked), "ids_sha256": id_hash(docked),
                       "selector": "Union jobs[].id from experiment/docking_8wfj*/**/gnina_runs.json "
                                   "intersect qualified.csv.gz"},
            "qualified": {"n": int(qualified.molecule_id.nunique()),
                          "ids_sha256": id_hash(qualified.molecule_id),
                          "selector": "all unique molecule_id in the parent comparison table"},
        },
        "id_hash_format": ("UTF-8, lexicographically sorted IDs, LF-delimited, trailing LF. Sets "
                           "overlap; emit one row per (set, molecule_id, enzyme) and never sum sets."),
        "structure_matching": {
            "exact": "RDKit FragmentParent and Uncharger, stereochemistry ignored, canonical SMILES "
                     "compared.",
            "similarity": "Morgan fingerprint radius 2, 2048 bits, includeChirality=False, as in "
                          "experiment/full_library/select_features.py.",
            "analog_tanimoto_min": 0.70,
            "reference_band": "0.50 <= Tc < 0.70 recorded in a separate column, never promoted to D.",
        },
        "grades": GRADES,
        "reporting": ("Report grade counts per set and per enzyme, with the frozen direction label "
                      "attached to each enzyme. Report the pathway total as well as FECH alone."),
        "use_of_result": ("Declared off-target annotation. The frozen screening protocol's candidate "
                          "ranking is not recomputed. A grade A finding is attached as an annotation "
                          "beside the original rank, never as a new rank."),
        "prohibitions": [
            "Changing the 0.70 analogue threshold after reading any record.",
            "Merging grades A and B.",
            "Recomputing the candidate ranking.",
            "Widening the molecule sets because intersections are small.",
            "Reading grade E as 'no problem'. E means untested, not safe.",
            "Reading a less_PPIX direction as evidence of benefit.",
        ],
        "inputs_sha256": {
            "experiment/selection_audit/finalist_decisions.csv": digest(
                EXP / "selection_audit/finalist_decisions.csv"),
            "experiment/selection_audit/whole_library_model_comparison/parents.csv.gz": digest(
                EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz"),
            "experiment/full_library/selection/qualified.csv.gz": digest(
                EXP / "full_library/selection/qualified.csv.gz"),
            "experiment/full_library/select_features.py": digest(
                EXP / "full_library/select_features.py"),
            "experiment/fech_offtarget/decision_protocol.json": digest(
                EXP / "fech_offtarget/decision_protocol.json"),
        },
    }
    text = json.dumps(protocol, indent=2, ensure_ascii=False) + "\n"
    (HERE / "decision_protocol.json").write_text(text, encoding="utf-8")
    sha = digest(HERE / "decision_protocol.json")
    (HERE / "decision_protocol.sha256").write_text(f"{sha}  decision_protocol.json\n",
                                                   encoding="utf-8")
    print(f"동결 시각 {protocol['recorded_utc']}")
    print(f"대상 집합  최종 후보 {protocol['sets']['finalist']['n']} · "
          f"도킹 {protocol['sets']['docked']['n']} · 통과 모분자 {protocol['sets']['qualified']['n']:,}")
    print(f"효소 {len(PATHWAY)}개 · 방향 "
          f"{sum(e['direction_if_inhibited'] == 'less_PPIX' for e in PATHWAY)}개 less_PPIX / "
          f"{sum(e['direction_if_inhibited'] == 'more_PPIX' for e in PATHWAY)}개 more_PPIX")
    print(f"SHA-256 {sha}")


if __name__ == "__main__":
    main()
