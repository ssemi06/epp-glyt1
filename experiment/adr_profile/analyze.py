"""임상에 진입한 비토퍼틴을 기준자로 삼아 후보의 이상반응 예측을 다시 읽는다.

선별은 ADMET-AI 41개 항목 중 다섯 개(hERG·AMES·DILI·CYP3A4·용해도)만 썼다. 나머지
33개는 계산해 두고 한 번도 읽지 않았다. 절대 문턱으로 "안전하다"를 주장할 수는 없지만,
사람에게 투여된 적이 있는 비토퍼틴과의 상대 비교는 말할 수 있다.

두 가지를 본다.
  1) 독성 분류 항목에서 후보가 비토퍼틴보다 높은지. EPP의 주증상이 광과민성 피부
     통증이므로 피부 감작은 이 질환에서 가벼운 항목이 아니다.
  2) 우리가 세운 고정 ADMET 기준을 비토퍼틴 자신에게 적용하면 통과하는지. 기준의
     보정 상태를 재는 점검이며, 통과 여부로 기준을 고치지는 않는다.

새 추론은 없다. 저장된 예측값만 읽는다. 선언된 사후 분석이고 후보 순위를 바꾸지 않는다.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
FINALISTS = ["CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903"]
GATES = {"hERG": ("<", .5), "AMES": ("<", .5), "DILI": ("<", .5),
         "CYP3A4_Veith": ("<", .5), "Solubility_AqSolDB": (">=", -5)}
DISEASE_NOTES = {
    "Skin_Reaction": "EPP의 주증상이 광과민성 피부 통증이다.",
    "DILI": "EPP 환자는 프로토포르피린 간병증 위험이 있다.",
    "SR-MMP": "헴 합성의 마지막 단계와 FECH가 미토콘드리아에 있다.",
    "ClinTox": "임상시험 중단 사유로 정의된 분류다.",
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    catalog = pd.read_csv(EXP / "admet_full/endpoints.csv")
    predictions = pd.read_csv(EXP / "admet_full/predictions.csv.gz")
    bito = predictions[predictions.role.eq("bitopertin")].iloc[0]
    pool = predictions[predictions.role.eq("qualified")]
    cand = predictions[predictions.molecule_id.isin(FINALISTS)].set_index("molecule_id")
    if len(cand) != len(FINALISTS):
        raise ValueError("최종 후보의 ADMET 예측을 모두 찾지 못했다.")

    # 방향이 분명한 항목만 점수화한다: 독성 범주의 분류 항목은 값이 클수록 나쁘다.
    toxicity = catalog[catalog.category.eq("Toxicity") & catalog.task_type.eq("classification")]
    scored = [e for e in toxicity.endpoint if e in predictions.columns]

    rows = []
    for endpoint in catalog.endpoint:
        if endpoint not in predictions.columns:
            continue
        info = catalog[catalog.endpoint.eq(endpoint)].iloc[0]
        for mid in FINALISTS:
            value, reference = float(cand.loc[mid, endpoint]), float(bito[endpoint])
            rows.append({
                "molecule_id": mid, "endpoint": endpoint,
                "category": info.category, "task_type": info.task_type,
                "candidate": value, "bitopertin": reference,
                "difference": value - reference,
                "pool_median": float(pool[endpoint].median()),
                "pool_percentile": float((pool[endpoint] < value).mean() * 100),
                "direction_scored": endpoint in scored,
                "worse_than_bitopertin": bool(value > reference) if endpoint in scored else None,
                "disease_note": DISEASE_NOTES.get(endpoint, ""),
            })
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "endpoint_comparison.csv", index=False)

    gate_rows = []
    for endpoint, (relation, limit) in GATES.items():
        value = float(bito[endpoint])
        passed = value < limit if relation == "<" else value >= limit
        gate_rows.append({"endpoint": endpoint, "bitopertin": value,
                          "rule": f"{relation} {limit}", "passed": passed})
    gates = pd.DataFrame(gate_rows)
    gates.to_csv(HERE / "bitopertin_gate_check.csv", index=False)

    worse = table[table.direction_scored].groupby("molecule_id").worse_than_bitopertin.sum()
    summary = {
        "question": ("Read the candidates' adverse-effect predictions against bitopertin, the only "
                     "reference here that has actually been dosed in humans, and test the project's "
                     "own ADMET gate on that same reference."),
        "status": "declared_post_hoc_analysis_no_reranking",
        "endpoints_available": int(len(catalog)),
        "endpoints_used_in_selection": sorted(GATES),
        "endpoints_never_read_before": int(len(catalog) - 8),
        "scored_endpoints": {"rule": "Toxicity-category classification heads only; a higher score "
                                     "is worse for all of them. Absorption, distribution, metabolism "
                                     "and excretion heads are reported but not scored, because the "
                                     "preferred direction depends on the indication.",
                             "count": len(scored), "endpoints": scored},
        "worse_than_bitopertin": {mid: int(worse[mid]) for mid in FINALISTS},
        "disease_relevant": {
            endpoint: {"note": note, "bitopertin": float(bito[endpoint]),
                       "pool_median": float(pool[endpoint].median()),
                       **{mid: float(cand.loc[mid, endpoint]) for mid in FINALISTS}}
            for endpoint, note in DISEASE_NOTES.items()},
        "bitopertin_against_our_gate": {
            "rows": gate_rows,
            "failed": [r["endpoint"] for r in gate_rows if not r["passed"]],
            "verdict": "fails" if any(not r["passed"] for r in gate_rows) else "passes",
            "pool_pass_fraction": float(
                ((pool.hERG < .5) & (pool.AMES < .5) & (pool.DILI < .5)
                 & (pool.CYP3A4_Veith < .5) & (pool.Solubility_AqSolDB >= -5)).mean()),
            "interpretation": ("The gate is conservative. A compound that reached phase 3 does not "
                               "clear it. Failing the gate therefore does not mark a molecule as "
                               "unsuitable, and clearing it does not make one safe. The gate is not "
                               "changed in response to this check."),
        },
        "limits": ("ADMET-AI heads are model predictions, not measurements. Bitopertin is the only "
                   "anchor with human exposure, and one anchor cannot calibrate 41 endpoints. "
                   "Nothing here is evidence of safety for any candidate."),
        "source_sha256": {
            "admet_full/predictions.csv.gz": digest(EXP / "admet_full/predictions.csv.gz"),
            "admet_full/endpoints.csv": digest(EXP / "admet_full/endpoints.csv"),
        },
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print(f"ADMET 항목 {len(catalog)}개 · 선별에 쓴 것 5개 · 방향을 점수화한 독성 분류 {len(scored)}개\n")
    print(f"{'후보':16s} 비토퍼틴보다 높은 독성 항목")
    for mid in FINALISTS:
        print(f"{mid:16s} {worse[mid]:2d} / {len(scored)}")
    print(f"\n{'항목':16s} {'비토퍼틴':>9s} {'풀중앙값':>9s} " + " ".join(f"{m[-8:]:>9s}" for m in FINALISTS))
    for endpoint in DISEASE_NOTES:
        print(f"{endpoint:16s} {bito[endpoint]:9.3f} {pool[endpoint].median():9.3f} "
              + " ".join(f"{cand.loc[m, endpoint]:9.3f}" for m in FINALISTS))
    print(f"\n고정 ADMET 기준을 비토퍼틴에 적용: "
          f"{summary['bitopertin_against_our_gate']['verdict']} "
          f"(탈락 {summary['bitopertin_against_our_gate']['failed']})")
    print(f"통과 모분자 중 이 기준 통과 비율 "
          f"{summary['bitopertin_against_our_gate']['pool_pass_fraction']*100:.1f}%")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
