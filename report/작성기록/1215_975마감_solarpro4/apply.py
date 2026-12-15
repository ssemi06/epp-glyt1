"""Apply Solar Pro 4 (solar-pro4-260806) pinpoint receipts to report/manuscript.json and audit."""
import json
import re
from pathlib import Path

ROOT = Path(r"C:\Users\DS\deep-learning\기말과제\EPP_GlyT1")
OUT = ROOT / "report/작성기록/1215_975마감_solarpro4"


def load_content(name):
    return json.loads(json.loads((OUT / name).read_text(encoding="utf-8"))["content"])


def main():
    fixes = load_content("solar-response.json")
    for name in ("solar-response-2.json", "solar-response-3.json"):
        fixes.update(load_content(name))

    man_path = ROOT / "report/manuscript.json"
    man = json.loads(man_path.read_text(encoding="utf-8-sig"))
    sec = man["sections"]

    sec[0]["paragraphs"][0] = fixes["1:p0"]
    sec[0]["exhibits"][0]["table"]["caption"] = fixes["1:tab1"]
    sec[1]["paragraphs"][0] = fixes["2:p0"]
    sec[1]["paragraphs"][2] = fixes["2:p2"]
    sec[4]["paragraphs"][2] = fixes["5:p2"]
    sec[6]["paragraphs"][0] = fixes["7:p0"]
    sec[7]["paragraphs"][2] = fixes["8:p2"]
    sec[7]["paragraphs"][4] = fixes["8:p4"]
    sec[7]["paragraphs"][8] = fixes["8:p8"]
    sec[7]["exhibits"][0]["figure"]["caption"] = fixes["8:fig8"]
    sec[8]["paragraphs"][5] = fixes["9:p5"]
    sec[9]["paragraphs"] = [fixes["10:p0"], fixes["10:p1"], fixes["10:p2"]]

    out_text = json.dumps(man, ensure_ascii=False, indent=2) + "\n"
    man_path.write_text(out_text, encoding="utf-8")
    (OUT / "manuscript.json").write_text(out_text, encoding="utf-8")

    # Comprehensive audit
    all_prose = []
    all_captions = []
    all_sources = []
    for s in sec:
        all_prose.extend(s["paragraphs"])
        for ex in s.get("exhibits", []):
            item = next(iter(ex.values()))
            all_captions.append(item["caption"])
            src = item["source"]
            all_sources.extend(src if isinstance(src, list) else [src])
    full_text = "\n".join(all_prose + all_captions)

    forbidden = [
        "동결", "씨앗", "활성 의견", "[L1]", "[L2]", "[L3]", "[L4]", "[L5]", "[L6]", "[L7]",
        "W13", "ro5_cap3", "08f_", "09c_", "두 패널 한 장", "fallback_step",
        "열 이름", "지시사항", "원고에", "문장에는", "무결함 시드", "안쪽-향한", "AMES",
    ]
    hits = [w for w in forbidden if w in full_text]
    bad_src = [s for s in all_sources if s.startswith("report/")]

    required_checks = {
        "fix1_fig8_bg_unmeasurable": ("배경 표본이 부족해" in sec[7]["exhibits"][0]["figure"]["caption"]
                                      and "가까운 구간은 활성 표본이 적어" not in sec[7]["exhibits"][0]["figure"]["caption"]),
        "fix2_bit_takeaway_and_ref": ("최종 세 후보와 비토퍼틴 네 분자 모두" in sec[7]["paragraphs"][8]
                                      and "깎일 특징이 없었다" in sec[7]["paragraphs"][8]),
        "fix3_sec10_3paras_869": (len(sec[9]["paragraphs"]) == 3 and "869 → 215 → 11 → 0" in sec[9]["paragraphs"][2]),
        "fix3_sec2_p0_clean": ("실험 전 사전에" not in sec[1]["paragraphs"][0] and "Chemprop − RF = +0.005" in sec[1]["paragraphs"][0]),
        "fix4_glosses": all(tok in full_text for tok in [
            "ADMET(흡수·분포·대사·배설·독성)", "IC₅₀(반수 억제 농도)", "헴(heme)",
            "안쪽을 향한 구조", "pIC₅₀(−log₁₀ IC₅₀)", "MAE(평균절대오차)",
            "AUROC(수신자 조작 특성 곡선 아래 면적)", "혈뇌장벽(BBB)",
            "하이드록시메틸과 트리플루오로메틸벤조일", "평균제곱근편차, RMSD",
            "8WFJ 1차 활성 판별 검증(F-1)", "상위 1% 농축 배수(EF@1%)",
            "PPOX(프로토포르피리노겐 산화효소)", "다목적 강화학습(RL",
        ]),
        "fix5_sascore": all(tok in sec[1]["paragraphs"][2] for tok in ["SAscore", "2.33", "3.42", "2.22", "2.13"]),
        "refs_1_to_9": all(f"[{i}]" in "\n".join(all_prose) for i in range(1, 10)),
        "figs_1_to_11": all(f"그림 {i}" in "\n".join(all_prose) for i in range(1, 12)),
        "tables_1_to_4": all(f"표 {i}" in "\n".join(all_prose) for i in range(1, 5)),
        "authoring_model": man.get("authoring_model") == "solar-pro4-260806",
    }

    print("Forbidden hits:", hits)
    print("Bad sources:", bad_src)
    for k, v in required_checks.items():
        print(f"  {k}: {v}")
    if hits or bad_src or not all(required_checks.values()):
        raise SystemExit(1)
    print("ALL AUDIT CHECKS PASSED!")


if __name__ == "__main__":
    main()
