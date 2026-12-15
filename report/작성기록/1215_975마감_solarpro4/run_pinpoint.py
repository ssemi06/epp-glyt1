"""Pinpoint edit pass via Solar Pro 4 (solar-pro4-260806) for the 5 manuscript refinements."""
import hashlib
import json
import os
import re
import time
from pathlib import Path

import requests

ROOT = Path(r"C:\Users\DS\deep-learning\기말과제\EPP_GlyT1")
OUT = ROOT / "report/작성기록/1215_975마감_solarpro4"
OUT.mkdir(parents=True, exist_ok=True)
ENDPOINT = "https://api.upstage.ai/v1/chat/completions"
MODEL = "solar-pro4-260806"


def get_key(name="UPSTAGE_API_KEY"):
    value = os.environ.get(name)
    if not value and os.name == "nt":
        import winreg
        try:
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Environment") as reg:
                value = winreg.QueryValueEx(reg, name)[0]
        except OSError:
            pass
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name}가 설정되지 않았습니다.")
    return value.strip()


def build_slots(man):
    sec = man["sections"]
    para = lambda i, j: sec[i - 1]["paragraphs"][j]
    cap = lambda i, j: next(iter(sec[i - 1]["exhibits"][j].values()))["caption"]

    slots = {}
    add = lambda k, txt, order: slots.__setitem__(k, {"현재_문장": txt, "고칠_점": order})

    add(
        "1:p0",
        para(1, 0),
        "기존 문장 구조·순서·숫자·ID는 그대로 유지하되, 보고서 첫 등장 용어 세 곳만 괄호 풀이를 추가한다: "
        "⑴ '두 ADMET 기준' → '두 ADMET(흡수·분포·대사·배설·독성) 기준', "
        "⑵ 'GlyT1 흡수 IC₅₀' → 'GlyT1 흡수 IC₅₀(반수 억제 농도)', "
        "⑶ '헴 합성 마지막 단계' → '헴(heme) 합성 마지막 단계'. "
        "다른 표현·문장 수·의미는 바꾸지 않는다.",
    )
    add(
        "1:tab1",
        cap(1, 0),
        "표 1 캡션에서 번역투 '안쪽-향한 구조'를 표 본문과 일치하도록 '안쪽을 향한 구조'로만 고친다. 나머지는 그대로 둔다.",
    )
    add(
        "2:p0",
        para(2, 0),
        "⑴ 첫 등장 약어 두 곳에 짧은 풀이를 넣는다: 'pIC₅₀' → 'pIC₅₀(−log₁₀ IC₅₀)', '검증 MAE' → '검증 MAE(평균절대오차)'. "
        "⑵ '검증 오차가 구분되지 않으면 RF를 채택한다'는 규칙 설명이 문단 안에서 두 번 반복되는 중복과 '실험 전 사전에 확정한'의 겹말을 덜어내어 "
        "5~6문장·450자 내외로 압축한다. "
        "⑶ 아래 수치와 사실은 단 하나도 빠뜨리지 않는다: 305개 Murcko 골격 분할(학습 213·검증 46·시험 46), "
        "RF 0.781 · Chemprop 0.786 · `Chemprop − RF = +0.005`(부호·뺄셈 순서 고정), "
        "두 근거(골격 단위 짝지은 재표집 95% 구간 −0.068~+0.141이 0 포함; 학습 213개 라벨 치환 500개 중 42개가 검증 MAE 0.781 추월, p = 0.086, 귀무 산포 0.703~1.111), "
        "사전 확정 규칙에 따른 RF 채택(계산 비용은 근거 아님), "
        "앙상블 미사용(시험 분할 전 순위 규칙 사전 확정, 사후 단순 평균 재집계 시험 MAE 1.021 vs RF 0.981 · 순위 상관 0.826 vs RF 0.881 · 외부 특허 49개 특이도 0.00 vs Chemprop 1.00, 새 학습·순위 재계산 없음), 그림 1 인용.",
    )
    add(
        "2:p2",
        para(2, 2),
        "⑴ 첫 등장 약어 'AUROC'에 짧은 풀이를 넣는다: 'AUROC(수신자 조작 특성 곡선 아래 면적)'. "
        "⑵ 첫 문장에서 언급한 SAscore가 미결산으로 남지 않도록, 원자료 실측치로 한 구절 결산한다 — "
        "SAscore는 보조 참고값으로 산출했고 ChEMBL 통과군 24,962개의 중앙값은 2.33(75백분위 2.70)이며 "
        "최종 세 후보는 CHEMBL4931612 3.42 · CHEMBL4575765 2.22 · CHEMBL3717903 2.13으로 SCScore와 마찬가지로 CHEMBL4931612만 높다(선별 문턱에는 쓰지 않았다). "
        "⑶ 기존의 25,685행(고유 25,637개), RAscore ≥ 0.5 24,351개(97.6%), 최종 세 후보 RAscore(0.9995·0.99998·0.99987)·SCScore(4.46·4.07·3.87 vs 75백분위 3.90), "
        "REINVENT 15/482(3.1%), 8WFJ 대조군 4개 Vina·GNINA AUROC 0.50·짝지은 1/2·순위상관 1.00·자세 1.45 Å·1.52 Å는 모두 그대로 유지한다.",
    )
    add(
        "5:p2",
        para(5, 2),
        "⑴ 첫 등장 약어 'BBB'에 풀이를 넣는다: '혈뇌장벽(BBB) 예측과' (같은 문단 뒤에서는 'BBB'). "
        "⑵ CHEMBL4931612의 골격·치환기 설명에 SKILL.md 지정 치환기를 반영한다: "
        "'이환식 옥타하이드로피롤로피리딘에 하이드록시메틸과 트리플루오로메틸벤조일이 붙고 입체중심 2개를 가져'. "
        "⑶ 기존 수치(TPSA 32.8~60.9 vs 비토퍼틴 79.8 Å², 32.8 Å², BBB 0.968, SCScore 4.46·3.87)와 마지막 경향 한정 문장은 그대로 유지한다.",
    )
    add(
        "7:p0",
        para(7, 0),
        "⑴ 첫 등장 재도킹 오차에 '평균제곱근편차(RMSD)' 풀이를 넣는다(예: '기준 리간드 재도킹 오차(평균제곱근편차, RMSD)가 3.776 Å로'). "
        "⑵ '8WFJ 검증 단계(F-1)'를 '8WFJ 1차 활성 판별 검증(F-1)'으로 명확히 쓴다. "
        "⑶ 나머지 모든 숫자·사실(9J8D 3.776 Å·5개 제외, 8WFJ ALX-5407 1.520 Å, 대조군 4개 AUROC 0.50·1/2, Vina 1.45 Å·GNINA 1.52 Å·순위상관 1.00, F-1 후속 후보 0건·순위 미사용)은 그대로 유지한다.",
    )
    add(
        "8:p2",
        para(8, 2),
        "기존 내용과 숫자는 모두 그대로 두고, 첫 등장하는 'EF@1%'만 '상위 1% 농축 배수(EF@1%)'로 풀어 쓴다.",
    )
    add(
        "8:p4",
        para(8, 4),
        "기존 내용과 숫자는 모두 그대로 두고, 'AMES'만 3절과 표기를 통일해 'Ames'로 고친다.",
    )
    add(
        "8:p8",
        para(8, 8),
        "⑴ '네 분자 모두'를 '최종 세 후보와 비토퍼틴 네 분자 모두'로 지시 대상을 명확히 한다. "
        "⑵ '학습 절반 이상이 가진 흔한 조각이 43~49%를 가져간다.' 바로 뒤에 SKILL.md 필수 결론 한 문장을 추가한다: "
        "'후보가 상위에 오른 이유는 모델의 통찰이 아니라 점수를 깎일 특징이 없었다는 것이다.' "
        "⑶ 기존 모든 숫자(84.6~90.2%, 90.0%, 97.8%, 0.31, 43~49%, 35개 vs 13~14개, 4.2% vs 10.5~21.3%)와 문장 흐름은 유지한다.",
    )
    add(
        "8:fig8",
        cap(8, 0),
        "그림 8 캡션의 사실관계 오류를 본문 8절 3문단과 일치하게 바로잡는다. "
        "본문 사실: 가까운 구간(Tanimoto ≥ 0.4)은 활성 표본이 적은 게 아니라 무작위 배경 표본이 부족해(≥0.4 20개, ≥0.6 0개) 애초에 잴 수 없고, "
        "먼 구간 [0.0, 0.3)은 판별력이 낮으며(AUROC 0.413), 후보가 속한 [0.3, 0.4) 구간은 활성 표본이 5개뿐이라 신뢰구간이 넓다. "
        "원래의 높은 AUROC(0.917)는 가까운 활성과 먼 배경을 가른 값이다. "
        "캡션은 '그림 8.'로 시작하는 1~2문장으로 간결하게 작성하고, 본문 상세 수치를 중복 나열하지 않되 '가까운 구간은 배경 표본 부족으로 측정 불가, 먼 구간과 후보 구간은 판별력 저하 또는 활성 표본 부족으로 넓은 신뢰구간'이라는 정확한 해석을 담는다.",
    )
    add(
        "9:p5",
        para(9, 5),
        "기존 내용과 숫자는 모두 그대로 두고, 문단 첫 단어 'PPOX에'만 'PPOX(프로토포르피리노겐 산화효소)에'로 첫 등장 풀이를 추가한다.",
    )

    sec10_full = "\n".join(sec[9]["paragraphs"])
    add(
        "10:p0",
        sec10_full,
        "10절 전체(현재 3문단, 특히 3문단이 11문장·900자 이상으로 과밀)를 균형 잡힌 3문단(각 4~5문장, 420~480자 내외)으로 재분배한다. "
        "이 슬롯은 그 **첫째 문단**이다. 담을 내용: "
        "⑴ 1~9절 ChEMBL 선별 vs 10절 신규 설계(새로 만든 분자) 구분, "
        "⑵ Track 1(비토퍼틴 시드)·Track 2(CHEMBL4575765·CHEMBL4931612 시드)·대조 Track 3(CHEMBL3717903·CHEMBL5005384 시드, 8WFJ 도킹 제외)에 같은 예산 2,048회씩과 사전 확정 1~6단계를 적용해 최종 통과가 세 트랙 모두 0개이며 사후 임계값 완화 없음(완화 풀은 마지막 생존 단계 대표일 뿐), "
        "⑶ 가장 크게 거른 3단계 물성(Track 1 876→29·96.7%, Track 2 378→4·98.9%, Track 3 215→11·94.9%)의 원인이 3절(상한 140 Å²)에 없던 프로젝트 선택값 TPSA 하한 90 Å²라는 점, "
        "⑷ Track 2의 2단계 손실(시드와의 Tanimoto 유사도 Tc(시드)만으론 991개, Tc(학습) ≥ 0.30이 613개를 추가로 떨어뜨려 378개; Track 1은 34개뿐).",
    )
    add(
        "10:p1",
        "(위 10:p0 원문에서 재분배하는 둘째 문단)",
        "균형 재분배한 10절의 **둘째 문단**(4~5문장, 420~480자 내외)이다. 담을 내용: "
        "⑴ Track 1 대표 LO_T1_0640(비토퍼틴 BBB 0.801→0.432, TPSA 79.8→100.0 Å², SCScore 4.31→3.42, 6단계 활성·선택성 통과, 유일 탈락 사유는 시드 0.963에서 온 DILI 0.948), "
        "⑵ Track 2 대표 LO_T2_0813(CHEMBL4931612 BBB 0.899→0.421, 고정 ADMET 5종·6단계 통과, 극성기 추가 과정에서 합성 복잡도 상승해 유일 탈락 사유는 시드 4.457에서 온 SCScore 4.555 > 3.90), "
        "⑶ 두 병목은 서로 다르며 둘 다 시드 결함에서 유래, "
        "⑷ Track 1·2 대표의 8WFJ 포켓 기하(15/17·17/17)는 선언된 사후 주석이고 같은 기준 배경 통과율 459/589와 함께 읽으므로 활성 근거가 아니며, 이 대표 도킹 5건은 표 3의 629개에 합산하지 않았다.",
    )
    add(
        "10:p2",
        "(위 10:p0 원문에서 재분배하는 셋째 문단)",
        "균형 재분배한 10절의 **셋째 문단**(4~5문장, 420~480자 내외)이다. 담을 내용: "
        "⑴ 대조 Track 3 두 시드 구별(CHEMBL3717903은 DILI 0.443·SCScore 3.87로 두 조건을 모두 통과하는 유일한 1차 후보; CHEMBL5005384는 고정 ADMET 5종 통과·BBB 0.709로 가장 낮지만 SCScore 4.27 > 3.90), "
        "⑵ Track 3 역시 869 → 215 → 11 → 0으로 0/2,048이며, 2단계 생존 215개 중 TPSA 90~135(11개)와 SCScore ≤ 3.90(34개)의 교집합은 0개, "
        "⑶ 갈래별 결과: CHEMBL3717903 갈래는 542 → 62 → 0으로 3단계 TPSA에서 전멸, 3단계를 넘은 11개는 전부 CHEMBL5005384 쪽에서 나와 4단계 SCScore(4.10~4.76)에서 탈락(이 중 6개는 BBB 0.357~0.495·고정 ADMET 5종·6단계 통과, 유일 탈락 사유 SCScore), "
        "⑷ 진단: 단순 유사도 기반 생성만으로는 말초 제한(TPSA 90~135 Å², BBB < 0.50)과 합성 접근성(SCScore ≤ 3.90)을 동시에 달성하지 못했고 시드를 바꿔도 달라지지 않았다, "
        "⑸ 적용 범위 한 줄: 로컬 CPU 자원 제약으로 사전학습 Mol2Mol 샘플링에 한정했으며, 다목적 강화학습(RL, BBB·DILI·SCScore 동시 보상)은 후속 과제다(그림 11).",
    )
    return slots


def main():
    man_path = ROOT / "report/manuscript.json"
    man = json.loads(man_path.read_text(encoding="utf-8-sig"))
    slots = build_slots(man)

    prompt = (
        "아래 JSON은 제출 직전 한국어 연구 보고서 원고에서 핀셋 교정할 자리만 뽑은 것이다. "
        "키 하나가 본문 한 문단(또는 표·그림 캡션 하나)이며, `현재_문장`이 현재 원고, `고칠_점`이 이번에 반영할 수정 지시다.\n\n"
        "키를 그대로 유지한 JSON 객체 하나로만 답하라. 각 값은 해당 자리에 바로 들어갈 완성된 한국어 문자열 하나다.\n\n"
        "필수 규칙:\n"
        "- 주어진 숫자·분자 ID·인용 번호 [1]~[9]·단위를 임의로 바꾸거나 새 숫자를 만들지 않는다.\n"
        "- 금지어('동결', '씨앗', '활성 의견', '[L1]' 등 임시 인용, CSV 열 이름, 내부 파일명, 집필 지시문/메타 어투)를 절대 쓰지 않는다.\n"
        "- 보고서 본문 평서체(…이다/…했다)를 유지한다.\n"
        "- 10절 3문단(10:p0, 10:p1, 10:p2)은 각 4~5문장·420~480자 안팎으로 균형 있게 맞추고, '파레토 대표'를 '후보'로 부르지 않는다.\n"
        "- JSON 바깥에는 아무것도 출력하지 않는다.\n\n"
        + json.dumps(slots, ensure_ascii=False, indent=1)
    )

    skill_text = (ROOT / "skill/epp-glyt1-report/SKILL.md").read_text(encoding="utf-8")
    req = {
        "model": MODEL,
        "temperature": 0,
        "max_tokens": 16384,
        "response_format": {"type": "json_object"},
        "messages": [
            {"role": "system", "content": skill_text},
            {"role": "user", "content": prompt},
        ],
    }

    req_path = OUT / "solar-request.json"
    req_path.write_text(json.dumps(req, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    req_sha = hashlib.sha256(req_path.read_bytes()).hexdigest()

    t0 = time.perf_counter()
    resp = requests.post(
        ENDPOINT,
        json=req,
        headers={"Authorization": "Bearer " + get_key()},
        timeout=(20, 300),
        allow_redirects=False,
    )
    elapsed = round(time.perf_counter() - t0, 3)
    if resp.status_code != 200:
        raise RuntimeError(f"Upstage Solar HTTP {resp.status_code}: {resp.text[:500]}")

    data = resp.json()
    model_used = data.get("model", "")
    if not re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", model_used):
        raise ValueError(f"Unexpected model: {model_used}")
    choice = data["choices"][0]
    receipt = {
        **{k: data[k] for k in ("id", "created", "model", "usage") if k in data},
        "provider": "Upstage",
        "api_endpoint": ENDPOINT,
        "elapsed_seconds": elapsed,
        "finish_reason": choice.get("finish_reason"),
        "request_sha256": req_sha,
        "content": choice["message"]["content"],
    }
    resp_path = OUT / "solar-response.json"
    resp_path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    fixes = json.loads(receipt["content"])
    print(f"OK model={model_used} elapsed={elapsed}s finish={receipt['finish_reason']} keys={len(fixes)}")
    for k in slots:
        val = fixes[k]
        sents = len([s for s in re.split(r"(?<=[.?!])\s+", val.strip()) if s])
        print(f"\n=== {k} ({len(val)}자, ~{sents}문장) ===\n{val}")


if __name__ == "__main__":
    main()
