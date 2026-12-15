"""Second pinpoint pass: four slots that still need work."""
import json
from pathlib import Path

ROOT = Path(r"C:\Users\DS\deep-learning\기말과제\EPP_GlyT1")
OUT = Path(r"C:\Users\DS\AppData\Local\Temp\claude\s\352559434037\scratchpad")
first = json.loads(json.loads((OUT / "solar-response.json").read_text(encoding="utf-8"))["content"])

slots = {
    "1:p0": {"현재_문장": first["1:p0"], "고칠_점":
             "순서가 지시와 다르다. **첫 문장**이 '적혈구생성 프로토포르피린증(erythropoietic protoporphyria, EPP)에서 "
             "사람 글리신 수송체 1(GlyT1, SLC6A9)을 억제할 첫 실험 후보는 CHEMBL4575765다'는 뜻이 되어야 한다. "
             "**둘째 문장**에 두 ADMET 기준(고정 ADMET·선별군별 ADMET 중앙값) 상위 3개에 공통으로 남은 유일한 분자라는 이유와 "
             "첫 검증 질문(이 후보의 GlyT1 흡수 IC₅₀와 GlyT2 흡수 IC₅₀ 비교)을 둔다. "
             "그 뒤에 EPP가 페로킬라테이스(ferrochelatase, FECH) 기능 저하로 프로토포르피린 IX(protoporphyrin IX, PPIX)가 "
             "적혈구·피부·간에 쌓이는 질환이라는 정의와, 글리신(glycine) → GlyT1 → 헴 합성 → PPIX 축적의 사슬을 한 번만 잇고, "
             "이번 연구가 찾는 것이 비토퍼틴(bitopertin)과 다른 골격의 사람 GlyT1 억제 후보라는 선언으로 닫는다. "
             "외국어 병기는 각 용어의 첫 등장 자리에 그대로 붙인다. 숫자와 ID는 그대로 둔다."},
    "2:p3": {"현재_문장": first["2:p3"], "고칠_점":
             "집필 지시문이 본문에 그대로 남았다 — '…처럼 한 구절로 묶는다', '…캡션에 맡기고 본문에서는 되풀이하지 않는다' 두 군데를 없앤다. "
             "독자에게 하는 평서문으로만 쓴다. 담을 내용은 그대로다 — 전수 적용 CPU 추정이 RF 16,886초·Chemprop 6,338초"
             "(표본 49,152행 실측 RF 286.4초·Chemprop 107.5초를 전체 행 수로 환산한 값)로 채택한 RF 쪽이 2.7배 비쌌으므로 "
             "비용이 선정 근거가 아니었다는 것, 선정은 사전 확정 규칙이 했다는 것, 그림 2의 나머지 계산 규모"
             "(ADMET-AI 314초, GNINA 대조군 3,158초, REINVENT4 260초)다. 네 문장 이내."},
    "9:p1": {"현재_문장": first["9:p1"], "고칠_점":
             "첫 문장에 주어가 없어 문장이 끊긴다. '이 절은 …를 다루며 전부 선언된 사후 주석이라 후보 순위도 선별 기준도 다시 계산하지 않았다'처럼 "
             "완결된 한 문장으로 고친다. 또 '(P-gp(뇌 유출 수송체) 0.161 / 0.019 / 0.281)'의 괄호가 겹친다 — "
             "뇌 유출 수송체 P-gp라는 병기를 괄호 안에서 자연스럽게 읽히게 고친다. 나머지 문장과 숫자는 그대로 둔다."},
    "10:p1": {"현재_문장": first["10:p1"], "고칠_점":
              "'Tc(Tanimoto 유사도)(시드)'에서 괄호가 겹쳐 읽히지 않는다 — Tanimoto 유사도(Tc)를 먼저 풀고 뒤에서 Tc(시드)·Tc(학습)을 쓰는 식으로 고친다. "
              "또 'Track 3의 두 시드는 구별한다'는 집필 지시문 어투이므로 두 시드가 어떻게 다른지 바로 말하는 평서문으로 바꾼다. "
              "나머지 문장과 숫자는 그대로 둔다."},
}

prompt = """아래 JSON은 방금 교정한 한국어 연구 보고서 문단 가운데 아직 남은 문제를 고칠 자리다.
`현재_문장`이 지금 글이고 `고칠_점`이 고쳐야 할 내용이다.

키를 그대로 유지한 JSON 하나로만 답하라. 각 값은 그 자리에 들어갈 완성된 한국어 문단 하나다.

규칙:
- 새 숫자·새 분자 ID·새 주장을 만들지 않는다. 주어진 숫자, ID, 인용 번호, 단위는 그대로 옮긴다.
- 집필 지시형 종결("~쓴다/적는다/밝힌다/묶는다/구별한다")이나 메타 설명을 본문에 남기지 않는다.
- 보고서 본문체(…이다/…했다)를 유지하고 원문보다 길어지지 않게 한다.
- JSON 바깥에는 아무것도 쓰지 않는다.

""" + json.dumps(slots, ensure_ascii=False, indent=1)

req = {"model": "solar-pro4-260806", "temperature": 0, "max_tokens": 8192,
       "response_format": {"type": "json_object"},
       "messages": [{"role": "system", "content": (ROOT / "skill/epp-glyt1-report/SKILL.md").read_text(encoding="utf-8")},
                    {"role": "user", "content": prompt}]}
(OUT / "solar-request-2.json").write_text(json.dumps(req, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print("slots", len(slots))
