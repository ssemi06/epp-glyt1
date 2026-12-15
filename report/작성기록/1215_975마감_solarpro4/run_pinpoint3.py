"""Pass 3 compression via Solar Pro 4 (solar-pro4-260806) for Section 10 (3 balanced paragraphs)."""
import hashlib
import json
import os
import re
import time
from pathlib import Path

import requests

ROOT = Path(r"C:\Users\DS\deep-learning\기말과제\EPP_GlyT1")
OUT = ROOT / "report/작성기록/1215_975마감_solarpro4"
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


def main():
    p2 = json.loads(json.loads((OUT / "solar-response-2.json").read_text(encoding="utf-8"))["content"])
    slots = {
        "10:p0": {
            "현재_문장": p2["10:p0"],
            "고칠_점": (
                "현재 777자·10문장이 너무 길다. 불필요한 접속어와 풀이를 줄여 **공백 포함 450~510자, 정확히 4~5문장**으로 압축하라. "
                "예시처럼 짝지은 수치를 괄호·기호로 묶어라: "
                "⑴ 1~9절 ChEMBL 선별과 달리 10절은 새로 만든 분자 시험, "
                "⑵ Track 1(비토퍼틴)·Track 2(CHEMBL4575765·CHEMBL4931612)·대조 Track 3(CHEMBL3717903·CHEMBL5005384, 8WFJ 도킹 제외) 각 2,048회·사전 확정 1~6단계 적용 결과 세 트랙 모두 0/2,048·사후 완화 없음(완화 풀은 대표일 뿐), "
                "⑶ 최대 병목은 3단계 물성(Track 1 876→29·96.7%, Track 2 378→4·98.9%, Track 3 215→11·94.9%)이며 원인은 3절(상한 140 Å²)에 없던 프로젝트 선택값 TPSA 하한 90 Å², "
                "⑷ Track 2는 2단계에서도 시드와의 Tanimoto 유사도 Tc(시드) 991개 중 Tc(학습) ≥ 0.30이 613개를 덜어 378개(Track 1은 34개)가 되어 학습 화학에서 더 멀다."
            ),
        },
        "10:p1": {
            "현재_문장": p2["10:p1"],
            "고칠_점": (
                "현재 555자·4문장을 **공백 포함 430~470자, 정확히 4문장**으로 군더더기만 압축하라. "
                "모든 숫자·ID(LO_T1_0640, BBB 0.801→0.432, TPSA 79.8→100.0 Å², SCScore 4.31→3.42, DILI 0.948/시드 0.963; "
                "LO_T2_0813, CHEMBL4931612, BBB 0.899→0.421, 고정 ADMET 5종·6단계 통과, SCScore 4.555 > 3.90/시드 4.457; "
                "서로 다른 두 시드 결함; 8WFJ 포켓 기하 15/17·17/17 사후 주석·배경 459/589·활성 근거 아님·대표 도킹 5건 표 3의 629개 미합산)는 유지한다."
            ),
        },
        "10:p2": {
            "현재_문장": p2["10:p2"],
            "고칠_점": (
                "현재 765자·7문장이 너무 길다. 문장 수를 줄이고 괄호를 활용해 **공백 포함 470~530자, 정확히 5문장**으로 압축하라. "
                "유지할 필수 수치·사실: "
                "⑴ 대조 Track 3 두 시드 구별(CHEMBL3717903은 DILI 0.443·SCScore 3.87로 두 조건 통과 유일 1차 후보, CHEMBL5005384는 고정 ADMET 5종 통과·BBB 0.709 최저이나 SCScore 4.27 > 3.90), "
                "⑵ 생존 869 → 215 → 11 → 0(0/2,048), 2단계 215개 중 TPSA 90~135(11개)와 SCScore ≤ 3.90(34개) 교집합 0개, "
                "⑶ 갈래별: CHEMBL3717903은 542 → 62 → 0(3단계 TPSA 전멸), 11개 전원 CHEMBL5005384 갈래·4단계 SCScore(4.10~4.76) 탈락(6개는 BBB 0.357~0.495·고정 ADMET 5종·6단계 통과, 유일 탈락 SCScore), "
                "⑷ 진단(단순 유사도 기반 생성만으로는 말초 제한 TPSA 90~135 Å²·BBB < 0.50과 합성 접근성 SCScore ≤ 3.90 동시 달성 불가, 시드 변경해도 동일), "
                "⑸ 로컬 CPU 자원 제약으로 사전학습 Mol2Mol 샘플링 한정, 다목적 강화학습(RL, BBB·DILI·SCScore 동시 보상)은 후속 과제(그림 11)."
            ),
        },
    }

    prompt = (
        "아래 10절 3개 문단(10:p0, 10:p1, 10:p2)을 **반드시 각 4~5문장, 공백 포함 430~530자 이내**로 압축하라. "
        "목표 글자 수를 넘기지 않는 것이 최우선이며, 주어진 숫자와 ID는 단 하나도 빠뜨리지 마라. "
        "키를 유지한 JSON 객체 하나로만 답하라.\n\n"
        + json.dumps(slots, ensure_ascii=False, indent=1)
    )

    skill_text = (ROOT / "skill/epp-glyt1-report/SKILL.md").read_text(encoding="utf-8")
    req = {
        "model": MODEL,
        "temperature": 0,
        "max_tokens": 4096,
        "response_format": {"type": "json_object"},
        "messages": [
            {"role": "system", "content": skill_text},
            {"role": "user", "content": prompt},
        ],
    }

    req_path = OUT / "solar-request-3.json"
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
    resp_path = OUT / "solar-response-3.json"
    resp_path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    fixes = json.loads(receipt["content"])
    print(f"OK model={model_used} elapsed={elapsed}s finish={receipt['finish_reason']} keys={len(fixes)}")
    for k in slots:
        val = fixes[k]
        sents = len([s for s in re.split(r"(?<=[.?!])\s+", val.strip()) if s])
        print(f"\n=== {k} ({len(val)}자, ~{sents}문장) ===\n{val}")


if __name__ == "__main__":
    main()
