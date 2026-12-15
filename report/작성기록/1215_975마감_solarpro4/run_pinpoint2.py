"""Pass 2 pinpoint refinement via Solar Pro 4 (solar-pro4-260806) for 6 slots."""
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
    p1 = json.loads(json.loads((OUT / "solar-response.json").read_text(encoding="utf-8"))["content"])
    slots = {
        "2:p0": {
            "현재_문장": p1["2:p0"],
            "고칠_점": (
                "현재 767자·9문장에서 중복을 걷어내 **520자 이내·5~6문장**으로 압축한다. "
                "구체적으로: ⑴ '검증 오차가 구분되지 않으면 RF를 채택한다'는 규칙 설명을 문단 안에서 **한 번만** 쓰고 두 번째 반복 문장을 합친다. "
                "⑵ '실험 전 사전에 확정한'의 겹말을 '사전에 확정한'으로 고친다. "
                "⑶ 아래 숫자·기호는 단 하나도 빠뜨리지 않는다: pIC₅₀(−log₁₀ IC₅₀), 305개(학습 213·검증 46·시험 46), "
                "Random Forest(RF)·Chemprop 검증 MAE(평균절대오차) 0.781·0.786, `Chemprop − RF = +0.005`, "
                "짝지은 골격 재표집 95% 구간 −0.068~+0.141(0 포함), 라벨 치환 500개 중 42개(p = 0.086, 귀무 산포 0.703~1.111), "
                "계산 비용은 근거 아님, 앙상블 사후 단순 평균 재집계(시험 MAE 1.021 vs RF 0.981, 순위 상관 0.826 vs RF 0.881, 외부 특허 49개 특이도 0.00 vs Chemprop 1.00, 새 학습·순위 재계산 없음), 그림 1 인용."
            ),
        },
        "8:p8": {
            "현재_문장": p1["8:p8"],
            "고칠_점": (
                "문단 네 번째 문장의 '네 분자 모두'만 '최종 세 후보와 비토퍼틴 네 분자 모두'로 고친다. "
                "나머지 문장과 숫자·결론('후보가 상위에 오른 이유는 모델의 통찰이 아니라 점수를 깎일 특징이 없었다는 것이다.')은 한 글자도 바꾸지 않는다."
            ),
        },
        "8:fig8": {
            "현재_문장": p1["8:fig8"],
            "고칠_점": (
                "SKILL.md 규칙('그림 8~11 캡션에 본문의 상세 수치를 중복 나열하지 않고 1~2문장으로 간결하게')에 맞춰 "
                "괄호 속 상세 수치(≥0.4 20개, ≥0.6 0개, AUROC 0.413, 5개, 0.917 등)를 빼고 1~2문장(130~160자)으로 다듬는다. "
                "반드시 담을 핵심 해석: 학습 유사도 구간별 RF 회수 성능과 출처를 함께 보여 주며, "
                "가까운 구간은 배경 표본이 부족해 잴 수 없고, 먼 구간과 후보 구간은 판별력이 낮거나 활성 표본이 적어 신뢰구간이 넓으며, "
                "원래의 높은 AUROC는 가까운 활성과 먼 배경을 가른 값이다. '그림 8.'로 시작한다."
            ),
        },
        "10:p0": {
            "현재_문장": p1["10:p0"],
            "고칠_점": (
                "⑴ 맨 끝의 'Track 3의 두 시드는 서로 다르다 …' 문장을 **삭제**한다(10:p2와 중복됨). "
                "⑵ 나머지 문장의 군더더기를 압축해 **520자 이내·5문장**으로 정리한다. "
                "⑶ 유지할 필수 사실·숫자: 1~9절 ChEMBL 선별 vs 10절 새로 만든 분자, Track 1(비토퍼틴)·Track 2(CHEMBL4575765·CHEMBL4931612)·대조 Track 3(CHEMBL3717903·CHEMBL5005384, 8WFJ 도킹 제외) 각 2,048회·사전 확정 1~6단계 적용, "
                "세 트랙 모두 최종 통과 0개(0/2,048)·사후 임계값 완화 없음(완화 풀은 대표일 뿐), "
                "3단계 물성 제거(Track 1 876→29·96.7%, Track 2 378→4·98.9%, Track 3 215→11·94.9%)의 원인인 프로젝트 선택값 TPSA 하한 90 Å²(3절엔 상한 140 Å²만), "
                "Track 2 2단계 손실(시드와의 Tanimoto 유사도 Tc(시드) 991개에서 Tc(학습) ≥ 0.30이 613개 추가 제거해 378개, Track 1은 34개)."
            ),
        },
        "10:p1": {
            "현재_문장": p1["10:p1"],
            "고칠_점": (
                "내용과 숫자는 하나도 빼지 말고 문장만 군더더기 없이 다듬어 **480자 이내·4~5문장**으로 압축한다. "
                "유지할 필수 수치·사실: LO_T1_0640(비토퍼틴 BBB 0.801→0.432, TPSA 79.8→100.0 Å², SCScore 4.31→3.42, 6단계 통과, 유일 탈락 사유 시드 0.963에서 온 DILI 0.948), "
                "LO_T2_0813(CHEMBL4931612 BBB 0.899→0.421, 고정 ADMET 5종·6단계 통과, 극성기 추가에 따른 복잡도 상승으로 유일 탈락 사유 시드 4.457에서 온 SCScore 4.555 > 3.90), "
                "두 병목은 서로 다르며 모두 시드 결함, 8WFJ 포켓 기하(15/17·17/17)는 선언된 사후 주석·배경 459/589·활성 근거 아님·도킹 5건 표 3의 629개 미합산."
            ),
        },
        "10:p2": {
            "현재_문장": p1["10:p2"],
            "고칠_점": (
                "내용과 숫자는 하나도 빼지 말고 문장을 간결하게 압축해 **560자 이내·5문장**으로 정리한다. "
                "유지할 필수 수치·사실: 대조 Track 3 두 시드 구별(CHEMBL3717903 DILI 0.443·SCScore 3.87로 두 조건 통과 유일 1차 후보, CHEMBL5005384 고정 ADMET 5종 통과·BBB 0.709 최저이나 SCScore 4.27 > 3.90), "
                "생존 869 → 215 → 11 → 0(0/2,048), 2단계 215개 중 TPSA 90~135(11개)와 SCScore ≤ 3.90(34개) 교집합 0개, "
                "CHEMBL3717903 갈래 542 → 62 → 0(3단계 TPSA 전멸), 11개 전원 CHEMBL5005384 갈래·4단계 SCScore(4.10~4.76) 탈락(6개는 BBB 0.357~0.495·고정 ADMET 5종·6단계 통과, 유일 탈락 SCScore), "
                "진단(단순 유사도 기반 생성만으로는 말초 제한 TPSA 90~135 Å²·BBB < 0.50과 합성 접근성 SCScore ≤ 3.90 동시 달성 불가, 시드 변경해도 동일), "
                "적용 범위 한 줄(로컬 CPU 자원 제약으로 사전학습 Mol2Mol 샘플링 한정, 다목적 강화학습(RL, BBB·DILI·SCScore 동시 보상)은 후속 과제, 그림 11)."
            ),
        },
    }

    prompt = (
        "아래 JSON의 6개 슬롯만 지시대로 정밀 압축·교정하라. "
        "키를 그대로 유지한 JSON 객체 하나로만 답하며, 각 값은 완성된 한국어 문단(또는 캡션) 문자열 하나다.\n"
        "규칙: 주어진 숫자·분자 ID·단위를 임의로 바꾸거나 빠뜨리지 않는다. 금지어('동결', '씨앗', '활성 의견', 메타 지시문)를 쓰지 않는다. "
        "목표 글자 수와 문장 수를 반드시 지킨다. JSON 바깥에는 아무것도 쓰지 않는다.\n\n"
        + json.dumps(slots, ensure_ascii=False, indent=1)
    )

    skill_text = (ROOT / "skill/epp-glyt1-report/SKILL.md").read_text(encoding="utf-8")
    req = {
        "model": MODEL,
        "temperature": 0,
        "max_tokens": 8192,
        "response_format": {"type": "json_object"},
        "messages": [
            {"role": "system", "content": skill_text},
            {"role": "user", "content": prompt},
        ],
    }

    req_path = OUT / "solar-request-2.json"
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
    resp_path = OUT / "solar-response-2.json"
    resp_path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    fixes = json.loads(receipt["content"])
    print(f"OK model={model_used} elapsed={elapsed}s finish={receipt['finish_reason']} keys={len(fixes)}")
    for k in slots:
        val = fixes[k]
        sents = len([s for s in re.split(r"(?<=[.?!])\s+", val.strip()) if s])
        print(f"\n=== {k} ({len(val)}자, ~{sents}문장) ===\n{val}")


if __name__ == "__main__":
    main()
