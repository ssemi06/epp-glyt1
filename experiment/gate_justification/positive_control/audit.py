"""관문 감사 4종 — 각 관문이 알려진 활성 분자를 얼마나 떨어뜨리는가.

이 감사는 동결된 선별을 바꾸지 않는다. 선언된 사후 점검이다.

  1. 관문별 양성 대조 탈락률 · 기준 출처 등급 · 자동 분류    → gate_dropout_matrix.csv
  2. 학습 유사도 하한 0.30 대 0.631 반사실 점검              → similarity_counterfactual.csv
  3. 전체 깔때기 양성 대조군 종단 통과율                      → funnel_positive_control.csv
  4. CHEMBL4575765 유일 교집합 강건성                         → robustness_*.csv

누수 방지
  - 양성 대조군은 전부 GlyT1 실측이 있는 분자이므로 "기측정 분자 제외" 단계는 우회한다.
  - 학습 유사도는 자기 자신을 뺀 LOO 최근접 유사도로 잰다(features.py).
  - RF 예측은 121개에서 학습 내 예측이다. 미학습 보관 실측 183개를 늘 별도 열로 함께 집계한다.

    python -X utf8 experiment/gate_justification/positive_control/audit.py
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(HERE))

import features as F  # noqa: E402

RULE = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))
GATE_SPEC = json.loads((EXP / "selection_audit/admet_gate.json").read_text(encoding="utf-8"))
ORDER_SUMMARY = pd.read_csv(EXP / "filter_ablation/order_summary.csv")
FUNNEL = pd.read_csv(EXP / "scaffold_quota/screening_funnel.csv").set_index("stage")

PROBABILITY_ENDPOINTS = ("hERG", "AMES", "DILI", "CYP3A4_Veith")
SOLUBILITY = "Solubility_AqSolDB"
ADMET_ENDPOINTS = (*PROBABILITY_ENDPOINTS, SOLUBILITY)
SCSCORE_GATE = 3.90
LOO_P5 = 0.631          # 학습 213개 LOO 최근접 이웃 유사도의 5백분위 (gate_justification/summary.json)
CAP = 3
PRIORITY = "CHEMBL4575765"
FROZEN_FINALISTS = ("CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903")
BOOTSTRAP, SEED = 1000, 20261217
EXTERNAL_PARENTS = 2595427
INERT_BACKGROUND = 0.01     # 배경 탈락률이 이보다 낮으면 그 관문은 배경에서 하는 일이 없다
OVERSTRICT_POSITIVE = 0.50  # 알려진 활성의 과반을 잃으면 과엄격


# ----------------------------------------------------------------------------- 공통

def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def standalone(gate):
    """filter_ablation의 24가지 순서 전수 계산에서 그 관문을 맨 앞에 뒀을 때의 탈락 수."""
    row = ORDER_SUMMARY[ORDER_SUMMARY.cohort.eq("library") & ORDER_SUMMARY.source.eq("all")
                        & ORDER_SUMMARY.gate.eq(gate)].iloc[0]
    return int(row.first_fail_max)


def classify(background_rate, positive_rate):
    """대조군 한 집단만 놓고 본 분류. 배경이 무력인지는 여기서 보지 않는다."""
    if positive_rate > background_rate:
        return "역행"
    if positive_rate >= OVERSTRICT_POSITIVE:
        return "과엄격"
    return "작동"


SEVERITY = {"작동": 0, "과엄격": 1, "역행": 2}


def combine(background_rate, by_cohort):
    """종합 분류. 배경에서 하는 일이 없으면 무력이 먼저다 — 양성 대조 비율은 분모가 작아 흔들린다."""
    if background_rate < INERT_BACKGROUND:
        return "무력"
    classes = [classify(background_rate, rate) for rate in by_cohort if rate is not None]
    return max(classes, key=SEVERITY.get) if classes else "판정보류"


# ------------------------------------------------------- 1. 관문별 양성 대조 탈락률

def gate_rules():
    """관문 하나를 '통과 여부를 돌려주는 함수' 하나로 적는다. 배경과 대조군에 같은 함수를 쓴다."""
    def passes(column, limit, direction):
        if direction == "le":
            return lambda t: t[column].to_numpy() <= limit
        if direction == "lt":
            return lambda t: t[column].to_numpy() < limit
        return lambda t: t[column].to_numpy() >= limit

    return [
        dict(id="G01", gate="RF 예측 활성", rule=f"RF 예측 pIC50 >= {RULE['min_predicted_pIC50']}",
             grade="프로젝트 운영값", background="외부 모분자",
             check=passes("RF", RULE["min_predicted_pIC50"], "ge")),
        dict(id="G02", gate="비토퍼틴 비유사", rule=f"Tanimoto <= {RULE['max_bitopertin_similarity']} 이고 골격이 다름",
             grade="프로젝트 운영값", background="외부 모분자",
             check=lambda t: (t.bitopertin_similarity.to_numpy() <= RULE["max_bitopertin_similarity"])
             & ~t.same_bitopertin_scaffold.to_numpy()),
        dict(id="G03", gate="학습 유사도 지지", rule=f"최근접 학습 Tanimoto >= {RULE['min_nearest_train_similarity']}",
             grade="프로젝트 운영값", background="외부 모분자",
             check=passes("nearest_train_similarity", RULE["min_nearest_train_similarity"], "ge")),
        dict(id="G04", gate="물성 4종 동시", rule="분자량·logP·TPSA·ESOL 전부 통과",
             grade="혼합(문헌 2 · 프로젝트 3)", background="물성 관문 입력",
             check=lambda t: (t.mw_da.to_numpy() <= RULE["max_mw_da"])
             & (t.logP.to_numpy() >= RULE["min_logP"]) & (t.logP.to_numpy() <= RULE["max_logP"])
             & (t.tpsa_A2.to_numpy() <= RULE["max_tpsa_A2"])
             & (t.esol_logS.to_numpy() >= RULE["min_esol_logS_mol_L"])),
        dict(id="G04a", gate="· 분자량", rule=f"MW <= {RULE['max_mw_da']} Da", grade="프로젝트 운영값",
             background="물성 관문 입력", check=passes("mw_da", RULE["max_mw_da"], "le")),
        dict(id="G04b", gate="· logP 하한", rule=f"logP >= {RULE['min_logP']}", grade="프로젝트 운영값",
             background="물성 관문 입력", check=passes("logP", RULE["min_logP"], "ge")),
        dict(id="G04c", gate="· logP 상한", rule=f"logP <= {RULE['max_logP']}", grade="문헌 정의",
             background="물성 관문 입력", check=passes("logP", RULE["max_logP"], "le")),
        dict(id="G04d", gate="· TPSA", rule=f"TPSA <= {RULE['max_tpsa_A2']} A^2", grade="문헌 정의",
             background="물성 관문 입력", check=passes("tpsa_A2", RULE["max_tpsa_A2"], "le")),
        dict(id="G04e", gate="· ESOL 용해도", rule=f"예측 logS >= {RULE['min_esol_logS_mol_L']}",
             grade="프로젝트 운영값", background="물성 관문 입력",
             check=passes("esol_logS", RULE["min_esol_logS_mol_L"], "ge")),
        dict(id="G05", gate="Lipinski Ro5", rule="MW 500·logP 5·HBD 5·HBA 10 위반 <= 1개",
             grade="문헌 정의", background="통과군",
             check=lambda t: t.ro5_violations.to_numpy() <= 1),
        dict(id="G06", gate="Veber", rule="회전결합 <= 10 이고 TPSA <= 140 A^2", grade="문헌 정의",
             background="통과군",
             check=lambda t: (t.rotatable_bonds.to_numpy() <= 10)
             & (t.tpsa_A2.to_numpy() <= RULE["max_tpsa_A2"])),
        dict(id="G07", gate="고정 ADMET 5종", rule="hERG·AMES·DILI·CYP3A4 < 0.5 이고 용해도 >= -5",
             grade="혼합(도구 4 · 프로젝트 1)", background="통과군", check=admet_pass),
        *[dict(id=f"G07{letter}", gate=f"· {endpoint}", rule=f"{endpoint} < 0.5",
               grade="도구 기본값", background="통과군", check=passes(endpoint, 0.5, "lt"))
          for letter, endpoint in zip("abcd", PROBABILITY_ENDPOINTS)],
        dict(id="G07e", gate=f"· {SOLUBILITY}", rule=f"{SOLUBILITY} >= -5.0", grade="프로젝트 운영값",
             background="통과군", check=passes(SOLUBILITY, -5.0, "ge")),
        dict(id="G08", gate="SCScore", rule=f"SCScore <= {SCSCORE_GATE}", grade="프로젝트 운영값",
             background="통과군", check=passes("scscore", SCSCORE_GATE, "le")),
    ]


def admet_pass(table):
    keep = np.ones(len(table), dtype=bool)
    for endpoint in PROBABILITY_ENDPOINTS:
        keep &= table[endpoint].to_numpy() < 0.5
    return keep & (table[SOLUBILITY].to_numpy() >= -5.0)


def background_dropout(spec, pool, properties):
    """관문의 배경 단독 탈락 수와 그 모집단 크기. 기존 동결 집계와 어긋나면 멈춘다."""
    if spec["background"] == "외부 모분자":
        gate = {"G01": "activity", "G02": "reference", "G03": "train_support"}[spec["id"]]
        return standalone(gate), EXTERNAL_PARENTS
    table = properties if spec["background"] == "물성 관문 입력" else pool
    dropped = int((~spec["check"](table)).sum())
    if spec["id"] == "G04" and dropped != 26285:
        raise ValueError("물성 묶음 탈락이 동결된 26,285개와 다르다")
    if spec["id"] == "G07" and dropped != GATE_SPEC["excluded"]:
        raise ValueError("고정 ADMET 탈락이 동결된 집계와 다르다")
    if spec["id"].startswith("G07") and spec["id"] != "G07":
        endpoint = spec["gate"].removeprefix("· ")
        if dropped != GATE_SPEC["per_endpoint_excluded"][endpoint]:
            raise ValueError(f"{endpoint} 단독 탈락이 동결된 집계와 다르다")
    return dropped, len(table)


def gate_matrix(controls, pool, properties):
    cohorts = ("potent121", "heldout183")
    rows = []
    for spec in gate_rules():
        dropped, size = background_dropout(spec, pool, properties)
        background_rate = dropped / size
        entry = {"관문ID": spec["id"], "관문": spec["gate"], "규칙": spec["rule"],
                 "기준_출처등급": spec["grade"], "배경_모집단": spec["background"],
                 "배경_n": size, "배경_탈락": dropped, "배경_단독_탈락률": background_rate}
        rates = []
        for cohort in cohorts:
            group = controls[controls.cohort.eq(cohort)]
            failed = int((~spec["check"](group)).sum())
            rate = failed / len(group)
            rates.append(rate)
            entry[f"{cohort}_n"] = len(group)
            entry[f"{cohort}_탈락"] = failed
            entry[f"{cohort}_탈락률"] = rate
            entry[f"{cohort}_분류"] = classify(background_rate, rate)
        reference = controls[controls.cohort.eq("bitopertin")]
        entry["비토퍼틴_탈락"] = int((~spec["check"](reference)).sum())
        entry["자동분류"] = combine(background_rate, rates)
        rows.append(entry)
    return pd.DataFrame(rows)


# --------------------------------------------- 2. 유사도 하한 0.30 대 0.631 반사실

def panels(pool, thresholds, label):
    """고정/중앙값 ADMET 규칙을 같은 순서 규칙으로 적용해 패널과 상위 3개를 만든다."""
    fails = np.zeros(len(pool), dtype=bool)
    for endpoint in PROBABILITY_ENDPOINTS:
        fails |= pool[endpoint].to_numpy() >= thresholds[endpoint]
    fails |= pool[SOLUBILITY].to_numpy() < thresholds[SOLUBILITY]
    eligible = pool.loc[~fails]
    within = eligible.groupby("scaffold", sort=False).cumcount() + 1
    kept = eligible.loc[within.to_numpy() <= CAP]
    return {"rule": label, "admet_pass": len(eligible), "panel": len(kept),
            "scaffolds": int(kept.scaffold.nunique()),
            "top3": kept.molecule_id.head(3).tolist(), "ids": kept.molecule_id}


def ordered_pool(pool):
    table = pool.copy()
    table["numeric_id"] = table.molecule_id.str.removeprefix("CHEMBL").astype(int)
    table = table.sort_values(["predicted_pIC50", "nearest_train_similarity", "numeric_id"],
                              ascending=[False, False, True]).reset_index(drop=True)
    np.testing.assert_array_equal(table.qualified_rank, np.arange(1, len(table) + 1))
    return table


def fixed_thresholds():
    values = {c["endpoint"]: c["value"] for c in GATE_SPEC["thresholds"]}
    return {**{e: values[e] for e in PROBABILITY_ENDPOINTS}, SOLUBILITY: values[SOLUBILITY]}


def median_thresholds(sample):
    return {endpoint: float(np.median(sample[endpoint].to_numpy())) for endpoint in ADMET_ENDPOINTS}


def similarity_counterfactual(pool):
    frozen_panel = panels(pool, fixed_thresholds(), "fixed")
    frozen_median = panels(pool, median_thresholds(pool), "median")
    if frozen_panel["panel"] != 996 or frozen_median["panel"] != 1048:
        raise ValueError("동결된 패널 크기(996 · 1,048)를 재현하지 못했다")
    frozen_ids = set(frozen_panel["ids"])

    rows = []
    # 0.30(동결)과 0.631(LOO 5백분위)이 주 비교다. 사이의 둥근 값은 변화가 어디서 일어나는지 보려고 넣는다.
    for threshold in (RULE["min_nearest_train_similarity"], 0.35, 0.40, 0.45, 0.50, LOO_P5):
        subset = pool.loc[pool.nearest_train_similarity.to_numpy() >= threshold].copy()
        subset["qualified_rank"] = np.arange(1, len(subset) + 1)
        for label, cutoffs in (("fixed", fixed_thresholds()),
                               ("median_recomputed", median_thresholds(subset) if len(subset) else None),
                               ("median_frozen", median_thresholds(pool))):
            if cutoffs is None:
                continue
            result = panels(subset, cutoffs, label)
            rows.append({
                "유사도_하한": threshold, "ADMET_규칙": label,
                "통과군": len(subset), "통과군_골격": int(subset.scaffold.nunique()),
                "ADMET_통과": result["admet_pass"], "패널_골격당3": result["panel"],
                "패널_골격": result["scaffolds"],
                "기존996_패널_잔존": len(frozen_ids & set(result["ids"])),
                "동결_최종3_잔존": sum(i in set(result["ids"]) for i in FROZEN_FINALISTS),
                "상위1": result["top3"][0] if result["top3"] else "",
                "상위2": result["top3"][1] if len(result["top3"]) > 1 else "",
                "상위3": result["top3"][2] if len(result["top3"]) > 2 else "",
                f"{PRIORITY}_패널잔존": PRIORITY in set(result["ids"]),
            })
    return pd.DataFrame(rows), frozen_panel, frozen_median


# ----------------------------------------- 3. 전체 깔때기 양성 대조군 종단 통과율

def funnel_positive_control(controls):
    stages = [
        ("0_화학범위", lambda t: t.chemical_scope.eq("in_scope").to_numpy()),
        ("1_RF활성_6.5", lambda t: t.RF.to_numpy() >= RULE["min_predicted_pIC50"]),
        ("2_비토퍼틴_비유사", lambda t: (t.bitopertin_similarity.to_numpy()
                                        <= RULE["max_bitopertin_similarity"])
         & ~t.same_bitopertin_scaffold.to_numpy()),
        ("3_학습유사도_0.30", lambda t: t.nearest_train_similarity.to_numpy()
         >= RULE["min_nearest_train_similarity"]),
        ("4_물성", lambda t: (t.mw_da.to_numpy() <= RULE["max_mw_da"])
         & (t.logP.to_numpy() >= RULE["min_logP"]) & (t.logP.to_numpy() <= RULE["max_logP"])
         & (t.tpsa_A2.to_numpy() <= RULE["max_tpsa_A2"])
         & (t.esol_logS.to_numpy() >= RULE["min_esol_logS_mol_L"])),
        ("5_Lipinski", lambda t: t.ro5_violations.to_numpy() <= 1),
        ("6_고정ADMET", admet_pass),
    ]
    rows = []
    for cohort, group in controls.groupby("cohort", sort=False):
        alive = group
        start = len(group)
        for name, check in stages:
            before = len(alive)
            alive = alive.loc[check(alive)]
            rows.append({"대조군": cohort, "단계": name, "입력": before, "생존": len(alive),
                         "탈락": before - len(alive),
                         "단계_탈락률": (before - len(alive)) / before if before else np.nan,
                         "출발_대비_생존율": len(alive) / start})
        before_cap = len(alive)
        ordered = alive.sort_values(["RF", "nearest_train_similarity", "molecule_key"],
                                    ascending=[False, False, True])
        capped = ordered.loc[(ordered.groupby("scaffold", sort=False).cumcount() + 1).to_numpy() <= CAP]
        rows.append({"대조군": cohort, "단계": "7_골격당3개상한", "입력": before_cap,
                     "생존": len(capped), "탈락": before_cap - len(capped),
                     "단계_탈락률": (before_cap - len(capped)) / before_cap if before_cap else np.nan,
                     "출발_대비_생존율": len(capped) / start})
    return pd.DataFrame(rows)


# ------------------------------------------- 4. CHEMBL4575765 유일 교집합 강건성

def intersection_report(fixed, median, top_n):
    left, right = fixed["ids"].head(top_n).tolist(), median["ids"].head(top_n).tolist()
    shared = [i for i in left if i in set(right)]
    return left, right, shared


def threshold_perturbation(pool):
    median_panel = panels(pool, median_thresholds(pool), "median")
    settings = [("동시", "전체 4종", level) for level in (0.45, 0.50, 0.55)]
    settings += [("개별", endpoint, level) for endpoint in PROBABILITY_ENDPOINTS
                 for level in (0.45, 0.55)]
    rows = []
    for mode, target, level in settings:
        cutoffs = dict(fixed_thresholds())
        for endpoint in PROBABILITY_ENDPOINTS:
            if target == "전체 4종" or endpoint == target:
                cutoffs[endpoint] = level
        fixed_panel = panels(pool, cutoffs, "fixed")
        _, _, shared = intersection_report(fixed_panel, median_panel, CAP)
        rows.append({"섭동": mode, "대상": target, "문턱": level,
                     "고정_ADMET통과": fixed_panel["admet_pass"], "고정_패널": fixed_panel["panel"],
                     "고정_상위3": "|".join(fixed_panel["top3"]),
                     "중앙값_상위3": "|".join(median_panel["top3"]),
                     "교집합_크기": len(shared), "교집합": "|".join(shared),
                     f"{PRIORITY}_유지": PRIORITY in shared})
    return pd.DataFrame(rows)


def topn_expansion(pool):
    fixed_panel = panels(pool, fixed_thresholds(), "fixed")
    median_panel = panels(pool, median_thresholds(pool), "median")
    rows = []
    for top_n in (3, 5, 10):
        left, right, shared = intersection_report(fixed_panel, median_panel, top_n)
        rows.append({"상위N": top_n, "고정_상위N": "|".join(left), "중앙값_상위N": "|".join(right),
                     "교집합_크기": len(shared), "교집합": "|".join(shared),
                     f"{PRIORITY}_포함": PRIORITY in shared})
    return pd.DataFrame(rows)


def bootstrap_median(pool):
    """통과군을 재표집해 중앙값 ADMET 기준을 매번 다시 잡는다.

    재표집으로 '문턱만' 다시 잡고 그 문턱을 원래 24,962개에 적용한다. 문턱의 표집 불확실성만
    떼어 보기 위해서다. 고정 ADMET 규칙(0.5 · -5.0)은 자료에서 유도한 값이 아니므로 흔들지 않는다.
    """
    fixed_panel = panels(pool, fixed_thresholds(), "fixed")
    rng = np.random.default_rng(SEED)
    values = {endpoint: pool[endpoint].to_numpy() for endpoint in ADMET_ENDPOINTS}
    records = []
    for _ in range(BOOTSTRAP):
        draw = rng.integers(0, len(pool), len(pool))
        cutoffs = {endpoint: float(np.median(values[endpoint][draw])) for endpoint in ADMET_ENDPOINTS}
        median_panel = panels(pool, cutoffs, "median")
        _, _, shared = intersection_report(fixed_panel, median_panel, CAP)
        records.append({
            "rank1": bool(median_panel["top3"] and median_panel["top3"][0] == PRIORITY),
            "in_median_top3": PRIORITY in median_panel["top3"],
            "in_intersection": PRIORITY in shared,
            "intersection_size": len(shared),
            "panel": median_panel["panel"],
            "admet_pass": median_panel["admet_pass"],
        })
    return pd.DataFrame(records)


# ----------------------------------------------------------------------------- 실행

def main():
    print("대조군 분자값 계산")
    controls = F.control_features()
    controls.to_csv(HERE / "control_features.csv", index=False, lineterminator="\n")

    print("통과군 24,962개 적재")
    pool = ordered_pool(F.qualified_features())
    properties = pd.read_csv(HERE / "property_gate_input.csv.gz")
    if len(properties) != 51247:
        raise ValueError("물성 관문 입력이 51,247개가 아니다. property_background.py를 먼저 실행한다.")

    print("1. 관문별 양성 대조 탈락률")
    matrix = gate_matrix(controls, pool, properties)
    matrix.to_csv(HERE / "gate_dropout_matrix.csv", index=False, lineterminator="\n")

    print("2. 유사도 하한 반사실")
    counterfactual, frozen_fixed, frozen_median = similarity_counterfactual(pool)
    counterfactual.to_csv(HERE / "similarity_counterfactual.csv", index=False, lineterminator="\n")

    print("3. 깔때기 종단 통과율")
    funnel = funnel_positive_control(controls)
    funnel.to_csv(HERE / "funnel_positive_control.csv", index=False, lineterminator="\n")

    print("4. 핵심 결론 강건성 — 문턱 섭동 · 상위 N · 부트스트랩")
    perturbation = threshold_perturbation(pool)
    perturbation.to_csv(HERE / "robustness_thresholds.csv", index=False, lineterminator="\n")
    expansion = topn_expansion(pool)
    expansion.to_csv(HERE / "robustness_topn.csv", index=False, lineterminator="\n")
    draws = bootstrap_median(pool)
    draws.to_csv(HERE / "robustness_bootstrap_draws.csv", index=False, lineterminator="\n")

    summary = {
        "question": ("동결된 선별의 관문 하나하나가 알려진 GlyT1 활성 분자를 얼마나 떨어뜨리는가, "
                     "그리고 핵심 결론(CHEMBL4575765 유일 교집합)은 문턱을 흔들어도 남는가."),
        "status": "declared_post_hoc_audit_of_a_frozen_screen_no_reranking",
        "leakage_controls": {
            "exclude_known_bypassed": ("양성 대조군은 전부 GlyT1 실측이 있는 분자다. "
                                       "기측정 제외 단계를 켜면 전원이 1단계에서 사라지므로 우회했다."),
            "nearest_train_similarity": ("학습 분할 213개에 대한 최근접 Tanimoto. "
                                         "같은 ID 또는 같은 표준화 구조는 제외한 LOO 값이다."),
            "potent121_in_train_split": int(controls.loc[controls.cohort.eq("potent121"),
                                                         "in_train_split"].sum()),
            "rf_in_sample": ("강력 억제제 121개의 RF 예측은 학습 내 예측이다. "
                             "미학습 보관 실측 183개를 모든 표에서 별도로 집계한다."),
        },
        "cohorts": {
            "potent121": {"n": 121, "definition": "개발 305개 중 pIC50 >= 7.5"},
            "heldout183": {"n": 183, "definition": "두 모델 어디에도 들어가지 않은 보관 실측"},
            "bitopertin": {"n": 1, "definition": "임상에서 GlyT1 억제가 확인된 기준 약물"},
        },
        "classification_rule": {
            "무력": f"배경 단독 탈락률 < {INERT_BACKGROUND}",
            "역행": "양성 대조 탈락률 > 배경 단독 탈락률",
            "과엄격": f"양성 대조 탈락률 >= {OVERSTRICT_POSITIVE} 이고 배경 이하",
            "작동": "그 밖",
            "자동분류": "배경이 무력이면 무력, 아니면 두 대조군 분류 중 더 심한 쪽",
        },
        "gate_dropout_matrix": matrix.to_dict("records"),
        "similarity_counterfactual": {
            "frozen_gate": RULE["min_nearest_train_similarity"],
            "counterfactual_gate": LOO_P5,
            "counterfactual_source": "학습 213개 LOO 최근접 이웃 유사도의 5백분위",
            "rows": counterfactual.to_dict("records"),
            "frozen_panels": {"fixed": frozen_fixed["panel"], "median": frozen_median["panel"],
                              "fixed_top3": frozen_fixed["top3"], "median_top3": frozen_median["top3"]},
        },
        "funnel_positive_control": funnel.to_dict("records"),
        "robustness": {
            "threshold_perturbation": perturbation.to_dict("records"),
            "topn_expansion": expansion.to_dict("records"),
            "bootstrap": {
                "draws": BOOTSTRAP, "seed": SEED,
                "design": ("통과군 24,962개를 복원추출로 재표집해 중앙값 ADMET 문턱을 다시 잡고, "
                           "그 문턱을 원래 24,962개에 적용한다. 고정 ADMET 규칙은 바뀌지 않는다."),
                "median_rank1_rate": float(draws.rank1.mean()),
                "median_top3_rate": float(draws.in_median_top3.mean()),
                "intersection_rate": float(draws.in_intersection.mean()),
                "intersection_size_counts": {str(k): int(v) for k, v in
                                             draws.intersection_size.value_counts().sort_index().items()},
                "panel_size": {"min": int(draws.panel.min()), "median": float(draws.panel.median()),
                               "max": int(draws.panel.max())},
            },
        },
        "source_sha256": {
            path: digest(EXP / path) for path in (
                "screening/protocol.json", "selection_audit/admet_gate.json",
                "full_library/selection/qualified.csv.gz", "admet_full/predictions.csv.gz",
                "synthetic_accessibility/qualified_scores.csv.gz", "data/curated.csv",
                "independent_glyt1_boundary/scored.csv", "model_results/splits.csv",
                "model_results/random_forest.joblib", "filter_ablation/order_summary.csv")
        },
        "generated_sha256": {name: digest(HERE / name) for name in (
            "controls_admet.csv", "property_gate_input.csv.gz", "control_features.csv",
            "gate_dropout_matrix.csv", "similarity_counterfactual.csv",
            "funnel_positive_control.csv", "robustness_thresholds.csv",
            "robustness_topn.csv", "robustness_bootstrap_draws.csv")},
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")
    report(matrix, counterfactual, funnel, perturbation, expansion, draws)
    print(f"\n저장: {HERE / 'summary.json'}")


def report(matrix, counterfactual, funnel, perturbation, expansion, draws):
    print("\n[1] 관문별 양성 대조 탈락률")
    header = (f"{'관문':18s} {'배경':>8s} {'121':>8s} {'183':>8s} {'비토':>4s} "
              f"{'출처등급':12s} {'분류':6s}")
    print(header)
    for row in matrix.itertuples():
        print(f"{row.관문:18s} {row.배경_단독_탈락률 * 100:7.2f}% "
              f"{getattr(row, 'potent121_탈락률') * 100:7.1f}% "
              f"{getattr(row, 'heldout183_탈락률') * 100:7.1f}% "
              f"{'탈락' if row.비토퍼틴_탈락 else '통과':>4s} "
              f"{row.기준_출처등급:12s} {row.자동분류:6s}")

    print("\n[2] 유사도 하한 0.30 대 0.631")
    for row in counterfactual.itertuples():
        print(f"  {row.유사도_하한:.3f} · {row.ADMET_규칙:18s} 통과군 {row.통과군:6,d} "
              f"→ ADMET {row.ADMET_통과:5,d} → 패널 {row.패널_골격당3:4,d} "
              f"· 기존996 잔존 {row.기존996_패널_잔존:4,d} · 동결 최종3 잔존 {row.동결_최종3_잔존}")

    print("\n[3] 양성 대조군 깔때기 종단 통과 (기측정 제외 단계 우회)")
    stages = funnel.단계.unique().tolist()
    print(f"  {'대조군':11s} {'시작':>5s} " + " ".join(f"{s.split('_', 1)[1][:9]:>9s}" for s in stages))
    for cohort, group in funnel.groupby("대조군", sort=False):
        counts = " ".join(f"{int(v):9,d}" for v in group.생존)
        print(f"  {cohort:11s} {int(group.입력.iloc[0]):5,d} {counts}")

    print("\n[4a] 고정 ADMET 문턱 섭동")
    for row in perturbation.itertuples():
        print(f"  {row.섭동:4s} {row.대상:14s} {row.문턱:.2f} · 패널 {row.고정_패널:4,d} "
              f"· 교집합 {row.교집합_크기} {row.교집합}")
    print("\n[4b] 상위 N 확장")
    for row in expansion.itertuples():
        print(f"  N={row.상위N:2d} · 교집합 {row.교집합_크기} {row.교집합}")
    print(f"\n[4c] 부트스트랩 {BOOTSTRAP}회 (중앙값 문턱 재표집)")
    print(f"  {PRIORITY} 중앙값 기준 1위 {draws.rank1.mean() * 100:.1f}% "
          f"· 중앙값 상위3 {draws.in_median_top3.mean() * 100:.1f}% "
          f"· 두 기준 교집합 {draws.in_intersection.mean() * 100:.1f}%")
    print("  교집합 크기 분포 " + " · ".join(
        f"{k}개 {v}회" for k, v in draws.intersection_size.value_counts().sort_index().items()))


if __name__ == "__main__":
    main()
