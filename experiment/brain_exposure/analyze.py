"""같은 표적이라도 적응증이 바뀌면 바람직한 뇌 노출 방향이 뒤집히는지 확인한다.

비토퍼틴은 조현병 치료제로 개발돼 중추신경계 작용이 목적이었다. 이 과제가 겨냥한
FECH 결핍형 EPP는 골수 적혈구 전구세포가 표적이므로 뇌 노출에서 얻을 이득이 없다.
같은 GlyT1 억제라도 바람직한 분포 프로필이 반대 방향이라는 뜻이다.

ADMET-AI의 BBB_Martins는 이미 통과 모분자 24,962개와 비토퍼틴에 계산돼 있으나
선별이나 해석에 쓰인 적이 없다. 새로 추론하지 않고 저장값만 읽는다.

이 분석은 결과를 본 뒤에 정의한 사후 축이다. 동결된 선별 프로토콜의 후보 순위를
바꾸지 않는다. 기존 순위를 그대로 두고 뇌 노출을 별도 열로 붙이며, 처음부터
문턱을 걸었다면 무엇이 달라졌을지는 민감도 분석으로만 보고한다.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
GATES = ["hERG", "AMES", "DILI", "CYP3A4_Veith"]
SOLUBILITY_MIN = -5
SCAFFOLD_CAP = 3
THRESHOLDS = (0.3, 0.5, 0.7, 0.8, 0.9)
EXPECTED_PANEL = 996


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def panel(frame):
    """동결 선별과 같은 경로: RF 적격 · 고정 ADMET · 골격당 3개 · RF 내림차순."""
    kept = frame[frame.RF_eligible
                 & (frame[GATES] < .5).all(axis=1)
                 & frame.Solubility_AqSolDB.ge(SOLUBILITY_MIN)]
    ranked = kept.sort_values("RF", ascending=False, kind="stable")
    ranked = ranked.groupby("scaffold", sort=False).head(SCAFFOLD_CAP)
    return ranked.sort_values("RF", ascending=False, kind="stable").reset_index(drop=True)


def main():
    parents = pd.read_csv(EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz")
    admet = pd.read_csv(EXP / "admet_full/predictions.csv.gz",
                        usecols=["molecule_id", "role", "BBB_Martins", "Pgp_Broccatelli", "PAMPA_NCATS"])
    bitopertin = admet[admet.role.eq("bitopertin")].iloc[0]

    base = panel(parents)
    if len(base) != EXPECTED_PANEL:
        raise ValueError(f"동결 선별을 재현하지 못했다: {len(base)} != {EXPECTED_PANEL}")
    base["original_rank"] = np.arange(1, len(base) + 1)
    base = base.merge(admet[admet.role.eq("qualified")].drop(columns="role"),
                      on="molecule_id", how="left")
    if base.BBB_Martins.isna().any():
        raise ValueError("뇌 노출 예측이 없는 후보가 있다.")

    finalists = base.head(3)[["molecule_id", "original_rank", "RF",
                              "BBB_Martins", "Pgp_Broccatelli", "scaffold"]]

    rows = []
    for threshold in THRESHOLDS:
        keep = base[base.BBB_Martins < threshold]
        rows.append({
            "bbb_threshold": threshold,
            "candidates": len(keep),
            "scaffolds": int(keep.scaffold.nunique()),
            "best_RF": float(keep.RF.max()) if len(keep) else np.nan,
            "activity_given_up_pIC50": float(base.RF.max() - keep.RF.max()) if len(keep) else np.nan,
            "top1": keep.molecule_id.iloc[0] if len(keep) else "",
            "top1_original_rank": int(keep.original_rank.iloc[0]) if len(keep) else 0,
            "finalists_retained": int(keep.molecule_id.isin(finalists.molecule_id).sum()),
        })
    tradeoff = pd.DataFrame(rows)
    tradeoff.to_csv(HERE / "bbb_tradeoff.csv", index=False)
    base[["molecule_id", "original_rank", "RF", "Chemprop", "BBB_Martins", "Pgp_Broccatelli",
          "PAMPA_NCATS", "scaffold", "nearest_train_similarity"]].to_csv(
        HERE / "panel_brain_exposure.csv", index=False)

    summary = {
        "question": ("Bitopertin was developed for schizophrenia, where crossing into the brain is "
                     "the point. This project targets erythroid precursors in EPP, where brain "
                     "exposure carries risk without benefit. Does the candidate panel inherit the "
                     "CNS-oriented profile of the parent compound?"),
        "status": "declared_post_hoc_axis_no_reranking",
        "endpoint": "ADMET-AI BBB_Martins, stored prediction, higher means more brain-penetrant",
        "panel_replay": {"candidates": len(base), "expected": EXPECTED_PANEL,
                         "finalists_at_ranks": finalists.original_rank.tolist()},
        "bitopertin": {"BBB_Martins": float(bitopertin.BBB_Martins),
                       "Pgp_Broccatelli": float(bitopertin.Pgp_Broccatelli),
                       "PAMPA_NCATS": float(bitopertin.PAMPA_NCATS)},
        "finalists": finalists.to_dict(orient="records"),
        "finalists_above_bitopertin": int((finalists.BBB_Martins > bitopertin.BBB_Martins).sum()),
        "panel_distribution": {
            "median_BBB": float(base.BBB_Martins.median()),
            "fraction_above_bitopertin": float((base.BBB_Martins > bitopertin.BBB_Martins).mean()),
            **{f"count_below_{t}": int((base.BBB_Martins < t).sum()) for t in THRESHOLDS},
        },
        "tradeoff": tradeoff.to_dict(orient="records"),
        "limits": ("BBB_Martins is a classifier trained largely on CNS versus non-CNS drugs; its "
                   "absolute scale is not a measured brain-to-plasma ratio. Read it only as a "
                   "relative comparison against bitopertin, which is measured to be CNS-active. "
                   "A lower score is a design preference for this indication, not evidence of "
                   "safety, and no candidate here has a measured distribution profile."),
        "source_sha256": {
            "admet_full/predictions.csv.gz": digest(EXP / "admet_full/predictions.csv.gz"),
            "whole_library_model_comparison/parents.csv.gz": digest(
                EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz"),
            "screening/protocol.json": digest(EXP / "screening/protocol.json"),
        },
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print(f"동결 선별 재현 {len(base)}개 · 최종 후보가 {finalists.original_rank.tolist()}위\n")
    print(f"비토퍼틴  BBB {bitopertin.BBB_Martins:.3f} · Pgp {bitopertin.Pgp_Broccatelli:.3f}")
    print(f"{'후보':16s} {'순위':>4s} {'RF':>7s} {'BBB':>7s} {'Pgp':>7s}  비토퍼틴 대비")
    for r in finalists.itertuples(index=False):
        mark = "더 높음" if r.BBB_Martins > bitopertin.BBB_Martins else "더 낮음"
        print(f"{r.molecule_id:16s} {r.original_rank:4d} {r.RF:7.3f} "
              f"{r.BBB_Martins:7.3f} {r.Pgp_Broccatelli:7.3f}  {mark}")
    share = summary["panel_distribution"]["fraction_above_bitopertin"] * 100
    print(f"\n후보 {len(base)}개 중 비토퍼틴보다 뇌 노출이 높은 비율 {share:.1f}%")
    print(f"\n{'문턱':>6s} {'후보':>6s} {'골격':>6s} {'최고 RF':>8s} {'활성 양보':>9s}  1위")
    for r in tradeoff.itertuples(index=False):
        print(f"{r.bbb_threshold:6.1f} {r.candidates:6,d} {r.scaffolds:6,d} "
              f"{r.best_RF:8.3f} {r.activity_given_up_pIC50:9.3f}  {r.top1} (원래 {r.top1_original_rank}위)")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
