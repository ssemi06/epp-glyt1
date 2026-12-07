"""Compare observed and predicted 10 µM decisions on identical external structures."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
THRESHOLD = json.loads((HERE / "comparison_protocol.json").read_text(encoding="utf-8"))["threshold_log10_mol_L"]
NAMES = ["전부 통과", "ESOL", "ADMET-AI", "두 모델 모두 통과"]


def match_screened(joined):
    """Find external measurements for actual screened parents from either first-stage model."""
    exp = HERE.parents[1]
    columns = ["molecule_id", "smiles", "RF_eligible", "Chemprop_eligible", "Solubility_AqSolDB"]
    pool = pd.read_csv(exp / "selection_audit/whole_library_model_comparison/parents.csv.gz", usecols=columns)
    pool["parent_connectivity"] = [Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in pool.smiles]
    hits = pool.merge(joined, on="parent_connectivity", validate="one_to_one").copy()
    hits["same_isomeric_smiles"] = [
        Chem.MolToSmiles(Chem.MolFromSmiles(a)) == Chem.MolToSmiles(Chem.MolFromSmiles(b))
        for a, b in zip(hits.smiles, hits.model_smiles)]
    hits["reported_uM"] = 10 ** (hits.measured_logS_mol_L + 6)
    hits[["molecule_id", "source_ids", "RF_eligible", "Chemprop_eligible", "smiles", "model_smiles",
          "parent_connectivity", "same_isomeric_smiles", "reported_uM", "measured_logS_mol_L",
          "esol_logS", "admet_logS", "Solubility_AqSolDB"]].to_csv(HERE / "screened_matches.csv", index=False)


def compare():
    obs = pd.read_csv(HERE / "parents.csv")
    pred = pd.read_csv(HERE / "admet_predictions.csv")
    joined = obs.merge(pred, on=["parent_connectivity", "model_smiles"], validate="one_to_one")
    if len(joined) != len(obs) or len(joined) != len(pred) or len(joined) == 0:
        raise ValueError("Unmatched external structures")
    match_screened(joined)
    labels = joined.measured_pass_10uM.astype("string").str.lower()
    bool_label = {"true": True, "false": False, "1": True, "0": False, "1.0": True, "0.0": False}
    if not labels.dropna().isin(bool_label).all():
        raise ValueError(f"Unexpected observed decision: {labels.unique()}")
    eligible = joined.loc[labels.notna()]
    observed = labels.dropna().map(bool_label)
    if not np.isfinite(eligible[["esol_logS", "admet_logS"]].to_numpy()).all():
        raise ValueError("Missing predictions in the common cohort")
    esol = eligible.esol_logS.ge(THRESHOLD)
    admet = eligible.admet_logS.ge(THRESHOLD)
    rows = []
    for label, decision in zip(NAMES, [pd.Series(True, index=eligible.index), esol, admet, esol & admet], strict=True):
        tp = int((observed & decision).sum())
        fn = int((observed & ~decision).sum())
        fp = int((~observed & decision).sum())
        tn = int((~observed & ~decision).sum())
        rows.append(dict(rule=label, n=tp+fp+fn+tn, true_pass=tp, false_pass=fp,
                         false_reject=fn, true_reject=tn, observed_pass_retained=tp/(tp+fn),
                         observed_below_rejected=tn/(tn+fp), passed_above_threshold=tp/(tp+fp) if tp+fp else None))
    metrics = pd.DataFrame(rows)
    metrics.to_csv(HERE / "gate_comparison.csv", index=False)
    return metrics


def figure(metrics):
    panel = pd.read_csv(HERE / "project_model_comparison.csv")
    with plt.rc_context({"font.family": ["Malgun Gothic", "DejaVu Sans"], "axes.unicode_minus": False,
                         "font.size": 10.5, "axes.spines.right": False, "axes.spines.top": False}):
        fig, (left, right) = plt.subplots(1, 2, figsize=(12.6, 5.3), gridspec_kw={"width_ratios": [1.1, 1]})
        fig.subplots_adjust(left=.12, right=.975, top=.73, bottom=.17, wspace=.48)
        first = metrics.iloc[0]
        fig.suptitle("10 µM 용해도 기준은 어떤 분자를 남겼나?", fontsize=19.5,
                     fontweight="bold", x=.03, y=.985, ha="left")
        fig.text(.03, .886, f"Biogen pH 6.8 공개값으로 평가한 {int(first.n):,}개 모분자"
                 "    |    후보와 특허 활성체의 용해도는 두 모델로 예측", fontsize=11, color="#40556a")
        left.set_title("외부 자료에서 맞게 판정한 비율", loc="left", fontsize=13, pad=15)
        x = np.arange(len(metrics))
        for offset, name, col, color in [
                (-.17, f"실제 10 µM 이상 보존 (n={first.true_pass:,})", "observed_pass_retained", "#176c88"),
                (.17, f"실제 10 µM 미만 제외 (n={first.false_pass:,})", "observed_below_rejected", "#ca6636")]:
            pct = metrics[col].to_numpy() * 100
            left.barh(x+offset, pct, height=.28, color=color, label=name)
            for y, value in zip(x+offset, pct):
                left.text(value + 1.4, y, f"{value:.0f}%", va="center", fontsize=9)
        left.set(yticks=x, yticklabels=["전부 통과", "ESOL", "ADMET-AI", "두 모델 모두"], xlim=(0,115))
        left.invert_yaxis()
        left.set_xticks([0,25,50,75,100], labels=["0","25","50","75","100%"])
        left.legend(frameon=False, loc="upper left", bbox_to_anchor=(-.04,-.1), fontsize=8.8)
        right.set_title("프로젝트 분자의 두 모델 예측값", loc="left", fontsize=13, pad=15)
        y = np.arange(len(panel), dtype=float)
        y[3:] += .48
        right.axvline(THRESHOLD, color="#344659", ls="--", lw=1.35)
        for yi, es, ad in zip(y, panel.predicted_ESOL_logS, panel.admet_logS):
            right.plot([es,ad],[yi,yi], color="#a4afb8", lw=1, zorder=1)
        right.scatter(panel.predicted_ESOL_logS, y, color="#176c88", s=34, marker="o", label="ESOL", zorder=2)
        right.scatter(panel.admet_logS, y, color="#ad4f29", s=38, marker="D", label="ADMET-AI", zorder=2)
        right.axhline(2.75,color="#cfdae0",lw=1)
        right.set_yticks(y, labels=panel.molecule_id)
        right.invert_yaxis()
        right.set_xlabel("예측 log₁₀(mol/L)   ·   점선 = 10 µM")
        right.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5,-.15), ncol=2, fontsize=9)
        fig.text(.03,.012,"오른쪽 위 3개는 최종 후보, 아래 5개는 ESOL 조건에서 제외된 GlyT1 활성체다. 각 점은 용해도 예측값이다.",
                 fontsize=9, color="#485864")
        fig.savefig(HERE / "gate_comparison.png", dpi=175, bbox_inches="tight", facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    table = compare()
    figure(table)
    print(table.to_string(index=False))
