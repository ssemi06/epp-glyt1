"""Locate the original GlyT1 representatives and bitopertin in the qualified ADMET distributions."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from figures import INK, finish, style

SELECTION = EXP / "full_library" / "selection"
OVERVIEW = {
    "Solubility_AqSolDB": "Aqueous solubility  ·  log(mol/L)",
    "Caco2_Wang": "Caco-2 permeability  ·  native log scale",
    "Pgp_Broccatelli": "P-glycoprotein inhibition",
    "BBB_Martins": "Blood–brain barrier penetration",
    "CYP3A4_Veith": "CYP3A4 inhibition",
    "CYP3A4_Substrate_CarbonMangels": "CYP3A4 substrate",
    "Clearance_Microsome_AZ": "Microsomal clearance  ·  µL/min/mg",
    "hERG": "hERG channel block",
    "DILI": "Drug-induced liver injury",
}


def compare_solubility(cohort, qualified, reference, indexed, focus_ids):
    protocol = json.loads((EXP / "screening" / "protocol.json").read_text(encoding="utf-8"))
    threshold = protocol["min_esol_logS_mol_L"]
    esol = qualified.esol_logS.reindex(cohort.index)
    aqsol = cohort.Solubility_AqSolDB
    if not np.isfinite(esol).all() or (esol < threshold).any():
        raise ValueError("A qualified compound lacks an ESOL value or fails its frozen gate")
    below = int((aqsol < threshold).sum())
    all_esol = pd.concat([esol, reference.set_index("molecule_id").esol_logS])
    result = {
        "cohort": "Frozen qualified compounds; excludes the separately profiled bitopertin reference",
        "n_qualified": len(esol), "threshold_log10_mol_per_L": threshold,
        "n_esol_at_or_above_threshold": int((esol >= threshold).sum()),
        "n_aqsol_below_threshold": below, "fraction_aqsol_below_threshold": below / len(esol),
        "spearman_rho_esol_vs_aqsol": esol.corr(aqsol, method="spearman"),
        "focus": [{"molecule_id": key, "role": "bitopertin" if key == reference.molecule_id.item() else "representative",
                   "esol_logS": float(all_esol.at[key]), "Solubility_AqSolDB": float(indexed.at[key, "Solubility_AqSolDB"])}
                  for key in focus_ids],
    }
    (HERE / "profile_solubility.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def summarize():
    data = pd.read_csv(HERE / "predictions.csv.gz")
    meta = pd.read_csv(HERE / "endpoints.csv")
    endpoint_info = meta[["endpoint", "category", "task_type", "unit", "target_minimum", "target_maximum"]]
    endpoint_ids = endpoint_info.endpoint.tolist()
    if (len(set(endpoint_ids)) != len(endpoint_ids)
            or set(data.columns) != {"molecule_id", "smiles", "role", *endpoint_ids}):
        raise ValueError("Prediction endpoints and metadata differ")
    if not np.isfinite(data[endpoint_ids]).all().all():
        raise ValueError("A prediction is missing or infinite")

    indexed = data.set_index("molecule_id")
    cohort = indexed.loc[indexed.role.eq("qualified")]
    qualified = pd.read_csv(SELECTION / "qualified.csv.gz", usecols=["molecule_id", "smiles", "esol_logS", "representative",
                                                                   "qualified_rank"])
    molecules = qualified.sort_values("qualified_rank").set_index("molecule_id")
    reference = pd.read_csv(SELECTION / "reference.csv")
    reference_id, = reference.molecule_id
    if (not indexed.index.is_unique or not molecules.index.is_unique or set(cohort.index) != set(molecules.index)
            or not cohort.loc[molecules.index, "smiles"].equals(molecules.smiles)
            or set(indexed.index) != set(molecules.index) | {reference_id} or reference_id in molecules.index
            or indexed.at[reference_id, "role"] != "bitopertin" or indexed.at[reference_id, "smiles"] != reference.smiles.item()):
        raise ValueError("Qualified or bitopertin structures differ from the frozen screen")
    focus_ids = [*molecules.loc[molecules.representative].index, reference_id]
    if len(focus_ids) != 4:
        raise ValueError("Expected the original three representatives and the reference")
    compare_solubility(cohort, molecules, reference, indexed, focus_ids)

    ranges, focus = [], []
    for definition in endpoint_info.to_dict("records"):
        key = definition["endpoint"]
        values = np.sort(cohort[key].to_numpy())
        if definition["task_type"] == "classification" and (values[0] < 0 or values[-1] > 1
                or not 0 <= indexed.at[reference_id, key] <= 1):
            raise ValueError(f"Class scores outside [0,1] for {key}")
        quantiles = np.quantile(values, [.05, .25, .5, .75, .95])
        ranges.append({**definition, "n": len(values), "min": values[0],
                       **dict(zip(["p05", "p25", "median", "p75", "p95"], quantiles, strict=True)),
                       "max": values[-1], "n_below_target_minimum": int((values < definition["target_minimum"]).sum()),
                       "n_above_target_maximum": int((values > definition["target_maximum"]).sum())})
        ref = indexed.at[reference_id, key]
        for molecule_id in focus_ids:
            score = indexed.at[molecule_id, key]
            below = int(values.searchsorted(score, side="left"))
            equal = int(values.searchsorted(score, side="right")) - below
            percentile = 100 * (below + .5 * equal) / len(values)
            focus.append({"molecule_id": molecule_id, "role": "bitopertin" if molecule_id == reference_id else "representative",
                          **definition, "prediction": score, "below_count": below, "equal_count": equal,
                          "qualified_percentile": percentile, "bitopertin_prediction": ref,
                          "difference_vs_bitopertin": score - ref})
    summary, candidates = pd.DataFrame(ranges), pd.DataFrame(focus)
    summary.to_csv(HERE / "profile_summary.csv", index=False)
    candidates.to_csv(HERE / "profile_candidates.csv", index=False)
    return summary, candidates, focus_ids


def render(summary, candidates, ids):
    keys = list(OVERVIEW)
    categories = summary.set_index("endpoint").loc[keys, "category"]
    percentiles = candidates.pivot(index="endpoint", columns="molecule_id", values="qualified_percentile").loc[keys, ids]
    predictions = candidates.pivot(index="endpoint", columns="molecule_id", values="prediction").loc[keys, ids]
    n, = summary.n.unique()
    style()
    fig, ax = plt.subplots(figsize=(9.9, 6.75))
    fig.subplots_adjust(left=.435, right=.973, top=.80, bottom=.19)
    fig.suptitle("ADMET predictions for three GlyT1 candidates and bitopertin", x=.035, y=.978,
                 ha="left", fontsize=16, fontweight="bold")
    fig.text(.035, .918, f"Nine selected endpoints   ·   P indicates the percentile within {n:,} qualified compounds",
             fontsize=10, color="#445867")
    cmap = LinearSegmentedColormap.from_list("relative_score", ["#F4F6F4", "#BBD6CF", "#4F938A", "#18534E"])
    image = ax.imshow(percentiles.to_numpy(), vmin=0, vmax=100, cmap=cmap, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(ids)), [*ids[:-1], "Bitopertin"], fontsize=9)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(keys)), list(OVERVIEW.values()), fontsize=10)
    ax.tick_params(axis="both", length=0, pad=6)
    for edge in ax.spines.values():
        edge.set_visible(False)
    for index in np.arange(len(keys)-1) + .5:
        ax.axhline(index, color="white", lw=1.5)
    for index in np.arange(len(ids)-1) + .5:
        ax.axvline(index, color="white", lw=3 if index == len(ids)-1.5 else 1.5)
    for i, endpoint in enumerate(keys):
        for j, molecule_id in enumerate(ids):
            pct = percentiles.at[endpoint, molecule_id]
            value = predictions.at[endpoint, molecule_id]
            red, green, blue, _ = cmap(pct/100)
            luminance = .2126*red + .7152*green + .0722*blue
            color = "white" if luminance < .53 else INK
            fmt = ".1f" if endpoint == "Clearance_Microsome_AZ" else ".3f"
            ax.text(j, i-.125, format(value, fmt), ha="center", va="center", color=color,
                    fontsize=10, fontweight="bold")
            ax.text(j, i+.225, f"P{pct:.1f}", ha="center", va="center", color=color, fontsize=8)
    for category in categories.unique():
        rows = np.flatnonzero(categories.to_numpy() == category)
        fig.text(.036, ax.get_position().y1 - (rows.mean()+.5)*ax.get_position().height/len(keys),
                 category, color="#526775", va="center", ha="left", fontsize=8.0, fontweight="bold")
    cax = fig.add_axes([.465, .119, .475, .015])
    colorbar = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[0, 25, 50, 75, 100])
    colorbar.outline.set_visible(False)
    colorbar.ax.tick_params(labelsize=8, length=2)
    fig.text(.036, .118, "Percentile of the native prediction", fontsize=9)
    fig.text(.036, .058, "Darker cells indicate larger predicted values for that endpoint. "
             "Classification entries show positive-class model scores (0–1).", fontsize=8.7)
    finish(fig, "profile.png", HERE)


if __name__ == "__main__":
    render(*summarize())
