"""Compare the two documented ADMET rules before the W13 three-parent scaffold cap."""

import argparse
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
CAP = 3


def priority_sensitivity(data, decisions, priority):
    scores = pd.read_csv(EXPERIMENT / "glyt2_selectivity/selectivity_scores.csv.gz",
                         usecols=["molecule_id", "glyt1_chemprop_pIC50"]).set_index("molecule_id")
    if not scores.index.is_unique or not scores.index.sort_values().equals(data.index.sort_values()):
        raise ValueError("Chemprop predictions must cover exactly the same qualified parents")
    ranked = data.join(scores, validate="one_to_one")
    if not np.isfinite(ranked.glyt1_chemprop_pIC50).all():
        raise ValueError("Missing or non-finite GlyT1 Chemprop score")
    rows = []
    for rule in ("fixed", "median"):
        passed = decisions[rule + "_failed_endpoints"].eq("") & ranked.ro5_status.eq("pass")
        for minimum in (0.30, 0.32, 0.35):
            eligible = ranked.loc[passed & ranked.nearest_train_similarity.ge(minimum)]
            for model in ("RF", "Chemprop"):
                ordered = eligible if model == "RF" else eligible.sort_values(
                    ["glyt1_chemprop_pIC50", "qualified_rank"], ascending=[False, True])
                retained = ordered.groupby("scaffold", sort=False).head(CAP)
                place = retained.index.get_loc(priority) + 1 if priority in retained.index else None
                if ranked.at[priority, "nearest_train_similarity"] < minimum:
                    status = "below_similarity_minimum"
                elif priority not in eligible.index:
                    status = "failed_gate"
                else:
                    status = "retained" if place is not None else "excluded_by_scaffold_cap"
                rows.append({"admet_rule": rule, "min_nearest_train_similarity": minimum,
                             "ranking_model": model, "eligible_parents": len(eligible),
                             "retained_parents": len(retained), "priority_id": priority,
                             "priority_similarity": ranked.at[priority, "nearest_train_similarity"],
                             "priority_status": status, "priority_rank": place,
                             "top1": retained.index[0], "top2": retained.index[1], "top3": retained.index[2]})
    results = pd.DataFrame(rows)
    results["priority_rank"] = results.priority_rank.astype("Int64")
    return results


def build(gate=None):
    if gate is None:
        gate = json.loads((HERE / "admet_gate.json").read_text(encoding="utf-8"))
    conditions = gate["thresholds"]
    endpoints = [c["endpoint"] for c in conditions]
    parsers = dict.fromkeys(["predicted_pIC50", "nearest_train_similarity", *endpoints], float)
    pool = pd.read_csv(EXPERIMENT / "full_library/selection/qualified.csv.gz", converters=parsers)
    pred = pd.read_csv(EXPERIMENT / "admet_full/predictions.csv.gz", converters=parsers)
    pred = pred.loc[pred.role.eq("qualified"), ["molecule_id", "smiles", *endpoints]]
    ro5 = pd.read_csv(EXPERIMENT / "scaffold_quota/parent_decisions.csv.gz",
                      usecols=["molecule_id", "ro5_status", "primary_cap3_status"])
    data = pool.merge(pred, on=["molecule_id", "smiles"], validate="one_to_one").merge(
        ro5, on="molecule_id", validate="one_to_one")
    if (len(data) != len(pool) or len(data) != len(pred) or len(data) != len(ro5)
            or len(data) != gate["input_parents"] or not data.molecule_id.is_unique
            or not np.isfinite(data[endpoints]).all().all()):
        raise ValueError("ADMET or primary selection coverage differs from the qualified population")
    data["numeric_id"] = data.molecule_id.str.removeprefix("CHEMBL").astype(int)
    data = data.sort_values(["predicted_pIC50", "nearest_train_similarity", "numeric_id"],
                            ascending=[False, False, True]).set_index("molecule_id")
    np.testing.assert_array_equal(data.qualified_rank, np.arange(1, len(data) + 1))
    decisions = data[["qualified_rank", "ro5_status", "primary_cap3_status", *endpoints]].copy()
    counts, panels = [], []
    for name, spec in [("fixed", gate), ("median", gate["relative_gate"])]:
        cutoffs = {c["endpoint"]: c["value"] for c in conditions} if name == "fixed" else data[endpoints].median()
        if name == "median":
            np.testing.assert_allclose([spec["thresholds"][k] for k in endpoints], cutoffs,
                                       rtol=0, atol=0.00000051)
        fails = pd.DataFrame(index=data.index)
        for c in conditions:
            k = c["endpoint"]
            if c["operator"] == "lt":
                fails[k] = data[k].ge(cutoffs[k])
            elif c["operator"] == "ge":
                fails[k] = data[k].lt(cutoffs[k])
            else:
                raise ValueError(f"Unexpected ADMET operator for {k}")
        passed = ~fails.any(axis=1)
        if int(passed.sum()) != spec["passed_all"] or fails.sum().to_dict() != spec["per_endpoint_excluded"]:
            raise ValueError(f"{name} ADMET results disagree with the threshold audit")
        primary = data.primary_cap3_status.eq("selected")
        if passed.loc[primary].to_dict() != spec["leads_pass"]:
            raise ValueError(f"{name} original candidate flags differ from the threshold audit")
        eligible = data.loc[passed & data.ro5_status.eq("pass")]
        rank = eligible.groupby("scaffold", sort=False).cumcount() + 1
        kept = eligible.loc[rank.le(CAP)]
        panel = kept.head(3).copy()
        counts.append({"scenario": name, "qualified_parents": len(data), "admet_pass": int(passed.sum()),
                       "admet_and_ro5_pass": len(eligible), "after_scaffold_cap": len(kept),
                       "scaffolds_retained": kept.scaffold.nunique(), "final_candidates": len(panel),
                       "original_finalists_passing_admet": int(passed[primary].sum())})
        panel.insert(0, "scenario", name)
        panel.insert(1, "panel_rank", range(1, len(panel) + 1))
        panels.append(panel[["scenario", "panel_rank", "qualified_rank", "smiles", "scaffold",
                             "predicted_pIC50", "nearest_train_similarity", *endpoints]].reset_index())
        reasons = pd.Series("", index=data.index)
        for k in endpoints:
            reasons.loc[fails[k]] += k + "|"
        decisions[name + "_failed_endpoints"] = reasons.str.rstrip("|")
        decisions[name + "_scaffold_rank"] = rank.reindex(data.index).astype("Int64")
        status = pd.Series("excluded_admet", index=data.index)
        status.loc[passed & ~data.ro5_status.eq("pass")] = "excluded_ro5"
        status.loc[eligible.index] = "excluded_scaffold_cap"
        status.loc[kept.index] = "retained_below_final_three"
        status.loc[panel.index] = "selected"
        decisions[name + "_decision"] = status
    priority, = set(panels[0].molecule_id) & set(panels[1].molecule_id)
    return {"admet_scenario_counts.csv": pd.DataFrame(counts),
            "admet_scenario_candidates.csv": pd.concat(panels),
            "admet_scenario_decisions.csv.gz": decisions.reset_index(),
            "priority_sensitivity.csv": priority_sensitivity(data, decisions, priority)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="Compare recomputed results to the saved files")
    args = cli.parse_args()
    with TemporaryDirectory(dir=HERE) as stage:
        tables = build()
        for name, frame in tables.items():
            path = Path(stage) / name
            zipped = name.endswith(".gz")
            frame.to_csv(path, index=False, lineterminator="\n",
                         compression={"method": "gzip", "mtime": 0} if zipped else None)
            if args.check:
                source = HERE / name
                if zipped:
                    with gzip.open(path, "rb") as output, gzip.open(source, "rb") as saved:
                        same = output.read() == saved.read()
                else:
                    same = path.read_bytes() == source.read_bytes()
                if not same:
                    raise ValueError(f"Recomputed data differ from {name}")
        if not args.check:
            for name in tables:
                (Path(stage) / name).replace(HERE / name)
        print(tables["admet_scenario_counts.csv"].to_string(index=False))


if __name__ == "__main__":
    main()
