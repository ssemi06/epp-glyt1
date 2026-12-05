"""Compare the fixed B-5 scores and replay the original scaffold nomination under each gate."""
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from screen import HERE, META, SCORES, TABLE, digest

SCENARIOS = ("baseline", "ra_050", "ra_090", "ra_050_sc_q75")
COHORTS = ("chembl", "reinvent", "drugbank", "coconut", "enamine", "zinc")


def masks(frame, limit):
    ra = frame.rascore
    return {"baseline": pd.Series(True, index=frame.index), "ra_050": ra.ge(.50),
            "ra_090": ra.ge(.90), "ra_050_sc_q75": ra.ge(.50) & frame.scscore.le(limit)}


def easier_percentiles(values, reference, lower_is_easier):
    ordered = np.sort(reference)
    left = np.searchsorted(ordered, values, side="left")
    right = np.searchsorted(ordered, values, side="right")
    pct = 100 * (left + right) / (2 * len(ordered))
    return 100 - pct if lower_is_easier else pct


def summarize(frame, label, gate):
    row = dict(cohort=label, parents=len(frame), scaffolds=frame.scaffold.nunique())
    for col in SCORES:
        for q in (.05, .25, .50, .75, .95):
            row[f"{col}_p{int(100*q):02d}"] = frame[col].quantile(q)
    row["ra_at_least_050"] = int(frame.rascore.ge(.50).sum())
    row["ra_at_least_090"] = int(frame.rascore.ge(.90).sum())
    row["ra_equals_one"] = int(frame.rascore.eq(1.).sum())
    row["joint_pass"] = int((frame.rascore.ge(.50) & frame.scscore.le(gate)).sum())
    ease = frame[SCORES].copy()
    ease[["scscore", "sa_score"]] *= -1
    for a, b in (("scscore", "rascore"), ("sa_score", "rascore"), ("scscore", "sa_score")):
        row[f"spearman_{a}_{b}_easier"] = ease[a].rank().corr(ease[b].rank())
    return row


def main():
    meta = json.loads((HERE / META).read_bytes())
    if digest(HERE / TABLE) != meta["output_sha256"]:
        raise ValueError("Scores differ from the verified source archive")
    data = pd.read_csv(HERE / TABLE)
    chembl = data.loc[data.cohort.eq("chembl")]
    sc_q75 = float(chembl.scscore.quantile(.75))
    summary, decision, picks = [], [], []
    for cohort in COHORTS:
        frame = data[data.cohort.eq(cohort)].sort_values("qualified_rank")
        summary.append(summarize(frame, cohort, sc_q75))
        prior = set(frame.loc[frame.representative, "molecule_id"])
        for scenario, keep in masks(frame, sc_q75).items():
            kept = frame[keep]
            top = kept.drop_duplicates("scaffold").head(3).copy()
            if scenario == "baseline" and set(top.molecule_id) != prior:
                raise ValueError(f"Cannot reproduce the original top three for {cohort}")
            top["scenario"] = scenario
            top["scenario_rank"] = np.arange(1, len(top)+1)
            picks.append(top)
            decision.append(dict(cohort=cohort, scenario=scenario, original_count=len(frame), retained=len(kept),
                                 retained_fraction=len(kept)/len(frame), original_scaffolds=frame.scaffold.nunique(),
                                 retained_scaffolds=kept.scaffold.nunique(), original_top3_retained=len(set(top.molecule_id) & prior)))
    novel = data[data.new_scaffold_leader]
    if len(novel) != 102 or novel.scaffold.nunique() != 102:
        raise ValueError("External new-scaffold leader membership changed")
    summary.append(summarize(novel, "external_new_leaders", sc_q75))
    external = data[data.cohort.isin(COHORTS[2:])]
    coverage = []
    for scenario, keep in masks(external, sc_q75).items():
        subset = external[keep]
        coverage.append(dict(scenario=scenario, source_memberships=len(subset),
                             external_distinct_connectivities=subset.external_connectivity.nunique(),
                             external_distinct_scaffolds=subset.scaffold.nunique(),
                             original_new_leaders_retained=int(subset.new_scaffold_leader.sum()),
                             new_scaffolds_still_represented=subset.loc[subset.external_new_scaffold, "scaffold"].nunique()))
    if (coverage[0]["external_distinct_connectivities"], coverage[0]["external_distinct_scaffolds"],
        coverage[0]["new_scaffolds_still_represented"]) != (238, 202, 102):
        raise ValueError("External union differs from E-2/E-3")
    reps = data.loc[data.representative | data.b6_top3 | data.cohort.eq("reference")].copy()
    for col in SCORES:
        reps[f"{col}_easier_percentile_vs_chembl"] = easier_percentiles(reps[col], chembl[col], col != "rascore")
    for scenario, mask in masks(reps, sc_q75).items():
        if scenario != "baseline":
            reps[f"passes_{scenario}"] = mask
    reps["role"] = np.select([reps.b6_top3, reps.cohort.eq("reference")],
                             ["b6_alternative", "reference"], default="original_representative")
    summary = pd.DataFrame(summary)
    gates = pd.DataFrame(decision)
    picks = pd.concat(picks, ignore_index=True)
    fields = ["cohort", "scenario", "scenario_rank", "molecule_id", "name", "smiles", "scaffold",
              "qualified_rank", "representative", "rf_pic50", *SCORES]
    output = {"summary.csv": summary, "gate_summary.csv": gates, "gate_picks.csv": picks[fields],
              "representatives.csv": reps.sort_values(["cohort", "qualified_rank"]),
              "external_coverage.csv": pd.DataFrame(coverage),
              "external_new_leaders.csv": novel.sort_values(["cohort", "qualified_rank"])}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp)
        for name, frame in output.items():
            frame.to_csv(stage / name, index=False, lineterminator="\n")
        audit = dict(qualified_chembl_scscore_q75=sc_q75, input_sha256=meta["output_sha256"],
                     protocol_sha256=digest(HERE / "protocol.json"), code_sha256=digest(Path(__file__)),
                     output_sha256={name: digest(stage / name) for name in output},
                     percentile_direction="Higher percentile = easier according to this score relative to the original 24,962 qualified ChEMBL parents. Ties count half.",
                     scenarios=list(SCENARIOS))
        (stage / "analysis_manifest.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        for name in [*output, "analysis_manifest.json"]:
            (stage / name).replace(HERE / name)


if __name__ == "__main__":
    main()
