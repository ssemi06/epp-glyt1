"""Attribute gate failures across all 24 orders and inspect the four property criteria."""

import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
SEL = EXP / "full_library/selection"
C1 = EXP / "retrospective_enrichment"
GATES = ["activity", "reference", "train_support", "properties"]
PROPERTIES = ["mw_da", "logP", "tpsa_A2", "esol_logS"]


def all_orders():
    lib = pd.read_csv(OUT / "library/gate_patterns.csv").assign(cohort="library", source="all")
    panels = pd.read_csv(OUT / "recovery/gate_patterns.csv").rename(columns={"panel": "cohort"})
    patterns = pd.concat([lib, panels], ignore_index=True)
    if not patterns[GATES].isin([0, 1]).all().all() or not patterns.parents.ge(0).all():
        raise ValueError("Invalid gate-pattern counts")
    totals = panels.groupby(["cohort", *GATES], as_index=False).parents.sum().assign(source="all")
    patterns = pd.concat([patterns, totals], ignore_index=True)
    if patterns.duplicated(["cohort", "source", *GATES]).any():
        raise ValueError("Repeated gate patterns")
    sequences, stats = [], []
    flow = pd.read_csv(SEL / "flow.csv").set_index("stage")["count"]
    panel_flow = pd.read_csv(C1 / "replay_flow.csv")
    for (cohort, source), frame in patterns.groupby(["cohort", "source"]):
        bits = frame[GATES].to_numpy(dtype=bool)
        counts = frame.parents.to_numpy(dtype=int)
        start, final = counts.sum(), counts[bits.all(axis=1)].sum()
        if cohort == "library":
            expected = flow[["unique_external_parents", "predicted_activity", "bitopertin_dissimilarity",
                             "nearest_train_support", "physicochemical"]].tolist()
        else:
            subset = panel_flow.loc[panel_flow.panel.eq(cohort)]
            if source != "all":
                subset = subset.loc[subset.source.eq(source)]
            expected = subset[["chemical_scope", "activity", "bitopertin_dissimilarity", "training_support",
                               "physicochemical"]].sum().tolist()
        credits = {g: [] for g in GATES}
        for perm in permutations(range(4)):
            retained = np.ones(len(frame), dtype=bool)
            n = start
            path = [n]
            for step, col in enumerate(perm, 1):
                g = GATES[col]
                rejected = counts[retained & ~bits[:, col]].sum()
                retained &= bits[:, col]
                n -= rejected
                credits[g].append(rejected)
                path.append(n)
                sequences.append({"cohort": cohort, "source": source, "order": "|".join(GATES[i] for i in perm),
                                  "step": step, "gate": g, "input": path[-2], "first_fail": rejected,
                                  "survivors": n})
            if n != final or (perm == (0, 1, 2, 3) and path != expected):
                raise ValueError(f"Failed original-flow or order-invariance check for {cohort}/{source}")
        fails = (~bits).sum(axis=1)
        for i, g in enumerate(GATES):
            mask = ~bits[:, i]
            only = counts[mask & (fails == 1)].sum()
            avg = np.sum(counts[mask] / fails[mask])
            if min(credits[g]) != only or not np.isclose(np.mean(credits[g]), avg):
                raise ValueError("Order-averaged attribution and overlap accounting disagree")
            stats.append({"cohort": cohort, "source": source, "gate": g, "input_parents": start,
                          "final_parents": final, "original_first_fail": credits[g][0],
                          "first_fail_min": only, "first_fail_max": max(credits[g]),
                          "mean_first_fail": avg, "sole_failure": only})
    pd.DataFrame(sequences).to_csv(OUT / "filter_orders.csv", index=False)
    pd.DataFrame(stats).to_csv(OUT / "order_summary.csv", index=False)


def property_summary():
    rule = json.loads((EXP / "screening/protocol.json").read_text())
    outcomes = {"failed_physicochemical", "lower_ranked_same_scaffold", "below_representative_cap", "selected"}
    patterns = Counter()
    for chunk in pd.read_csv(SEL / "id_decisions.csv.gz", usecols=["decision", "failed_property_rules"],
                             keep_default_na=False, chunksize=200000):
        keep = chunk.loc[chunk.decision.isin(outcomes)]
        if not keep.decision.eq("failed_physicochemical").eq(keep.failed_property_rules.ne("")).all():
            raise ValueError("Missing archived property failure reason")
        patterns.update(keep.failed_property_rules.value_counts().to_dict())
    groups = {("library", "all"): patterns}
    held = pd.read_csv(C1 / "heldout_replay.csv", usecols=["molecule_id", *PROPERTIES])
    bg = pd.read_csv(C1 / "background.csv.gz", usecols=["molecule_id", "background", *PROPERTIES])
    replay = pd.read_csv(C1 / "replay_scores.csv.gz", usecols=["molecule_id", "panel", "source", "first_failure"])
    for panel, pool in replay.groupby("panel"):
        eligible = pool[pool.first_failure.isin(["passed", "failed_physicochemical"])]
        values = pd.concat([held, bg.loc[bg.background.eq(panel), held.columns]], ignore_index=True)
        samples = eligible.merge(values, on="molecule_id", validate="one_to_one")
        if len(samples) != len(eligible) or samples[PROPERTIES].isna().any().any():
            raise ValueError("Missing panel property measurements")
        failures = np.column_stack([
            samples.mw_da.gt(rule["max_mw_da"]), ~samples.logP.between(rule["min_logP"], rule["max_logP"]),
            samples.tpsa_A2.gt(rule["max_tpsa_A2"]), samples.esol_logS.lt(rule["min_esol_logS_mol_L"])])
        if not np.array_equal(failures.any(axis=1), samples.first_failure.eq("failed_physicochemical")):
            raise ValueError("Property gates differ from C-1 results")
        labels = ["|".join(name for name, failed in zip(PROPERTIES, row) if failed) for row in failures]
        samples = samples.assign(property_failures=labels)
        groups[panel, "all"] = Counter(labels)
        groups[panel, "known_actives"] = Counter(samples.loc[samples.source.ne("background"), "property_failures"])
        for source, rows in samples.groupby("source"):
            groups[panel, source] = Counter(rows.property_failures)
    report = []
    for (cohort, source), freq in groups.items():
        unknown = {key for key in freq if key and not set(key.split("|")) <= set(PROPERTIES)}
        if unknown:
            raise ValueError(f"Unexpected archived descriptor status: {unknown}")
        for prop in PROPERTIES:
            report.append({"cohort": cohort, "source": source, "property": prop,
                           "entering_property_gate": sum(freq.values()), "pass_all_properties": freq.get("", 0),
                           "fail_property": sum(n for key, n in freq.items() if prop in key.split("|")),
                           "fail_this_property_only": freq.get(prop, 0)})
    pd.DataFrame(report).to_csv(OUT / "properties_by_source.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--properties-only", action="store_true")
    args = parser.parse_args()
    property_summary()
    if not args.properties_only:
        all_orders()
