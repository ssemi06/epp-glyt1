"""Replay filter changes on the two frozen C-1 spike-and-background panels."""

import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
C1 = EXP / "retrospective_enrichment"
sys.path.insert(0, str(EXP))
from metrics_ranking.ranking import early_recognition
from screen import connectivity

RULES = EXP / "screening/protocol.json"
REFERENCE = EXP / "screening/reference.csv"
GATES = ("activity", "reference", "train_support", "properties")
# Scope, bitopertin identity and the original background exclusions apply in every comparison.
STAGES = {
    "frozen": (*GATES, "scaffold"),
    "no_activity": ("reference", "train_support", "properties", "scaffold"),
    "no_reference": ("activity", "train_support", "properties", "scaffold"),
    "no_train_support": ("activity", "reference", "properties", "scaffold"),
    "no_properties": ("activity", "reference", "train_support", "scaffold"),
    "no_scaffold": GATES,
    "no_similarity": ("activity", "properties", "scaffold"),
    "scaffold_first": ("scaffold", *GATES),
    "scaffold_before_properties": ("activity", "reference", "train_support", "scaffold", "properties"),
}
SOURCES = ("background", "external_patent", "scaffold_test")
FEATURES = ["chemical_scope", "mw_da", "logP", "tpsa_A2", "esol_logS"]
INPUTS = [C1 / name for name in ["replay_scores.csv.gz", "background.csv.gz", "heldout_replay.csv",
                                   "metrics_summary.csv", "metrics_operational.csv", "metrics_protocol.json"]]
INPUTS.extend([REFERENCE, RULES])


def read(path):
    exact = ("rf_pic50", "chemprop_pic50", "bitopertin_similarity", "nearest_train_similarity", *FEATURES[1:])
    return pd.read_csv(path, low_memory=False, converters={c: float for c in exact})


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load_inputs():
    replay_hash = json.loads((C1 / "metrics_protocol.json").read_text(encoding="utf-8"))["input_sha256"]
    if sha256(C1 / "replay_scores.csv.gz") != replay_hash:
        raise ValueError("The replay panel differs from the C-1 metrics input")
    scores = read(C1 / "replay_scores.csv.gz")
    background = read(C1 / "background.csv.gz").rename(columns={"background": "panel"})
    heldout = read(C1 / "heldout_replay.csv")
    positives = heldout[heldout.observed_active]
    fields = ["molecule_id", "parent_connectivity", *FEATURES]
    covariates = pd.concat([background[["panel", *fields]],
                            *(positives[fields].assign(panel=name) for name in ("random", "matched"))],
                           ignore_index=True)
    joined = scores.merge(covariates, on=["panel", "molecule_id", "parent_connectivity"], how="outer",
                          validate="one_to_one", indicator=True)
    if joined._merge.ne("both").any() or joined[FEATURES].isna().any().any():
        raise ValueError("A C-1 score row is missing its source covariates or vice versa")
    if joined.duplicated(["panel", "parent_connectivity"]).any() or joined.duplicated(["panel", "molecule_id"]).any():
        raise ValueError("Repeated parent or ID in a panel")
    numeric = [*FEATURES[1:], "rf_pic50", "nearest_train_similarity", "bitopertin_similarity"]
    if not np.isfinite(joined[numeric]).all().all() or joined.scaffold.isna().any():
        raise ValueError("Incomplete rank, filter or scaffold inputs")
    counts = joined.groupby(["panel", "source"]).size()
    if (counts.to_dict() != {("matched", "background"): 3500, ("random", "background"): 30000,
                              ("matched", "external_patent"): 46, ("random", "external_patent"): 46,
                              ("matched", "scaffold_test"): 24, ("random", "scaffold_test"): 24}
            or not joined.is_active.eq(joined.source.ne("background")).all()):
        raise ValueError("Unexpected spike or background membership")

    rules = json.loads(RULES.read_text(encoding="utf-8"))
    attach_gates(joined, rules)
    if not joined.passes_cascade.eq(joined.fixed_scope & joined[list(GATES)].all(axis=1)).all():
        raise ValueError("Four independently evaluated predicates differ from the frozen C-1 flags")
    joined["numeric_id"] = joined.molecule_id.str.removeprefix("CHEMBL").astype(int)
    return joined.sort_values(["panel", "rf_pic50", "nearest_train_similarity", "numeric_id"],
                              ascending=[True, False, False, True], kind="stable").reset_index(drop=True), rules


def attach_gates(joined, rules):
    ref = read(REFERENCE).iloc[0]
    ref_parent = connectivity(Chem.MolFromSmiles(ref.smiles))
    is_reference = joined.molecule_id.eq(ref.molecule_id) | joined.parent_connectivity.eq(ref_parent)
    if not is_reference.eq(joined.first_failure.eq("bitopertin_reference")).all():
        raise ValueError("C-1 bitopertin identity differs from ID or parent connectivity")
    joined["fixed_scope"] = joined.chemical_scope.eq("in_scope") & ~is_reference
    joined["activity"] = joined.rf_pic50.ge(rules["min_predicted_pIC50"])
    joined["reference"] = joined.bitopertin_similarity.le(rules["max_bitopertin_similarity"])
    if rules["require_distinct_bitopertin_scaffold"]:
        joined["reference"] &= joined.scaffold.ne(ref.scaffold)
    joined["train_support"] = joined.nearest_train_similarity.ge(rules["min_nearest_train_similarity"])
    joined["properties_except_esol"] = (joined.mw_da.le(rules["max_mw_da"])
                                        & joined.logP.between(rules["min_logP"], rules["max_logP"])
                                        & joined.tpsa_A2.le(rules["max_tpsa_A2"]))
    joined["properties"] = joined.properties_except_esol & joined.esol_logS.ge(rules["min_esol_logS_mol_L"])


def patterns(panel, name):
    table = panel.loc[panel.fixed_scope].groupby(["source", *GATES]).size()
    records = []
    for source in SOURCES:
        for pattern in itertools.product((0, 1), repeat=len(GATES)):
            key = (source, *map(bool, pattern))
            records.append({"panel": name, "source": source, **dict(zip(GATES, pattern, strict=True)),
                            "parents": int(table.get(key, 0))})
    if sum(r["parents"] for r in records) != int(panel.fixed_scope.sum()):
        raise ValueError("Gate-intersection partition is incomplete")
    return records


def evaluate(panel, name, variant, rules):
    stages = STAGES["frozen"] if variant == "no_esol" else STAGES[variant]
    molecular_gates = [k for k in stages if k != "scaffold"]
    # Count the parents passing all retained molecular predicates irrespective of when the scaffold is chosen.
    passed = panel[panel.fixed_scope & panel[molecular_gates].all(axis=1)]
    candidates = panel[panel.fixed_scope]
    for stage in stages:
        if stage == "scaffold":
            candidates = candidates.drop_duplicates("scaffold", keep="first")
        else:
            candidates = candidates[candidates[stage]]
    n, actives = len(panel), int(panel.is_active.sum())
    if not set(candidates.index) <= set(passed.index):
        raise ValueError("Eligible parent failed a retained molecular filter")
    accepted = panel.index.isin(candidates.index)
    if variant == "frozen" and (
            not np.array_equal(accepted, panel.is_scaffold_rep)
            or set(candidates.index[:rules["max_representatives"]]) != set(panel.index[panel.in_final_three])):
        raise ValueError("Replayed representatives differ from C-1")
    scores = panel.rf_pic50.to_numpy(copy=True)
    scores[~accepted] = np.nextafter(scores.min(), -np.inf)
    active = panel.is_active.to_numpy()
    summary = {
        "panel": name, "variant": variant, "n_total": n, "n_active": actives, "n_background": n-actives,
        "fixed_scope": int(panel.fixed_scope.sum()), "passed_parents": len(passed),
        "passed_actives": int(passed.is_active.sum()), "passed_background": int((~passed.is_active).sum()),
        "passed_scaffold_test": int(passed.source.eq("scaffold_test").sum()),
        "passed_external_patent": int(passed.source.eq("external_patent").sum()),
        "eligible_parents": len(candidates), "eligible_actives": int(candidates.is_active.sum()),
        "eligible_background": int((~candidates.is_active).sum()), "eligible_scaffolds": candidates.scaffold.nunique(),
        "eligible_scaffold_test": int(candidates.source.eq("scaffold_test").sum()),
        "eligible_external_patent": int(candidates.source.eq("external_patent").sum()),
        "AUROC": roc_auc_score(active, scores),
    }
    operations = []
    for budget, k in [("top3", rules["max_representatives"]), ("top_1pct", (n + 99)//100),
                      ("top_5pct", (5*n + 99)//100)]:
        selected = candidates.head(k)
        hits = int(selected.is_active.sum())
        expected = k*actives/n
        operations.append({
            "panel": name, "variant": variant, "budget": budget, "n_total": n,
            "n_active": actives, "n_background": n-actives, "k_requested": k, "n_selected": len(selected),
            "n_empty": k-len(selected), "active_hits": hits, "scaffold_test_hits": int(selected.source.eq("scaffold_test").sum()),
            "external_patent_hits": int(selected.source.eq("external_patent").sum()),
            "background_selected": len(selected)-hits, "recall": hits/actives,
            "expected_random_hits": expected, "EF_at_budget": hits/expected,
            "EF_at_selected": hits/(len(selected)*actives/n) if len(selected) else np.nan,
        })
        if budget != "top3":
            measures = early_recognition(scores, active, k)
            suffix = budget.removeprefix("top_")
            summary.update({f"rank_EF_{suffix}": measures["ef_at_k"],
                            f"rank_expected_hits_{suffix}": measures["top_hits"], "BEDROC20": measures["bedroc_20"]})

    trace = panel.loc[panel.is_active, ["molecule_id", "source", "document_id", *GATES, "rf_pic50",
                                        "nearest_train_similarity", "scaffold"]].copy()
    # Ranks refer to the mixed panel, after unique-scaffold selection when requested.
    ranks = pd.Series(range(1, len(candidates)+1), index=candidates.index, dtype="Int64")
    trace["passes_retained_molecular_gates"] = trace.index.isin(passed.index)
    trace["eligible_rank"] = ranks.reindex(trace.index)
    trace.insert(0, "variant", variant)
    trace.insert(0, "panel", name)
    top = candidates.head(rules["max_representatives"])[
        ["molecule_id", "source", "is_active", "scaffold", "rf_pic50", "nearest_train_similarity"]].copy()
    top.insert(0, "rank", range(1, len(top)+1))
    top.insert(0, "variant", variant)
    top.insert(0, "panel", name)
    return summary, operations, top, trace


def compare_c1(summary, operations, top):
    c1_rank = read(C1 / "metrics_summary.csv").query("cohort == 'all'").set_index(["panel", "method"])
    c1_ops = read(C1 / "metrics_operational.csv").query("cohort == 'all'").set_index(["panel", "method", "budget"])
    cols = {"n_total": "n_total", "n_active": "n_active", "eligible_parents": "n_eligible",
            "eligible_actives": "eligible_active", "AUROC": "AUROC", "BEDROC20": "BEDROC20",
            "rank_EF_1pct": "EF_1pct", "rank_EF_5pct": "EF_5pct"}
    for variant, method in [("frozen", "scaffold_rf"), ("no_scaffold", "filtered_rf")]:
        for panel in ("random", "matched"):
            new = summary.loc[(summary.variant == variant) & (summary.panel == panel)].iloc[0]
            old = c1_rank.loc[(panel, method)]
            for lhs, rhs in cols.items():
                np.testing.assert_allclose(new[lhs], old[rhs], rtol=1e-11, atol=1e-12)
            ops = operations[(operations.variant == variant) & (operations.panel == panel)]
            for op in ops.itertuples(index=False):
                old_op = c1_ops.loc[(panel, method, op.budget)]
                for lhs, rhs in [("k_requested", "requested"), ("n_selected", "selected"), ("n_empty", "unfilled_budget"),
                                 ("active_hits", "active_hits"), ("recall", "recall"), ("EF_at_budget", "EF_at_budget"),
                                 ("EF_at_selected", "EF_at_selected")]:
                    np.testing.assert_allclose(getattr(op, lhs), old_op[rhs], rtol=1e-11, atol=1e-12)
            ids = top[(top.variant == variant) & (top.panel == panel)].molecule_id.tolist()
            if ids != c1_ops.loc[(panel, method, "top3"), "top3_ids"].split("|"):
                raise ValueError("Ordered shortlist does not reproduce C-1")


def esol_sensitivity(rows, rules):
    records = []
    for name, panel in rows.groupby("panel", sort=True):
        # Exploratory response to the concentration of failures at the modelled-solubility gate.
        summary, ops, top, _ = evaluate(panel.assign(properties=panel.properties_except_esol), name, "no_esol", rules)
        for record in ops:
            records.append({**record, "analysis": "exploratory_ESOL_sensitivity",
                            **{k: summary[k] for k in ("passed_parents", "passed_actives", "passed_background",
                                                        "eligible_parents", "eligible_actives", "eligible_background",
                                                        "eligible_scaffold_test", "eligible_external_patent")},
                            "top3_ids": "|".join(top.molecule_id) if record["budget"] == "top3" else ""})
    measured = read(C1 / "heldout_replay.csv")
    attach_gates(measured, rules)
    if len(measured) != 93 or measured.parent_connectivity.duplicated().any():
        raise ValueError("Expected 93 unique measured C-1 parents including below-threshold controls")
    source_counts = []
    for group_name, group in [("all", measured), *measured.groupby("source")]:
        upstream = group[["fixed_scope", "activity", "reference", "train_support"]].all(axis=1)
        for variant, eligible in [("frozen", upstream & group.properties),
                                  ("no_esol", upstream & group.properties_except_esol), ("no_properties", upstream)]:
            active = group.observed_active
            passed_active = int((eligible & active).sum())
            passed_below = int((eligible & ~active).sum())
            source_counts.append({
                "analysis": "exploratory_ESOL_sensitivity", "stage": "molecular_gates_before_scaffold",
                "variant": variant, "source": group_name, "n_active": int(active.sum()),
                "n_below_threshold": int((~active).sum()), "passing_active": passed_active,
                "passing_below_threshold": passed_below, "active_pass_fraction": passed_active / active.sum(),
                "below_threshold_pass_fraction": passed_below / (~active).sum(),
            })
    return pd.DataFrame(records), pd.DataFrame(source_counts)


def main():
    rows, rules = load_inputs()
    summaries, operations, tops, traces, gate_patterns = [], [], [], [], []
    for name, panel in rows.groupby("panel", sort=True):
        gate_patterns.extend(patterns(panel, name))
        for variant in STAGES:
            summary, ops, top, trace = evaluate(panel, name, variant, rules)
            summaries.append(summary)
            operations.extend(ops)
            tops.append(top)
            traces.append(trace)
    tables = {"summary.csv": pd.DataFrame(summaries), "operations.csv": pd.DataFrame(operations),
              "top_three.csv": pd.concat(tops), "positive_ranks.csv": pd.concat(traces),
              "gate_patterns.csv": pd.DataFrame(gate_patterns)}
    tables["esol_sensitivity.csv"], tables["measured_gate_controls.csv"] = esol_sensitivity(rows, rules)
    compare_c1(tables["summary.csv"], tables["operations.csv"], tables["top_three.csv"])
    for name, frame in tables.items():
        frame.to_csv(HERE / name, index=False)
    manifest = {
        "upstream": "C-1 positives and sampled unmeasured backgrounds. The active source counts are counts within the same mixed 70-positive panel and its disjoint source groups; there is no resampling by source.",
        "rank": "RF predicted pIC50 descending, nearest-training similarity descending, numeric ChEMBL ID ascending. Dropping training support removes its threshold; the frozen tie breaker still applies.",
        "fixed_scope": "The background already excludes known GlyT1 parents. Permit the 70 labeled spikes; exclude exact bitopertin identity and out-of-scope chemistry in all variants.",
        "stages_after_fixed_scope": STAGES,
        "passing_counts": "passed_* counts retained molecular predicates before scaffold competition, including for the early-scaffold scenarios. eligible_* is the count after the entire ordered scenario before the final cap.",
        "enrichment": "Top 1% and 5% use the ceiling of the original mixed panel size. The operational selector stops when eligible entries run out; EF_at_budget uses k*A/N, whereas EF_at_selected uses filled slots*A/N. AUROC, BEDROC20 and rank_EF average exact score ties and place every ineligible molecule in one bottom tie, as in C-1.",
        "gate_patterns": "All 16 independent filter truth combinations within fixed_scope, including zero-count cells, broken down by source in each mixed panel.",
        "exploratory": "After observing that all 26 positive spikes rejected at the property stage violated predicted ESOL logS >= -5, retain the three other property criteria and evaluate the no_esol sensitivity. The measured-only control analysis compares active and below-threshold parents before competition for scaffold or budget slots. Neither changes the primary nine scenarios.",
        "checks": "Reproduced the archived C-1 pass and scaffold-representative flags and top-three membership for every molecule. Matched C-1 scaffold_rf and filtered_rf rank metrics, operating hit counts, EF and ordered top-three IDs in both panels.",
        "input_sha256": {p.relative_to(EXP).as_posix(): sha256(p) for p in INPUTS},
        "output_sha256": {name: sha256(HERE / name) for name in tables},
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(tables["summary.csv"][["panel", "variant", "passed_parents", "eligible_parents",
                                  "eligible_scaffold_test", "eligible_external_patent"]].to_string(index=False))


if __name__ == "__main__":
    main()
