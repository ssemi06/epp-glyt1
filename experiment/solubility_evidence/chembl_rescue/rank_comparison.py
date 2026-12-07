"""Replay the fixed RF selection and count the effect of replacing its ESOL prescreen."""
import argparse
import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
AUDIT = EXP / "selection_audit"
sys.path.insert(0, str(AUDIT))
from rank_admet import CAP

GATE = json.loads((AUDIT / "admet_gate.json").read_text(encoding="utf-8"))
LIMITS = {entry["endpoint"]: entry["value"] for entry in GATE["thresholds"]}
SOL = "Solubility_AqSolDB"
RISKS = [name for name in LIMITS if name != SOL]
FEATURES = ["smiles", "scaffold", "predicted_pIC50", "nearest_train_similarity", "esol_logS"]
QUALIFIED = EXP / "full_library/selection/qualified.csv.gz"
ORIGINAL_PRED = EXP / "admet_full/predictions.csv.gz"
ARCHIVED_DECISIONS = AUDIT / "admet_scenario_decisions.csv.gz"
ARCHIVED_RANKS = AUDIT / "whole_library_model_comparison/parents.csv.gz"
PANEL = AUDIT / "finalist_decisions.csv"
ID = "molecule_id"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, columns):
    frame = pd.read_csv(path, usecols=[ID, *columns], keep_default_na=False,
                        float_precision="round_trip").set_index(ID)
    if not frame.index.is_unique or not frame.index.str.fullmatch(r"CHEMBL[0-9]+").all():
        raise ValueError(f"Missing, repeated or invalid molecule ID in {path}")
    return frame


def score_panel(features, prediction):
    pred = prediction.reindex(features.index)
    if len(features) != len(prediction) or not features.smiles.equals(pred.smiles):
        raise ValueError("ADMET predictions and input structures must match one to one")
    return features.join(pred[list(LIMITS)], validate="one_to_one")


def evaluate(frame):
    if (frame.empty or not frame.index.is_unique or frame.scaffold.eq("").any()
            or not frame.smiles.is_unique or not np.isfinite(frame[["predicted_pIC50", "nearest_train_similarity",
                                                                    "esol_logS", *LIMITS]]).all().all()):
        raise ValueError("Invalid or overlapping prediction inputs")
    if set(RISKS) != {"hERG", "AMES", "DILI", "CYP3A4_Veith"} or any(
            spec["operator"] != ("ge" if spec["endpoint"] == SOL else "lt") for spec in GATE["thresholds"]):
        raise ValueError("Unexpected archived endpoint operators")
    if ((frame[RISKS] < 0) | (frame[RISKS] > 1)).any().any():
        raise ValueError("Risk predictions must be in [0,1]")
    ranked = frame.assign(numeric_id=frame.index.str.removeprefix("CHEMBL").astype(int)).sort_values(
        ["predicted_pIC50", "nearest_train_similarity", "numeric_id"], ascending=[False, False, True]
    ).drop(columns="numeric_id")
    fails = ranked[RISKS].ge(pd.Series({k: LIMITS[k] for k in RISKS}), axis="columns")
    ranked["passes_four_risks"] = ~fails.any(axis=1)
    ranked["passes_admet_solubility"] = ranked[SOL].ge(LIMITS[SOL])
    fails[SOL] = ~ranked.passes_admet_solubility
    ranked["passes_five"] = ~fails.any(axis=1)
    rank_reason = pd.Series("", index=ranked.index)
    for name in LIMITS:
        rank_reason.loc[fails[name]] += name + "|"
    ranked["failed_endpoints"] = rank_reason.str.rstrip("|")
    passed = ranked.loc[ranked.passes_five]
    within = passed.groupby("scaffold", sort=False).cumcount() + 1
    kept = passed.loc[within.le(CAP)]
    ranked["eligible_rank"] = pd.Series(range(1, len(passed) + 1), index=passed.index).reindex(ranked.index).astype("Int64")
    ranked["scaffold_rank"] = within.reindex(ranked.index).astype("Int64")
    ranked["rank"] = pd.Series(range(1, len(kept) + 1), index=kept.index).reindex(ranked.index).astype("Int64")
    ranked["status"] = "excluded_admet"
    ranked.loc[passed.index, "status"] = "excluded_scaffold_cap"
    ranked.loc[kept.index, "status"] = "retained_below_final_three"
    ranked.loc[kept.head(3).index, "status"] = "selected"
    return ranked


def baseline():
    features = table(QUALIFIED, FEATURES + ["qualified_rank"])
    if digest(ORIGINAL_PRED) != GATE["predictions_sha256"]:
        raise ValueError("Frozen ADMET predictions have changed")
    pred = table(ORIGINAL_PRED, ["role", "smiles", *LIMITS]).query("role == 'qualified'")
    ranked = evaluate(score_panel(features, pred))
    if len(ranked) != GATE["input_parents"] or not np.array_equal(ranked.qualified_rank, np.arange(1, len(ranked)+1)):
        raise ValueError("Frozen input count or RF sort order differs")
    archived = table(ARCHIVED_DECISIONS, ["ro5_status", "fixed_failed_endpoints", "fixed_scaffold_rank",
                                          "fixed_decision"]).reindex(ranked.index)
    if (not archived.ro5_status.eq("pass").all() or not ranked.status.equals(archived.fixed_decision)
            or not ranked.failed_endpoints.equals(archived.fixed_failed_endpoints)):
        raise ValueError("Original Ro5, fixed eligibility or status differs")
    pd.testing.assert_series_equal(ranked.scaffold_rank, pd.to_numeric(archived.fixed_scaffold_rank).astype("Int64"),
                                   check_names=False)
    ref = table(ARCHIVED_RANKS, ["rank_RF_RF_fixed"]).reindex(ranked.index)
    pd.testing.assert_series_equal(ranked["rank"], pd.to_numeric(ref.rank_RF_RF_fixed).astype("Int64"), check_names=False)
    panel = pd.read_csv(PANEL).query("scenario == 'fixed'").set_index(ID).sort_values("panel_rank")
    fixed = ranked.loc[ranked.status.eq("selected")]
    if (int(ranked.passes_five.sum()), int(ranked["rank"].count())) != (1571, 996):
        raise ValueError("Required baseline denominators do not match")
    if list(fixed.index) != list(panel.index) or not np.array_equal(fixed["rank"].to_numpy(), panel.panel_rank.to_numpy()):
        raise ValueError("Fixed finalists do not reproduce in order")
    return ranked


def stage_counts(original, alternative):
    def stages(frame):
        return {"input": frame, "admet_solubility": frame.loc[frame.passes_admet_solubility],
                "all_five": frame.loc[frame.passes_five], "scaffold_cap": frame.loc[frame["rank"].notna()],
                "top3": frame.loc[frame.status.eq("selected")]}
    rows = []
    old_stages = stages(original)
    for key, new in stages(alternative).items():
        old = old_stages[key]
        old_scaffolds, new_scaffolds = set(old.scaffold), set(new.scaffold)
        from_old = new.loc[new.origin.eq("original")]
        from_added = new.loc[new.origin.eq("esol_only")]
        rows.append(dict(stage=key, original_n=len(old), alternative_n=len(new),
                         alternative_original_n=len(from_old), alternative_added_n=len(from_added),
                         original_scaffolds=len(old_scaffolds), alternative_scaffolds=len(new_scaffolds),
                         alternative_original_scaffolds=from_old.scaffold.nunique(),
                         alternative_added_scaffolds=from_added.scaffold.nunique(),
                         gained_scaffolds=len(new_scaffolds-old_scaffolds), lost_scaffolds=len(old_scaffolds-new_scaffolds),
                         gained_ids=len(new.index.difference(old.index)), lost_ids=len(old.index.difference(new.index))))
    return pd.DataFrame(rows)


def compare(original):
    path = HERE / "cohort.csv.gz"
    pred_path = HERE / "predictions.csv.gz"
    cohort_manifest = json.loads((HERE / "cohort_manifest.json").read_text(encoding="utf-8"))
    inference = json.loads((HERE / "inference_manifest.json").read_text(encoding="utf-8"))
    cohort_hash = digest(path)
    if (cohort_hash != cohort_manifest["cohort_csv_gz_sha256"]
            or cohort_hash != inference["cohort_sha256"] or digest(pred_path) != inference["predictions_sha256"]):
        raise ValueError("Cohort or predictions differ from their respective run records")
    features = table(path, FEATURES + ["ro5_status"])
    if (len(features) != 16888 or not features.ro5_status.eq("pass").all()
            or not features.esol_logS.lt(-5).all() or not original.esol_logS.ge(-5).all()):
        raise ValueError("ESOL-only cohort or archived Ro5 results differ")
    prediction = table(pred_path, ["smiles", *LIMITS])
    rescued = score_panel(features[FEATURES], prediction).assign(origin="esol_only")
    old_inputs = original[FEATURES + list(LIMITS)].assign(origin="original")
    alternative = evaluate(pd.concat([old_inputs, rescued], verify_integrity=True))
    rank_cols = ["eligible_rank", "scaffold_rank", "rank", "status"]
    audit = alternative.rename(columns={k: "alternative_"+k for k in rank_cols}).join(
        original[rank_cols].add_prefix("original_"), validate="one_to_one")
    audit.loc[rescued.index, "original_status"] = "excluded_esol"
    panel = audit.loc[audit.alternative_status.eq("selected") | audit.original_status.eq("selected")]
    counts = stage_counts(original, alternative)
    picked = alternative.loc[alternative.status.eq("selected")]
    archive = original.loc[original.status.eq("selected")]
    new = alternative.loc[rescued.index]
    summary = dict(original_top3=list(archive.index), alternative_top3=list(picked.index),
                   shared_top3=archive.index.intersection(picked.index).tolist(),
                   original_scaffold_cap=CAP, alternative_scaffold_cap=CAP, thresholds=LIMITS,
                   extra_cohort_size=len(new), extra_predicted_above_solubility_cutoff=int(new.passes_admet_solubility.sum()),
                   extra_predicted_below_solubility_cutoff=int((~new.passes_admet_solubility).sum()),
                   extra_all_five_pass=int(new.passes_five.sum()),
                   extra_solubility_pass_but_risk_failure=int((new.passes_admet_solubility & ~new.passes_four_risks).sum()),
                   extra_fails_per_endpoint={name:int(new.failed_endpoints.str.contains(name, regex=False).sum())
                                             for name in LIMITS},
                   original_input_hashes={p.relative_to(EXP).as_posix():digest(p) for p in
                                          [QUALIFIED, ORIGINAL_PRED, ARCHIVED_DECISIONS, ARCHIVED_RANKS, PANEL,
                                           AUDIT/"admet_gate.json", AUDIT/"rank_admet.py"]},
                   alternative_inputs_sha256={p.name:digest(p) for p in [path, pred_path, HERE/"comparison_protocol.json"]},
                   stage_counts=counts.to_dict("records"))
    return audit, panel, counts, summary


def save(results, check):
    audit, panel, counts, summary = results
    with TemporaryDirectory(dir=HERE) as stage:
        temp = Path(stage)
        audit.to_csv(temp/"ranking_decisions.csv.gz", compression={"method":"gzip","mtime":0}, lineterminator="\n")
        panel.to_csv(temp/"finalist_comparison.csv", lineterminator="\n")
        shortlist_columns = ["alternative_rank", "alternative_status", "alternative_eligible_rank", "alternative_scaffold_rank",
                             "predicted_pIC50", "nearest_train_similarity", "esol_logS", SOL, *RISKS, "smiles", "scaffold"]
        added = audit.loc[audit.origin.eq("esol_only") & audit.passes_five, shortlist_columns]
        added.sort_values(["alternative_rank", "alternative_eligible_rank"], na_position="last").to_csv(
            temp/"additional_shortlist.csv", lineterminator="\n")
        counts.to_csv(temp/"stage_counts.csv", index=False, lineterminator="\n")
        (temp/"ranking_summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8", newline="\n")
        for path in temp.iterdir():
            dest = HERE/path.name
            if check:
                if digest(path) != digest(dest):
                    raise ValueError(f"Saved results differ for {path.name}")
            else:
                path.replace(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-only", action="store_true")
    parser.add_argument("--check", action="store_true", help="Recompute and check saved output bytes")
    args = parser.parse_args()
    frozen = baseline()
    print(f"Baseline {len(frozen):,} -> {frozen.passes_five.sum():,} -> {frozen['rank'].count():,}: "
          + ", ".join(frozen.index[frozen.status.eq("selected")]))
    if not args.baseline_only:
        results = compare(frozen)
        save(results, args.check)
        print(results[2].to_string(index=False))
