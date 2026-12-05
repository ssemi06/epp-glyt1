"""Replay original screening decisions for held-out structures and sampled external parents."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(EXP / "full_library"))
from screen import connectivity, descriptors
from select_features import RULES, chemical_scope, make_reference_data, similarity_features
from week2_validation.predict import frozen_predictions

FINAL_STATUSES = {"selected", "below_representative_cap", "lower_ranked_same_scaffold"}
FAILURES = ["bitopertin_reference", "outside_heavy_atom_range", "inorganic_or_unsupported_element",
            "failed_predicted_activity", "failed_bitopertin_dissimilarity",
            "failed_nearest_train_support", "failed_physicochemical"]
FIELDS = ["molecule_id", "parent_connectivity", "scaffold", "source", "document_id", "is_active", "matched_to",
          "rf_pic50", "chemprop_pic50", "bitopertin_similarity", "nearest_train_similarity",
          "first_failure", "passes_cascade"]


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def first_failure(row, ref_scaffold):
    if row["is_reference"]:
        return "bitopertin_reference"
    if row["chemical_scope"] != "in_scope":
        return row["chemical_scope"]
    if row["rf_pic50"] < RULES["min_predicted_pIC50"]:
        return "failed_predicted_activity"
    if (row["bitopertin_similarity"] > RULES["max_bitopertin_similarity"]
            or (RULES["require_distinct_bitopertin_scaffold"] and row["scaffold"] == ref_scaffold)):
        return "failed_bitopertin_dissimilarity"
    if row["nearest_train_similarity"] < RULES["min_nearest_train_similarity"]:
        return "failed_nearest_train_support"
    if not (row["mw_da"] <= RULES["max_mw_da"] and RULES["min_logP"] <= row["logP"] <= RULES["max_logP"]
            and row["tpsa_A2"] <= RULES["max_tpsa_A2"] and row["esol_logS"] >= RULES["min_esol_logS_mol_L"]):
        return "failed_physicochemical"
    return "passed"


def heldout():
    cases = read(HERE / "cohort.csv")
    scores, replay = frozen_predictions(cases)
    observed = cases.merge(scores, on="molecule_id", how="inner", validate="one_to_one", suffixes=("_cohort", ""))
    if len(observed) != len(cases):
        raise ValueError("A held-out structure is missing from model replay")
    for method, atol in [("rf_pic50", 1e-9), ("chemprop_pic50", 1e-4)]:
        np.testing.assert_allclose(observed[method], observed[method + "_cohort"], atol=atol, rtol=0)
    reference = read(EXP / "screening/reference.csv").iloc[0]
    ref_parent = connectivity(Chem.MolFromSmiles(reference.smiles))
    fingerprints = make_reference_data()
    rows = []
    for row in observed.to_dict("records"):
        mol = Chem.MolFromSmiles(row["smiles"])
        ref_sim, near, neighbor = similarity_features(mol, fingerprints)
        if (connectivity(mol) != row["parent_connectivity"] or abs(near - row["nearest_train_similarity"]) > 1e-9
                or neighbor != row["nearest_train_id"]):
            raise ValueError(f"Structure or neighbor mismatch for {row['molecule_id']}")
        row.update(descriptors(mol))
        row.update({"chemical_scope": chemical_scope(mol), "bitopertin_similarity": ref_sim,
                    "is_reference": row["parent_connectivity"] == ref_parent or row["molecule_id"] == reference.molecule_id})
        row["first_failure"] = first_failure(row, reference.scaffold)
        row["passes_cascade"] = row["first_failure"] == "passed"
        rows.append(row)
    measured = pd.DataFrame(rows)
    measured.to_csv(HERE / "heldout_replay.csv", index=False)
    (HERE / "heldout_replay_audit.json").write_text(json.dumps(replay, indent=2) + "\n", encoding="utf-8")
    checks = []
    for source, group in [("all", measured), *measured.groupby("source", sort=True)]:
        for method in ["rf_pic50", "chemprop_pic50"]:
            label = group.observed_active
            predicted = group[method].ge(RULES["min_predicted_pIC50"])
            checks.append({"source": source, "method": method, "n_active": int(label.sum()),
                           "n_below_threshold": int((~label).sum()), "AUROC": roc_auc_score(label, group[method]),
                           "balanced_accuracy": balanced_accuracy_score(label, predicted),
                           "true_positives": int((label & predicted).sum()),
                           "true_negatives": int((~label & ~predicted).sum())})
    pd.DataFrame(checks).to_csv(HERE / "measured_control_metrics.csv", index=False)


def assemble():
    measured = read(HERE / "heldout_replay.csv")
    positives = measured.loc[measured.observed_active].assign(matched_to="", is_active=True)
    measured_parents = set(measured.parent_connectivity)
    background = read(HERE / "background.csv.gz").rename(columns={"background": "panel"})
    if set(background.parent_connectivity) & measured_parents or set(background.molecule_id) & set(measured.molecule_id):
        raise ValueError("A background structure overlaps a held-out measurement")
    if not set(background.decision) <= (set(FAILURES) | FINAL_STATUSES):
        raise ValueError(f"Unexpected background dispositions: {set(background.decision) - set(FAILURES) - FINAL_STATUSES}")
    reference = read(EXP / "screening/reference.csv").iloc[0]
    ref_parent = connectivity(Chem.MolFromSmiles(reference.smiles))
    background["is_reference"] = (background.parent_connectivity.eq(ref_parent)
                                  | background.molecule_id.eq(reference.molecule_id))
    background["first_failure"] = [first_failure(r, reference.scaffold) for r in background.to_dict("records")]
    archived = background.decision.replace({s: "passed" for s in FINAL_STATUSES})
    if not background.first_failure.eq(archived).all():
        raise ValueError("Screening replay disagrees with archived background dispositions")
    background["passes_cascade"] = background.first_failure.eq("passed")
    background = background.assign(source="background", document_id="", is_active=False)
    populations = []
    for panel, neg in background.groupby("panel", sort=True):
        if panel == "matched" and set(neg.matched_to.dropna()) != set(positives.molecule_id):
            raise ValueError("Some active structures lack matched backgrounds or an unknown active ID was used")
        pool = pd.concat([positives[FIELDS], neg[FIELDS]], ignore_index=True)
        if pool.molecule_id.duplicated().any() or pool.parent_connectivity.duplicated().any():
            raise ValueError(f"Duplicate structure in {panel}")
        if not np.isfinite(pool[["rf_pic50", "chemprop_pic50", "nearest_train_similarity", "bitopertin_similarity"]]).all().all():
            raise ValueError(f"Missing score or similarity in {panel}")
        pool["id_number"] = pool.molecule_id.str.removeprefix("CHEMBL").astype(int)
        order = pool[pool.passes_cascade].sort_values(["rf_pic50", "nearest_train_similarity", "id_number"],
                                                      ascending=[False, False, True])
        leaders = order.drop_duplicates("scaffold").index
        pool["is_scaffold_rep"] = pool.index.isin(leaders)
        pool["in_final_three"] = pool.index.isin(leaders[:RULES["max_representatives"]])
        populations.append(pool.drop(columns="id_number").assign(panel=panel))
    scores = pd.concat(populations, ignore_index=True)
    scores.to_csv(HERE / "replay_scores.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    flows = []
    for (panel, source), g in scores.groupby(["panel", "source"], sort=True):
        passed, n = g.first_failure, len(g)
        flow = {"panel": panel, "source": source, "input": n}
        for stage, reasons in [
            ("chemical_scope", FAILURES[:3]), ("activity", FAILURES[3:4]),
            ("bitopertin_dissimilarity", FAILURES[4:5]), ("training_support", FAILURES[5:6]),
            ("physicochemical", FAILURES[6:])]:
            n -= int(passed.isin(reasons).sum())
            flow[stage] = n
        if n != int(g.passes_cascade.sum()):
            raise ValueError("Screening stage totals do not reconcile")
        flow.update({"scaffold_rep": int(g.is_scaffold_rep.sum()), "top_three": int(g.in_final_three.sum())})
        flows.append(flow)
    pd.DataFrame(flows).to_csv(HERE / "replay_flow.csv", index=False)
    scores.loc[scores.in_final_three].sort_values(["panel", "rf_pic50", "nearest_train_similarity"],
        ascending=[True, False, False]).to_csv(HERE / "top_three.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="?", choices=["all", "heldout", "assemble"], default="all")
    stage = parser.parse_args().stage
    if stage in ("heldout", "all"):
        heldout()
    if stage in ("assemble", "all"):
        assemble()
