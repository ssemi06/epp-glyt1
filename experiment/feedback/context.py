"""Compare screening yield, saved file sizes, physical-property rules and censored labels."""
import json
from pathlib import Path

import pandas as pd
from rdkit import Chem

OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
PILOT = EXPERIMENT / "screening"
FULL = EXPERIMENT / "full_library"
SELECTION = FULL / "selection"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def screening_comparison():
    pilot = pd.read_csv(PILOT / "scored.csv")
    passed = pilot[pilot[["pass_activity", "pass_reference", "pass_nearest_train", "pass_properties"]].all(axis=1)]
    full = pd.read_csv(SELECTION / "qualified.csv.gz")
    original = pd.read_csv(PILOT / "representatives.csv")
    final = pd.read_csv(SELECTION / "representatives_all_models.csv")
    def keys(frame):
        return {Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in frame.smiles}

    audit = read_json(SELECTION / "selection_audit.json")
    storage = {}
    for label, root, patterns in (
        ("pilot", PILOT, ["*.csv", "*.json"]),
        ("full", FULL, ["chembl_37_chemreps.txt.gz", "missing_smiles_ids.csv.gz", "results/*.csv.gz",
                         "chemprop_results/*.csv.gz", "selection/*.csv*", "selection/*.json"])):
        files = [file for pattern in patterns for file in sorted(root.glob(pattern))]
        storage[label] = {pattern: sum(f.stat().st_size for f in root.glob(pattern)) for pattern in patterns}
        assert len(files) == len(set(files))
    full_scaffolds, pilot_scaffolds = set(full.scaffold), set(passed.scaffold)
    comparison = {
        "pilot_scored_parents": len(pilot), "full_scored_ids": audit["rf_scored_ids"],
        "pilot_qualifying_parents": len(passed), "full_qualifying_parents": len(full),
        "pilot_qualifying_scaffolds": len(pilot_scaffolds), "full_qualifying_scaffolds": len(full_scaffolds),
        "shared_qualifying_achiral_parents": len(keys(full) & keys(passed)),
        "shared_qualifying_murcko_scaffolds": len(full_scaffolds & pilot_scaffolds),
        "full_qualifying_scaffolds_absent_from_pilot_qualified": len(full_scaffolds - pilot_scaffolds),
        "top3_murcko_scaffolds_shared_between_runs": len(set(original.scaffold) & set(final.scaffold)),
        "pilot_top3_ids": original.molecule_id.tolist(), "full_top3_ids": final.molecule_id.tolist(),
        "pilot_score_table_bytes": (PILOT / "model_predictions.csv").stat().st_size,
        "full_compressed_score_table_bytes": sum(storage["full"][k] for k in ("results/*.csv.gz", "chemprop_results/*.csv.gz")),
        "file_bytes_by_path_pattern": storage,
        "storage_definition": "Logical file bytes, not allocated disk space. Both primary score tables and additional "
                              "input/derived products itemized. Raw pilot CSV carries ID and RF score; full gzipped "
                              "shards also carry standardized structures, eligibility/similarity annotations and Chemprop predictions."
    }
    (OUT / "pilot_full_comparison.json").write_text(json.dumps(comparison, indent=2) + "\n", encoding="utf-8")


def property_profile():
    rules = read_json(PILOT / "protocol.json")
    ref = pd.read_csv(SELECTION / "reference.csv").assign(role="reference")
    reps = pd.read_csv(SELECTION / "representatives_all_models.csv").assign(role="representative")
    table = pd.concat([ref, reps], ignore_index=True)
    profile = table[["molecule_id", "role", "mw_da", "logP", "tpsa_A2", "esol_logS"]].copy()
    profile["pass_mw"] = profile.mw_da.le(rules["max_mw_da"])
    profile["pass_logP"] = profile.logP.between(rules["min_logP"], rules["max_logP"])
    profile["pass_tpsa"] = profile.tpsa_A2.le(rules["max_tpsa_A2"])
    profile["pass_esol"] = profile.esol_logS.ge(rules["min_esol_logS_mol_L"])
    profile = profile.merge(pd.read_csv(SELECTION / "admet_profile.csv")[["molecule_id", "Caco2_Wang"]],
                            on="molecule_id", validate="one_to_one")
    assert len(profile) == 4
    profile.to_csv(OUT / "property_comparison.csv", index=False)


def label_bounds():
    records = pd.read_csv(EXPERIMENT / "data/measurement_audit.csv", keep_default_na=False)
    # Otherwise eligible measurements discarded solely because only an inequality was reported.
    bounds = records[records.all_exclusions.eq("qualifier_or_missing_relation")].copy()
    assert set(bounds.standard_relation).issubset({"<", ">"}) and set(bounds.standard_units) == {"nM"}
    assert set(bounds.standard_type) == {"IC50"}
    cutoff = 10 ** (9 - read_json(PILOT / "protocol.json")["min_predicted_pIC50"])
    bounds["class_from_bound"] = "unresolved_at_cutoff"
    values = pd.to_numeric(bounds.standard_value)
    bounds.loc[bounds.standard_relation.eq("<") & values.le(cutoff), "class_from_bound"] = "active_side"
    bounds.loc[bounds.standard_relation.eq(">") & values.ge(cutoff), "class_from_bound"] = "below_active_threshold"
    bounds = bounds.rename(columns={"standard_value": "bound_nM", "standard_relation": "IC50_relation"})
    bounds[["activity_id", "molecule_id", "document_id", "assay_id", "IC50_relation", "bound_nM",
            "class_from_bound"]].to_csv(OUT / "censored_measurements.csv", index=False)


if __name__ == "__main__":
    screening_comparison()
    property_profile()
    label_bounds()
