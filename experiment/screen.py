"""Prepare the independent ChEMBL pool and apply the frozen rules to model scores."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, Fragments, Lipinski, rdFingerprintGenerator, rdMolDescriptors

from chemistry import scaffold_smiles, standardize_smiles
from fetch_library import read_snapshot

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "screening"
RULE = json.loads((OUT / "protocol.json").read_text(encoding="utf-8"))
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)


def connectivity(mol):
    # isomericSmiles=False discards both stereo labels and atom isotope labels.
    return Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)


def fingerprint(smiles):
    return MORGAN.GetFingerprint(Chem.MolFromSmiles(smiles))


def descriptors(mol):
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    rotors = Lipinski.NumRotatableBonds(mol)
    arom_fraction = sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumAtoms()
    # Coefficients of the Walters RDKit refit. See sources in screening/protocol.json.
    logs = (0.26121066137801696 - 0.0066138847738667125 * mw - 0.7416739523408995 * logp
            + 0.003451545565957996 * rotors - 0.42624840441316975 * arom_fraction)
    return {"mw_da": mw, "logP": logp, "tpsa_A2": rdMolDescriptors.CalcTPSA(mol), "esol_logS": logs,
            "rings": rdMolDescriptors.CalcNumRings(mol), "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
            "amide_groups": Fragments.fr_amide(mol), "sulfone_groups": Fragments.fr_sulfone(mol),
            "fluorine_atoms": sum(a.GetAtomicNum() == 9 for a in mol.GetAtoms())}


def prepare():
    raw_dir = ROOT / "data" / "raw"
    target_manifest = json.loads((raw_dir / "glyt1_manifest.json").read_text(encoding="utf-8"))
    source_manifest = read_snapshot()
    if target_manifest["chembl_db_version"] != source_manifest["status"]["chembl_db_version"]:
        raise ValueError("Library and target snapshots come from different ChEMBL releases")
    with gzip.open(raw_dir / "glyt1_activities.json.gz", "rt", encoding="utf-8") as handle:
        activities = json.load(handle)
    excluded_ids = {a["molecule_chembl_id"] for a in activities}
    target_parents = {standardize_smiles(a.get("canonical_smiles")) for a in activities}
    excluded_keys = {connectivity(Chem.MolFromSmiles(s)) for s in target_parents if s}

    src_ref = json.loads((OUT / "reference_source.json").read_text(encoding="utf-8"))
    ref_smiles = standardize_smiles(src_ref["raw_smiles"])
    ref_mol = Chem.MolFromSmiles(ref_smiles)
    reference = {"molecule_id": src_ref["molecule_id"], "name": src_ref["name"],
                 "smiles": ref_smiles, "scaffold": scaffold_smiles(ref_smiles), **descriptors(ref_mol)}
    pd.DataFrame([reference]).to_csv(OUT / "reference.csv", index=False)
    ref_key = connectivity(ref_mol)

    source = pd.read_csv(OUT / "library_source.csv", keep_default_na=False)
    seen = set()
    prepared, audit = [], []
    # Collect all source labels and IDs before picking the lowest ID per structure.
    source["id_number"] = source.molecule_id.str.removeprefix("CHEMBL").astype(int)
    by_id = source.sort_values("id_number").groupby("molecule_id", sort=False)
    for mol_id, group in by_id:
        source_names = "|".join(sorted(set(group.source)))
        raws = set(group.raw_smiles) - {""}
        if len(raws) > 1:
            forms = {standardize_smiles(s) for s in raws}
            if len(forms) > 1:
                raise ValueError("Distinct standardized structures for " + mol_id)
        smiles = standardize_smiles(min(raws)) if raws else None
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        key = connectivity(mol) if mol is not None else ""
        desc = {"molecule_id": mol_id, "source": source_names, "smiles": smiles or "", "connectivity": key}
        reason = "ready"
        if mol_id == reference["molecule_id"] or key == ref_key:
            reason = "bitopertin_reference"
        elif mol_id in excluded_ids or key in excluded_keys:
            reason = "known_human_GlyT1_record"
        elif mol is None:
            reason = "unavailable_or_invalid_structure"
        elif key in seen:
            reason = "duplicate_parent_connectivity"
        elif not RULE["min_heavy_atoms"] <= mol.GetNumHeavyAtoms() <= RULE["max_heavy_atoms"]:
            reason = "outside_heavy_atom_range"
        else:
            elements = {atom.GetSymbol() for atom in mol.GetAtoms()}
            if "C" not in elements or not elements.issubset(RULE["supported_elements"]):
                reason = "inorganic_or_unsupported_element"
        if reason == "ready":
            seen.add(key)
            names = sorted(set(group["name"]) - {""})
            prepared.append({"molecule_id": mol_id, "name": "|".join(names), "source": source_names,
                             "smiles": smiles, "scaffold": scaffold_smiles(smiles), **descriptors(mol)})
        audit.append({**desc, "disposition": reason})

    table = pd.DataFrame(prepared)
    table.to_csv(OUT / "library_ready.csv", index=False)
    pd.DataFrame(audit).to_csv(OUT / "library_audit.csv", index=False)
    print(f"{len(source)} source rows, {len(audit)} unique IDs, {len(table)} inference-ready parents")


def select():
    ready = pd.read_csv(OUT / "library_ready.csv", keep_default_na=False)
    scores = pd.read_csv(OUT / "model_predictions.csv")
    if set(ready.molecule_id) != set(scores.molecule_id):
        raise ValueError("Each candidate must have a model prediction")
    table = ready.merge(scores[["molecule_id", "predicted_pIC50", "selected_model"]],
                        on="molecule_id", how="left", validate="one_to_one")
    if scores.selected_model.nunique(dropna=False) != 1 or not np.isfinite(table.predicted_pIC50).all():
        raise ValueError("A single selected model and finite predictions are required")
    reference = pd.read_csv(OUT / "reference.csv").iloc[0]
    ref_fp = fingerprint(reference.smiles)
    splits = pd.read_csv(ROOT / "model_results" / "splits.csv")
    all_observed = set(splits.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s))))
    library_keys = set(table.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s))))
    overlap = all_observed & library_keys
    if overlap:
        raise ValueError("Candidate connectivity overlaps an experimental split")
    train = splits.loc[splits.split == "train"].sort_values("molecule_id").reset_index(drop=True)
    train_fps = [fingerprint(s) for s in train.smiles]
    reference_similarity, nearest_similarity, nearest_id = [], [], []
    for s in table.smiles:
        fp = fingerprint(s)
        reference_similarity.append(DataStructs.TanimotoSimilarity(fp, ref_fp))
        neighbors = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
        idx = int(np.argmax(neighbors))
        nearest_similarity.append(neighbors[idx])
        nearest_id.append(train.molecule_id.iloc[idx])
    table["bitopertin_similarity"] = reference_similarity
    table["nearest_train_similarity"] = nearest_similarity
    table["nearest_train_id"] = nearest_id
    table["pass_activity"] = table.predicted_pIC50 >= RULE["min_predicted_pIC50"]
    table["pass_reference"] = ((table.bitopertin_similarity <= RULE["max_bitopertin_similarity"]) &
                               (table.scaffold != reference.scaffold))
    table["pass_nearest_train"] = table.nearest_train_similarity >= RULE["min_nearest_train_similarity"]
    table["pass_properties"] = ((table.mw_da <= RULE["max_mw_da"]) &
                                table.logP.between(RULE["min_logP"], RULE["max_logP"]) &
                                (table.tpsa_A2 <= RULE["max_tpsa_A2"]) &
                                (table.esol_logS >= RULE["min_esol_logS_mol_L"]))
    table["failed_property_rules"] = [
        "|".join(name for name, flag in (
            ("mw_da", r.mw_da > RULE["max_mw_da"]),
            ("logP", not RULE["min_logP"] <= r.logP <= RULE["max_logP"]),
            ("tpsa_A2", r.tpsa_A2 > RULE["max_tpsa_A2"]),
            ("esol_logS", r.esol_logS < RULE["min_esol_logS_mol_L"])
        ) if flag) for r in table.itertuples()
    ]
    table["id_number"] = table.molecule_id.str.removeprefix("CHEMBL").astype(int)
    table = table.sort_values(["predicted_pIC50", "nearest_train_similarity", "id_number"],
                              ascending=[False, False, True]).drop(columns="id_number").reset_index(drop=True)
    table["rank"] = pd.array([pd.NA] * len(table), dtype="Int64")
    table["representative"] = False
    table["decision"] = ""
    raw = pd.read_csv(OUT / "library_source.csv", usecols=["molecule_id"])
    flow = [
        ("source_rows", len(raw), "source_record"),
        ("unique_input_ids", raw.molecule_id.nunique(), "molecule_id"),
        ("prediction_ready", len(table), "unique_parent"),
    ]
    eligible = pd.Series(True, index=table.index)
    for stage, flag in zip(RULE["flow_order"][:4],
                           ["pass_activity", "pass_reference", "pass_nearest_train", "pass_properties"]):
        table.loc[eligible & ~table[flag], "decision"] = "failed_" + stage
        eligible &= table[flag]
        flow.append((stage, int(eligible.sum()), "unique_parent"))
    distinct = table.loc[eligible].drop_duplicates("scaffold", keep="first")
    table.loc[eligible, "decision"] = "lower_ranked_same_scaffold"
    table.loc[distinct.index, "decision"] = "below_representative_cap"
    table.loc[distinct.index, "rank"] = range(1, len(distinct) + 1)
    picks = distinct.index[:RULE["max_representatives"]]
    table.loc[picks, "decision"] = "selected"
    table.loc[picks, "representative"] = True
    table["limitations"] = "GlyT1 cellular uptake prediction; no experimental confirmation, EPP efficacy or selectivity assessment."
    table.loc[table.source.str.contains("GlyT2"), "limitations"] += " GlyT2-annotated library member; assess potential cross-target activity."
    table.to_csv(OUT / "scored.csv", index=False)
    table.loc[picks].to_csv(OUT / "representatives.csv", index=False)
    flow.extend([("scaffold_representative", len(distinct), "unique_scaffold"),
                 ("top_representatives", len(picks), "unique_parent")])
    counts = pd.DataFrame(flow, columns=["stage", "count", "unit"])
    counts.to_csv(OUT / "flow.csv", index=False)
    selection_audit = {
        "selected_model": str(scores.selected_model.iloc[0]), "scores": len(scores),
        "training_neighbors_considered": len(train), "unique_scored_connectivities": len(library_keys),
        "scored_connectivities_overlapping_any_experimental_split": len(overlap),
        "unique_scaffolds_scored": int(table.scaffold.nunique()),
        "selected_ids": table.loc[picks, "molecule_id"].tolist(),
        "protocol_sha256": hashlib.sha256((OUT / "protocol.json").read_bytes()).hexdigest(),
        "scores_sha256": hashlib.sha256((OUT / "model_predictions.csv").read_bytes()).hexdigest(),
    }
    (OUT / "selection_audit.json").write_text(json.dumps(selection_audit, indent=2) + "\n", encoding="utf-8")
    print(counts.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "select"))
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare()
    else:
        select()
