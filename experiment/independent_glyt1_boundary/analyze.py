"""Evaluate exact human GlyT1 uptake measurements against the original frozen models."""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
import torch

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model
from chemistry import scaffold_smiles, standardize_smiles
from full_library.select_features import make_reference_data, similarity_features
from screen import connectivity

CHECKSUM = "ddb3a328c61f3686a37d1eabef2ff1052747b1f8bddf710e934e449289783f64"
CURATED = EXP / "data/curated.csv"
ARCHIVED = EXP / "data_expansion/uptake_audit.csv"
PRIOR = EXP / "week2_validation/predictions.csv"
TARGET_ROWS = EXP / "data/measurement_audit.csv"
TARGET_STRUCTURES = EXP / "data/target_structures.csv"
MODELS = EXP / "model_results"
DOCUMENTS = HERE / "chembl_documents.json"
BANDS = ["[0,0.20)", "[0.20,0.30)", "[0.30,0.40)", "[0.40,1]"]
FIELDS = ["source", "record", "molecule_id", "document_id", "assay_id", "smiles", "nM"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def parent(smiles):
    return connectivity(Chem.MolFromSmiles(smiles))


def normalized_id(value):
    return re.sub(r"[^a-zA-Z0-9]", "", str(value)).upper()


def document_aliases(rows, documents):
    ids = set(rows.document_id.map(normalized_id))
    for paper in documents:
        if normalized_id(paper["document_chembl_id"]) in ids:
            for key in ("patent_id", "doi"):
                if paper.get(key):
                    ids.add(normalized_id(paper[key]))
            if paper.get("pubmed_id"):
                ids.add("PMID" + str(paper["pubmed_id"]))
    return ids


def score(rows):
    manifest = json.loads((MODELS / "selection.json").read_text(encoding="utf-8"))
    for filename, expected in manifest["artifact_sha256"].items():
        if sha(MODELS / filename) != expected:
            raise ValueError(f"Checkpoint SHA-256 mismatch: {filename}")
    if sha(model.PROTOCOL_PATH) != manifest["protocol_sha256"] or sha(CURATED) != manifest["curated_sha256"]:
        raise ValueError("Original curation or model protocol differs from training manifest")
    if rows.empty:
        for col in ["nearest_train_similarity", "nearest_train_id", "RF", "Chemprop"]:
            rows[col] = pd.Series(dtype="object" if col.endswith("_id") else "float64")
        return
    torch.set_num_threads(2)
    reference = make_reference_data()
    sims = [similarity_features(Chem.MolFromSmiles(s), reference) for s in rows.smiles]
    rows["nearest_train_similarity"] = [s[1] for s in sims]
    rows["nearest_train_id"] = [s[2] for s in sims]
    forest = joblib.load(MODELS / "random_forest.joblib")
    rows["RF"] = forest.predict(model.fingerprint_matrix(rows.smiles))
    checkpoint = torch.load(MODELS / "chemprop.pt", weights_only=True, map_location="cpu")
    net = model.graph_model()
    net.load_state_dict(checkpoint["state"])
    rows["Chemprop"] = model.graph_predict(net, model.graphs(rows.smiles), checkpoint["mean"], checkpoint["scale"])


def audit_rows(raw, archived, supplement, reference=False):
    orig = pd.read_csv(CURATED)
    prior = pd.read_csv(PRIOR)
    target = pd.read_csv(TARGET_ROWS, keep_default_na=False)
    previous = target[target.document_id.isin(prior.document_id)]
    # Include all original patent-family assay records, even bounds that cannot label activity at 316 nM.
    prior_ids = set(orig.molecule_ids.str.split("|", regex=False).explode()) | set(previous.molecule_id)
    original_parents = set(orig.smiles.map(parent))
    previous_parents = set(previous.loc[previous.smiles.ne(""), "smiles"].map(parent))
    prior_parents = original_parents | previous_parents
    documents = json.loads(DOCUMENTS.read_text(encoding="utf-8"))["documents"]
    expected = set(orig.document_id) | set(prior.document_id) | {"CHEMBL1141019", "CHEMBL1208781"}
    if {d["document_chembl_id"] for d in documents} != expected:
        raise ValueError("Incomplete source document/PMID crosswalk")
    used = pd.concat([orig[["document_id","assay_id"]], prior[["document_id","assay_id"]]])
    used_docs = document_aliases(used, documents) | set(prior.patent_id.map(normalized_id))
    used_assays = set(used.assay_id)
    if supplement:
        prior_ids.update(archived.molecule_id)
        prior_parents.update(archived.parent_connectivity)
        used_docs.update(document_aliases(archived, documents))
        used_docs.update(["WO2015055698A1", "US20150105397A1"])
        used_assays.update(archived.assay_id)
    if reference:
        patent = pd.read_csv(HERE / "supplement/patent_uptake.csv")
        prior_ids.update(patent.molecule_id)
        prior_parents.update(patent.smiles.map(standardize_smiles).map(parent))
        used_docs.update(patent.document_id.map(normalized_id))
        used_assays.update(patent.assay_id)
    rows = raw[FIELDS].copy()
    rows["smiles"] = rows.smiles.map(standardize_smiles)
    if rows.smiles.isna().any() or rows[FIELDS].isna().any().any() or not np.all(np.isfinite(rows.nM) & (rows.nM > 0)):
        raise ValueError("An input record lacks an exact positive concentration or a valid structure/identity")
    if rows.duplicated(["source", "record"]).any():
        raise ValueError("Repeated source record")
    rows["parent_connectivity"] = rows.smiles.map(parent)
    rows["scaffold"] = rows.smiles.map(scaffold_smiles)
    rows["in_original_305"] = rows.parent_connectivity.isin(original_parents)
    rows["in_previous_patent_records"] = rows.parent_connectivity.isin(previous_parents)
    rows["in_expansion_source_audit"] = rows.parent_connectivity.isin(archived.parent_connectivity)
    listed_parents = set(pd.read_csv(TARGET_STRUCTURES).smiles.map(parent))
    rows["in_original_glyt1_target_measurements_any_endpoint"] = rows.parent_connectivity.isin(listed_parents)
    rows["disposition"] = np.select([rows.document_id.map(normalized_id).isin(used_docs),
        rows.assay_id.isin(used_assays), rows.molecule_id.isin(prior_ids),
        rows.parent_connectivity.isin(prior_parents)],
        ["prior_document", "prior_assay", "prior_molecule_id", "prior_connectivity"], default="included")
    remaining = rows.disposition.eq("included")
    duplicate = rows.loc[remaining, "parent_connectivity"].duplicated(keep=False)
    rows.loc[duplicate[duplicate].index, "disposition"] = "duplicate_achiral_parent"
    return rows


def metrics(rows, source, band):
    active = rows.pIC50 >= 6.5
    out = {"source": source, "band": band, "parents": len(rows), "documents": rows.document_id.nunique(),
           "assays": rows.assay_id.nunique(), "scaffolds": rows.scaffold.nunique(), "observed_active": int(active.sum())}
    for column in ["RF", "Chemprop"]:
        out[column + "_MAE"] = float((rows[column] - rows.pIC50).abs().mean()) if len(rows) else None
        out[column + "_active_recovered"] = int((active & (rows[column] >= 6.5)).sum())
    return out


def main(supplement=None, reference_source=None):
    protocol = HERE / "protocol.json"
    if sha(protocol) != CHECKSUM:
        raise ValueError("Protocol hash mismatch")
    rules = json.loads(protocol.read_text(encoding="utf-8"))
    source = pd.read_csv(ARCHIVED, dtype={"record":str}, keep_default_na=False)
    # The source audit has already flagged low solubility, undefined stereochemistry, censoring and heterogeneous contexts.
    raw = pd.read_csv(supplement, dtype={"record":str}) if supplement else source[source.original_disposition.eq("eligible_before_split")].copy()
    reference_protocol = HERE / "reference_addendum.json"
    if reference_source:
        if sha(reference_protocol) != "4326ad8cc84fb2ed7256af2b4d81b24ed5e9fc585d693f6016754f17fcb2aacf":
            raise ValueError("Reference-panel addendum hash mismatch")
        raw = raw.loc[raw.source.eq(reference_source)].copy()
        if raw.empty:
            raise ValueError(f"No records for {reference_source}")
    raw["nM"] = pd.to_numeric(raw.nM)
    ledger = audit_rows(raw, source, supplement, bool(reference_source))
    rows = ledger[ledger.disposition.eq("included")].copy()
    score(rows)
    rows["pIC50"] = 9 - np.log10(rows.nM)
    bins = list(rules["bins"])
    bins[-1] = np.nextafter(1., 2.)
    rows["band"] = pd.cut(rows.nearest_train_similarity, bins=bins, labels=BANDS, right=False)
    if rows.band.isna().any() or rows.parent_connectivity.duplicated().any():
        raise ValueError("Invalid scored cohort")
    group_rows = []
    for source_id in ["all", *sorted(ledger.source.unique())]:
        members = rows if source_id=="all" else rows[rows.source.eq(source_id)]
        for band in BANDS:
            group_rows.append(metrics(members[members.band.eq(band)], source_id, band))
    paired = []
    for (doc, assay), arm in rows.groupby(["document_id", "assay_id"]):
        lower = arm[arm.band.eq(BANDS[1])]
        upper = arm[arm.band.eq(BANDS[2])]
        if len(lower) and len(upper):
            paired.append({"document_id": doc, "assay_id": assay, "below": metrics(lower, "one_assay", BANDS[1]),
                           "above": metrics(upper, "one_assay", BANDS[2])})
    protected_inputs = [protocol, ARCHIVED, CURATED, PRIOR, TARGET_ROWS, TARGET_STRUCTURES, DOCUMENTS,
                        MODELS / "splits.csv", MODELS / "selection.json", MODELS / "random_forest.joblib",
                        MODELS / "chemprop.pt", model.PROTOCOL_PATH, EXP / "full_library/select_features.py"]
    if supplement:
        protected_inputs.append(supplement)
    out = HERE / "supplement" if supplement else HERE
    cohort_name = "same_program_secondary_patent" if supplement else "archived_source_external_to_original_models"
    if reference_source:
        protected_inputs.extend([reference_protocol, HERE / "supplement/patent_uptake.csv"])
        out = HERE / "supplement" / reference_source
        cohort_name = "separate_reference_publication"
    out.mkdir(exist_ok=True)
    ledger.to_csv(out / "eligibility.csv", index=False)
    rows.to_csv(out / "scored.csv", index=False)
    pd.DataFrame(group_rows).to_csv(out / "by_source_and_band.csv", index=False)
    source_hashes = {f.relative_to(EXP).as_posix():sha(f) for f in protected_inputs}
    summary = {"cohort": cohort_name,
               "input_rows": len(raw), "included_parents": len(rows), "assays": rows.assay_id.nunique(),
               "documents": rows.document_id.nunique(), "dispositions": ledger.disposition.value_counts().to_dict(),
               "intervals": [r for r in group_rows if r["source"]=="all"], "same_assay_adjacent": paired,
               "source_sha256": source_hashes, "scored_sha256": sha(out / "scored.csv")}
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(summary["cohort"], summary["included_parents"], summary["dispositions"])
    print(pd.DataFrame(group_rows).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplement", type=Path, help="Audited exact-only supplemental source CSV inside experiment")
    parser.add_argument("--reference", action="store_true", help="Evaluate each paper in the reference addendum separately")
    args = parser.parse_args()
    if args.reference:
        if args.supplement:
            parser.error("--reference and --supplement select different cohorts")
        reference_path = HERE / "supplement/reference_uptake.csv"
        for paper in ("Li2025", "JAR2003"):
            main(reference_path, paper)
    else:
        main(args.supplement.resolve() if args.supplement else None)
