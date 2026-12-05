"""Build a provenance-preserving exact human uptake expansion and audit every exclusion."""

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity


def parent(s):
    return connectivity(Chem.MolFromSmiles(s))


def read_bi():
    rows = []
    for r in pd.read_csv(OUT / "patents/bi_examples.csv").itertuples():
        smi = r.source_smiles
        reason = ""
        if r.low_solubility_flag:
            reason = "patent_low_solubility"
        if "|" in smi:
            if r.example in (74, 75):
                smi = smi.split(" ")[0]
                absolute = [cip for _, cip in Chem.FindMolChiralCenters(Chem.MolFromSmiles(smi))]
                if absolute != [{74: "R", 75: "S"}[r.example]]:
                    raise ValueError(f"Patent configuration mismatch for {r.example}")
            elif not reason:
                reason = "unknown_absolute_configuration"
        rows.append({"source": "BI_patent", "record": str(r.example), "molecule_id": r.bindingdb_id,
                     "document_id": "US9233953B2", "assay_id": "US9233953B2_uptake",
                     "source_smiles": smi, "nM": r.uptake_ic50_nM, "source_exclusion": reason})
    return rows


def read_supplement():
    data = json.loads(gzip.decompress((OUT / "uptake_activities.json.gz").read_bytes()))["activities"]
    rows = []
    for r in data:
        code = ""
        if (r["standard_type"], r["standard_relation"], r["standard_units"]) != ("IC50", "=", "nM"):
            code = "no_exact_uptake_ic50_nm"
        elif (r["potential_duplicate"] or r["data_validity_comment"] not in (None, "Manually validated")
              or any(r[k] is not None for k in ("standard_upper_value", "assay_variant_mutation", "assay_variant_accession"))):
            code = "quality_or_variant"
        rows.append({"source": r["assay_chembl_id"], "record": str(r["activity_id"]),
                     "molecule_id": r["molecule_chembl_id"], "document_id": r["document_chembl_id"],
                     "assay_id": r["assay_chembl_id"], "source_smiles": r["canonical_smiles"],
                     "nM": r["standard_value"], "source_exclusion": code})
    return rows


def main():
    rows = read_bi() + read_supplement()
    pub = pd.read_csv(OUT / "pubchem/training_additions.csv")
    for r in pub.itertuples():
        rows.append({"source": "PubChem_publication", "record": str(r.molecule_id),
                     "molecule_id": r.molecule_id, "document_id": r.document_id, "assay_id": r.assay_id,
                     "source_smiles": r.smiles, "nM": 10.0 ** (9 - r.pIC50), "source_exclusion": ""})
    audit = pd.DataFrame(rows)
    audit["nM"] = pd.to_numeric(audit.nM)
    audit["smiles"] = audit.source_smiles.map(standardize_smiles)
    if audit.smiles.isna().any():
        raise ValueError("Review a missing structure")
    audit["parent_connectivity"] = audit.smiles.map(parent)
    audit["scaffold"] = audit.smiles.map(scaffold_smiles)
    exact = pd.read_csv(EXP / "data/curated.csv")
    audit["disposition"] = audit.source_exclusion

    def exclude(mask, reason):
        audit.loc[mask & audit.disposition.eq(""), "disposition"] = reason

    possible = audit[audit.disposition.eq("")]
    if not (possible.nM.gt(0) & np.isfinite(possible.nM)).all():
        raise ValueError("An exact concentration is missing")
    # A single structure description reused for two different BI examples has different uptake values.
    # No structure-resolved label can be assigned to those two examples.
    collisions = possible.groupby("smiles").size()
    exclude(audit.smiles.isin(collisions[collisions.gt(1)].index), "ambiguous_repeated_structure_or_context")
    exclude(audit.parent_connectivity.isin(exact.smiles.map(parent)), "existing_exact_parent")
    original = pd.read_csv(EXP / "data/measurement_audit.csv", keep_default_na=False)
    prior = original[original.all_exclusions.str.startswith("same_structure_multiple_assay_contexts")]
    exclude(audit.parent_connectivity.isin(prior.smiles.map(parent)), "original_cross_context_parent")
    ext = pd.read_csv(EXP / "week2_validation/predictions.csv")
    external_docs = set(ext.document_id) | set(ext.patent_id)
    external_rows = original[original.document_id.isin(external_docs)].copy()
    external_structures = external_rows.loc[external_rows.smiles.ne(""), "smiles"]
    exclude(audit.document_id.isin(external_docs) | audit.assay_id.isin(external_rows.assay_id)
            | audit.molecule_id.isin(external_rows.molecule_id)
            | audit.parent_connectivity.isin(external_structures.map(parent))
            | audit.scaffold.isin(external_structures.map(scaffold_smiles)), "external_patent_protection")
    audit.loc[audit.disposition.eq(""), "disposition"] = "eligible_before_split"
    audit["pIC50"] = np.nan
    eligible = audit.disposition.eq("eligible_before_split")
    audit.loc[eligible, "pIC50"] = 9 - np.log10(audit.loc[eligible, "nM"])
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    held = splits[~splits.split.eq("train")]
    audit["original_disposition"] = audit.disposition
    audit.loc[eligible & audit.scaffold.isin(held.scaffold), "original_disposition"] = "original_heldout_scaffold"
    audit.to_csv(OUT / "uptake_audit.csv", index=False)
    fit = audit[audit.original_disposition.eq("eligible_before_split")].copy()
    assert fit.molecule_id.is_unique and fit.smiles.is_unique
    fit.to_csv(OUT / "original_uptake_additions.csv", index=False)
    pool = pd.read_csv(EXP / "full_library/selection/qualified.csv.gz")
    # Some reviewed rows have only a bound or unknown stereo. Any human assay flag counts for prior measurement.
    matches = pool[pool.smiles.map(parent).isin(set(audit.parent_connectivity))].copy()
    matches.to_csv(OUT / "qualified_source_matches.csv", index=False)
    new = set(fit.scaffold) - set(splits.loc[splits.split.eq("train"), "scaffold"])
    summary = {"audited_rows": len(audit), "counts_by_source_and_original_disposition": [
        {"source": g[0], "disposition": g[1], "rows": int(n)}
        for g, n in audit.groupby(["source", "original_disposition"]).size().items()],
        "eligible_before_split": int(eligible.sum()), "original_added": len(fit),
        "added_by_source": fit.source.value_counts().to_dict(), "new_scaffolds": len(new),
        "added_scaffolds": fit.scaffold.nunique(), "added_achiral_parents": fit.parent_connectivity.nunique(),
        "original_train_total": 213 + len(fit), "original_train_scaffolds": 79 + len(new),
        "original_additions_active": int(fit.pIC50.ge(6.5).sum()), "matches_among_24962": len(matches),
        "matches_among_three": len(set(matches.molecule_id) & set(pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv").molecule_id))}
    (OUT / "uptake_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
