"""Reconcile three human target indices, source assays and archived GlyT1 structures."""
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import sys

import pandas as pd
from rdkit import Chem

from fetch import HERE, RAW, HUMAN_RNAI_SCREENS

EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles

HOLDOUT_PATENTS = {"US8653100B2", "US9067871B2"}
SSR_PRIMARY = "https://www.sciencedirect.com/science/article/abs/pii/S0091305708002268"


def raw(name):
    with gzip.open(RAW / name, "rt", encoding="utf8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def connectivity(smiles):
    parent = standardize_smiles(smiles)
    return Chem.MolToSmiles(Chem.MolFromSmiles(parent), isomericSmiles=False) if parent else ""


def archive_chembl():
    with gzip.open(EXP / "data/raw/glyt1_activities.json.gz", "rt", encoding="utf8") as f:
        records = json.load(f)
    by_connectivity = defaultdict(set)
    for r in records:
        key = connectivity(r["canonical_smiles"])
        if key:
            by_connectivity[key].add(r["molecule_chembl_id"])
    extra = pd.read_csv(EXP / "full_library/assay_review/extra_glyt1_activities.csv.gz")
    for r in extra.itertuples():
        key = connectivity(r.canonical_smiles)
        if key:
            by_connectivity[key].add(r.molecule_id)
    return by_connectivity


def assay_category(assay, known_assays, heldout):
    aid, source = assay["AID"], assay["SourceName"]
    if aid in HUMAN_RNAI_SCREENS:
        return "gene_perturbation_screen"
    if source == "ChEMBL":
        if assay["SourceID"] not in known_assays:
            raise ValueError(f"Review previously unarchived ChEMBL assay {aid}")
        return "archived_chembl_assay"
    if source == "BindingDB":
        if heldout:
            return "holdout_patent"
        if "Radioligand Binding" in assay["Name"]:
            return "patent_radioligand_binding"
        if aid == 1802124 and "SK-N-MC" in " ".join(assay["Description"]):
            return "review_in_patent_expansion"
    if aid == 1346976:
        return "curated_literature"
    if aid == 1794809:
        return "membrane_potential"
    raise ValueError(f"Unreviewed PubChem assay {aid}")


def measured(r, source, aid):
    if source == "BindingDB":
        endpoint = r["Standard Type"]
        return endpoint, r.get("Standard Relation", "="), r[endpoint], "nM", ""
    if source == "ChEMBL":
        return (r["Standard Type"], r.get("Standard Relation", ""),
                r.get("Standard Value", "") or r.get("Standard Text Value", ""),
                r.get("Standard Units", ""), r.get("Activity Comment", ""))
    if aid == 1346976:
        endpoint, = [e for e in ("pKi", "pKd", "pEC50", "pIC50") if r[e + "_min"]]
        if r[endpoint + "_min"] != r[endpoint + "_max"]:
            raise ValueError("Review literature interval before exporting a single value")
        return endpoint, "=", r[endpoint + "_min"], "-log10(M)", r["Action"]
    if aid == 1794809:
        return "membrane_potential_IC50_column", "=" if r["IC50"] else "", r["IC50"], "uM", r["Activity Comment"]
    raise ValueError(aid)


def run():
    sources = json.loads((HERE / "sources.json").read_text("utf8"))
    for name, entry in sources.items():
        if sha256(gzip.decompress((RAW / (name + ".gz")).read_bytes())).hexdigest() != entry["sha256_uncompressed"]:
            raise ValueError(f"Modified raw source {name}")

    genes = set(raw("gene.json.gz")["IdentifierList"]["AID"])
    protein = set(raw("protein.json.gz")["IdentifierList"]["AID"])
    links = {d["linkname"]: set(map(int, d["links"])) for d in raw("entrez.json.gz")["linksets"][0]["linksetdbs"]}
    if links["gene_pcassay_rnai"] != HUMAN_RNAI_SCREENS:
        raise ValueError("The set of genome-wide perturbation screens has changed")
    aids = genes | protein | links["gene_pcassay_alltarget_list"]
    summaries = {row["AID"]: row for p in sorted(RAW.glob("summaries_*.json.gz"))
                 for row in raw(p.name)["AssaySummaries"]["AssaySummary"]}
    if aids != set(summaries):
        raise ValueError("Missing assay summary")
    known = archive_chembl()
    known_assays = set(pd.read_csv(EXP / "data/assay_audit.csv").assay_chembl_id)
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    holdouts = pd.read_csv(EXP / "week2_validation/predictions.csv")
    protected = set(holdouts.smiles.map(connectivity))
    holdout_scaffolds = set(holdouts.scaffold)
    exact = set(splits.smiles.map(connectivity))
    eval_scaffolds = set(splits.loc[splits.split.isin(["validation", "test"]), "scaffold"])
    structure, = raw("ssr103800_structure.json.gz")["PropertyTable"]["Properties"]
    reference, = raw("ssr103800_reference.json.gz")["resultList"]["result"]
    if (structure["CID"] != 53316381 or reference["doi"] != "10.1016/j.pbb.2008.06.009"
            or reference["pmid"] != "18621075" or "1.9, 5.3 and 6.8 nM" not in reference["abstractText"]):
        raise ValueError("Review the archived compound and paper annotations")
    if set(splits.split) != {"train", "validation", "test"} or set(holdouts.patent_id) != HOLDOUT_PATENTS:
        raise ValueError("Unexpected original split or external validation patent")

    assays, records, additions = [], [], []
    for aid, assay in sorted(summaries.items()):
        source = assay["SourceName"]
        patent_match = re.search(r"US\d+B\d", assay["Name"])
        patent = patent_match[0] if patent_match else ""
        category = assay_category(assay, known_assays, patent in HOLDOUT_PATENTS)
        assay_row = dict(aid=aid, source=source, source_id=assay["SourceID"], assay_name=assay["Name"],
                         category=category, patent=patent, gene_query=aid in genes, protein_query=aid in protein,
                         entrez_alltarget=aid in links["gene_pcassay_alltarget_list"],
                         unique_sids=assay["SIDCountAll"], unique_cids=assay["CIDCountAll"],
                         compound_rows_reviewed=0, url=f"https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}")
        assays.append(assay_row)
        if category == "gene_perturbation_screen":
            continue
        f = pd.read_csv(RAW / f"data_{aid}.csv.gz", dtype=str, keep_default_na=False)
        f = f[f.PUBCHEM_RESULT_TAG.str.isdigit()]
        if (f.PUBCHEM_SID.nunique() != assay_row["unique_sids"] or f.PUBCHEM_CID.nunique() != assay_row["unique_cids"]
                or (f.PUBCHEM_EXT_DATASOURCE_SMILES == "").any() or not f.PUBCHEM_RESULT_TAG.is_unique):
            raise ValueError(f"Incomplete result table for {aid}")
        assay_row["compound_rows_reviewed"] = len(f)
        for r in f.to_dict("records"):
            smi = standardize_smiles(r["PUBCHEM_EXT_DATASOURCE_SMILES"])
            if not smi:
                raise ValueError(f"Could not read structure in {aid}/{r['PUBCHEM_RESULT_TAG']}")
            key, scaffold = connectivity(smi), scaffold_smiles(smi)
            endpoint, relation, val, units, comment = measured(r, source, aid)
            pmid = r.get("Reference (PubMed ID)", "")
            decision = category
            if aid == 1346976:
                decision = "different_literature_endpoint"
                if endpoint == "pIC50":
                    decision = "new_primary_uptake_IC50"
                    if (r["PUBCHEM_CID"] != "53316381" or pmid != "18621075" or val != "8.7"
                            or smi != standardize_smiles(structure["SMILES"])
                            or key in exact | protected or key in known or scaffold in eval_scaffolds | holdout_scaffolds):
                        raise ValueError("Recheck the SSR-103800 primary study and structure split")
                    # Results section, human SK-N-MC cells. Abstract gives 1.9 nM; GtoPdb rounds to pIC50 8.7.
                    additions.append(dict(molecule_id="PUBCHEM53316381", smiles=smi, scaffold=scaffold,
                                          pIC50=9-math.log10(2), assay_id="PUBCHEM_AID1346976", document_id="PMID18621075",
                                          cid=53316381, IC50_nM=2, reported_plus_minus_nM=0.4, abstract_nM=1.9,
                                          deposited_pIC50=8.7, primary_url=SSR_PRIMARY, compound="SSR-103800"))
            if aid == 1794809:
                decision = {"750": "glycine_substrate_response", "5311283": "one_concentration_no_inhibitor_IC50"}[r["PUBCHEM_CID"]]
            records.append(dict(aid=aid, result_tag=r["PUBCHEM_RESULT_TAG"], cid=r["PUBCHEM_CID"],
                                sid=r["PUBCHEM_SID"], smiles=smi, parent_connectivity=key, scaffold=scaffold,
                                endpoint=endpoint, relation=relation, deposited_value=val, units=units,
                                deposited_outcome=r["PUBCHEM_ACTIVITY_OUTCOME"], comment=comment,
                                pmid=pmid, patent=patent, overlap_chembl37_target_review_ids="|".join(sorted(known.get(key, set()))),
                                overlap_baseline_parent=key in exact, overlap_external_parent=key in protected,
                                overlap_external_scaffold=scaffold in holdout_scaffolds,
                                overlap_val_test_scaffold=scaffold in eval_scaffolds, disposition=decision))
    rows = pd.DataFrame(records)
    rows.to_csv(HERE / "measurement_audit.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    frame = pd.DataFrame(assays)
    frame.to_csv(HERE / "assay_audit.csv", index=False)
    pd.DataFrame(additions).to_csv(HERE / "training_additions.csv", index=False)
    report = dict(gene_query_aids=len(genes), protein_query_aids=len(protein),
                  entrez_alltarget_aids=len(links["gene_pcassay_alltarget_list"]), union_aids=len(aids),
                  category_assays=dict(Counter(frame.category)), compound_rows=len(rows),
                  unique_cids=rows.cid.nunique(), distinct_parent_connectivity=rows.parent_connectivity.nunique(),
                  row_dispositions=dict(Counter(rows.disposition)),
                  source_scope="Human GeneID 6536, UniProt P48067 and NCBI Entrez gene all-target links. Unindexed experiments and different target annotations can be missed.",
                  assay_scope="RNA interference screens perturb genes. The 89 remaining tables are deposited compound results, including non-uptake assays.",
                  overlap_scope="A shared parent is a connectivity match with a target-linked or previously curated off-target ChEMBL 37 measurement. It does not establish that two experiments are identical.",
                  patent_handling="The 161 rows of AID 1802124 are reconciled in the US9233953B2 patent analysis. PubChem outcome labels and rounded values are not used as a second training cohort.",
                  membrane_assay="AID 1794809 is also represented by ChEMBL AID 1912474. The two rows concern glycine as substrate and a single-concentration ALX-5407 result.",
                  independent_nonpatent_uptake_training_rows=len(additions), ssr103800_primary=SSR_PRIMARY)
    (HERE / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(f"Reconciled {len(aids)} AIDs and {len(rows)} compound rows; {len(additions)} separate literature uptake labels.")


if __name__ == "__main__":
    run()
