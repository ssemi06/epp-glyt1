"""Check the 161 PubChem AID 1802124 results against the source patent by ligand and IC50."""
from collections import Counter
from decimal import Decimal
from hashlib import sha256
import json

import pandas as pd

from curate import HERE, RAW, standardize_smiles


def run():
    examples_file = HERE.parent / "patents/bi_examples.csv"
    pubchem_file = RAW / "data_1802124.csv.gz"
    bi = pd.read_csv(examples_file, dtype=str, keep_default_na=False)
    pc = pd.read_csv(pubchem_file, dtype=str, keep_default_na=False)
    units = pc.loc[pc.PUBCHEM_RESULT_TAG == "RESULT_UNIT"].iloc[0]
    if (units["IC50"], units["PubChem Standard Value"]) != ("NANOMOLAR", "MICROMOLAR"):
        raise ValueError("PubChem concentration unit changed")
    pc = pc.loc[pc.PUBCHEM_RESULT_TAG.str.isdigit()].copy()
    pc["nm"] = pc.IC50.map(Decimal)
    bi["nm"] = bi.uptake_ic50_nM.map(Decimal)
    if (set(pc["Standard Type"]) != {"IC50"} or set(pc["Target Accession(s)"]) != {"P48067"}
            or not (pc["PubChem Standard Value"].map(Decimal) * 1000 == pc.nm).all()):
        raise ValueError("Endpoint, unit conversion, or target disagrees")
    if Counter(zip(bi.bindingdb_id, bi.nm)) != Counter(zip(pc.Ligand, pc.nm)):
        raise ValueError("The two sources report different multisets of ligand–IC50 observations")
    # The repeated ligand has distinct concentrations, so this key uniquely identifies each example.
    df = bi.merge(pc, left_on=["bindingdb_id", "nm"], right_on=["Ligand", "nm"], validate="one_to_one")
    ledger = pd.DataFrame(dict(example=df.example.astype(int), bindingdb_id=df.Ligand,
                               pubchem_result_tag=df.PUBCHEM_RESULT_TAG, sid=df.PUBCHEM_SID, cid=df.PUBCHEM_CID,
                               patent_IC50_nM=df.uptake_ic50_nM, pubchem_IC50_nM=df.IC50,
                               pubchem_standard_uM=df["PubChem Standard Value"], bindingdb_display_nM=df.bindingdb_display_nM,
                               exact_display_match=df.bindingdb_display_nM.map(Decimal) == df.nm,
                               patent_low_solubility=df.low_solubility_flag == "True",
                               bindingdb_relative_stereo_flag=df.source_smiles.str.contains("|r|", regex=False),
                               pubchem_relative_stereo_flag=df.PUBCHEM_EXT_DATASOURCE_SMILES.str.contains("|r|", regex=False),
                               conventional_isomeric_parent_match=(df.source_smiles.map(standardize_smiles) ==
                                                                  df.PUBCHEM_EXT_DATASOURCE_SMILES.map(standardize_smiles))))
    if (not ledger.conventional_isomeric_parent_match.all() or not ledger.example.is_unique
            or set(ledger.example) != set(range(1, 162))):
        raise ValueError("Review source structure identity or matched examples")
    ledger.sort_values("example").to_csv(HERE / "bi_mirror_examples.csv", index=False)
    repeated = ledger[ledger.duplicated("bindingdb_id", keep=False)]
    summary = {
        "pubchem_aid": 1802124, "exact_ligand_and_native_nM_multiset_matches": len(ledger),
        "unique_bindingdb_ids": ledger.bindingdb_id.nunique(), "unique_pubchem_cids": ledger.cid.nunique(),
        "exact_uM_to_nM_checks": len(ledger), "exact_bindingdb_display_matches": int(ledger.exact_display_match.sum()),
        "display_rounded_examples": ledger.loc[~ledger.exact_display_match, "example"].tolist(),
        "primary_low_solubility_examples": ledger.loc[ledger.patent_low_solubility, "example"].tolist(),
        "same_id_multiple_rows": {k: g.example.to_list() for k, g in repeated.groupby("bindingdb_id")},
        "standardized_conventional_isomeric_parent_matches": int(ledger.conventional_isomeric_parent_match.sum()),
        "bindingdb_source_rows_with_relative_stereo_flag": int(ledger.bindingdb_relative_stereo_flag.sum()),
        "pubchem_source_rows_with_relative_stereo_flag": int(ledger.pubchem_relative_stereo_flag.sum()),
        "interpretation": "Each PubChem row mirrors one patent value. PubChem omits the two low-solubility qualifiers. Conventional isomeric SMILES agree after normalization; 24 BindingDB CXSMILES additionally flag relative stereochemistry.",
        "input_hashes": {p.name: sha256(p.read_bytes()).hexdigest() for p in (examples_file, pubchem_file)},
        "sources": ["https://patents.google.com/patent/US9233953B2/en#TABLE-US-00003",
                    "https://patents.google.com/patent/WO2015055698A1/en",
                    "https://www.bindingdb.org/rwd/jsp/dbsearch/PrimarySearch_ki.jsp?entryid=7549&tag=entry",
                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1802124/CSV",
                    "https://docs.chemaxon.com/latest/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.html"],
    }
    (HERE / "bi_mirror_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(f"Matched {len(ledger)} examples across {ledger.bindingdb_id.nunique()} ligand IDs")


if __name__ == "__main__":
    run()
