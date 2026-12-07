"""Check for existing pH 6.8 measurements on the exact additional ChEMBL parents."""
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent


def main():
    cohort = pd.read_csv(HERE / "cohort.csv.gz", usecols=["molecule_id", "smiles", "esol_logS", "parent_connectivity"])
    observed = pd.read_csv(HERE.parent / "external_gate/parents.csv",
                           usecols=["parent_connectivity", "source_ids", "model_smiles", "measured_logS_mol_L"])
    hits = cohort.merge(observed, on="parent_connectivity", validate="one_to_one")
    status = pd.read_csv(HERE / "ranking_decisions.csv.gz", usecols=["molecule_id", "Solubility_AqSolDB",
                         "passes_five", "alternative_status", "alternative_rank"])
    cases = hits.merge(status, on="molecule_id", validate="one_to_one")
    if len(cases) != len(hits):
        raise ValueError("No screening result for a matching parent")
    cases["same_isomeric_smiles"] = [Chem.MolToSmiles(Chem.MolFromSmiles(a)) == Chem.MolToSmiles(Chem.MolFromSmiles(b))
                                      for a,b in zip(cases.smiles, cases.model_smiles)]
    cases["reported_value_scope"] = cases.same_isomeric_smiles.map(
        {True: "same_standardized_isomer", False: "Biogen_structure_only_stereo_differs"})
    cases["biogen_reported_uM"] = 10 ** (cases.measured_logS_mol_L + 6)
    cases["biogen_reported_at_least_10uM"] = cases.measured_logS_mol_L.ge(-5)
    cases["admet_predicted_at_least_10uM"] = cases.Solubility_AqSolDB.ge(-5)
    cases.sort_values("molecule_id").to_csv(HERE / "biogen_matches.csv", index=False)
    print(f"{len(cases)} matching parents in {len(cohort):,} additional molecules and {len(observed):,} Biogen parents")


if __name__ == "__main__":
    main()
