"""Extract the frozen twofold RF band and prepare independent 3D ligand inputs."""

import hashlib
import io
import json
import math
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
WEEK3 = EXP / "week3_docking"
sys.path.insert(0, str(WEEK3))
from prepare_ligands import ligand_from_smiles, stereo_details


def main():
    prior = WEEK3 / "panels"
    version = json.loads((prior / "manifest.json").read_text(encoding="utf-8"))["rdkit_version"]
    if rdBase.rdkitVersion != version:
        raise ValueError(f"Reproducing the archived ligand geometry requires RDKit {version}")
    band = json.loads((EXP / "week1_diversity/summary.json").read_text(encoding="utf-8"))["primary_band"]
    all_rows = pd.read_csv(EXP / "full_library/selection/qualified.csv.gz",
                           converters={"predicted_pIC50": float})
    cutoff = all_rows.predicted_pIC50.max() - math.log10(band["max_predicted_ic50_fold"])
    if cutoff != band["rf_pic50_floor"]:
        raise ValueError("The calculated cutoff differs from the archived Week 1 band")
    subset = all_rows.loc[all_rows.predicted_pIC50 >= cutoff].sort_values("qualified_rank")
    if (not subset.molecule_id.is_unique or len(subset) != band["eligible_parents"]
            or subset.scaffold.nunique() != band["eligible_scaffolds"]):
        raise ValueError("Selected candidates or scaffolds disagree with the archive")

    previous = pd.read_csv(prior / "panel.csv").query("role == 'candidate'").set_index("molecule_id")
    inputs = HERE / "inputs"
    inputs.mkdir(exist_ok=True)
    records = []
    for row in subset.itertuples():
        mid = row.molecule_id
        source = Chem.MolFromSmiles(row.smiles)
        sdf = inputs / f"{mid}.sdf"
        if mid in previous.index:
            archived = previous.loc[mid]
            if archived.smiles != row.smiles:
                raise ValueError(f"Week 3 parent SMILES do not match for {mid}")
            content = (WEEK3 / archived.sdf_file).read_bytes()
            if hashlib.sha256(content).hexdigest() != archived.sdf_sha256:
                raise ValueError(f"Week 3 ligand checksum mismatch for {mid}")
            provenance = "week3_archived"
            positions = archived.week1_positions
        else:
            mol = ligand_from_smiles(row.smiles, mid)
            with io.StringIO() as handle:
                with Chem.SDWriter(handle) as writer:
                    writer.write(mol)
                content = handle.getvalue().encode("ascii")
            provenance = "generated"
            positions = ""
        sdf_mols = list(Chem.ForwardSDMolSupplier(io.BytesIO(content), removeHs=True))
        if (len(sdf_mols) != 1 or sdf_mols[0] is None or not sdf_mols[0].GetConformer().Is3D()
                or sdf_mols[0].GetProp("_Name") != mid or sdf_mols[0].GetNumAtoms() != source.GetNumAtoms()
                or Chem.GetFormalCharge(sdf_mols[0]) != Chem.GetFormalCharge(source)
                or not sdf_mols[0].HasSubstructMatch(source, useChirality=True)):
            raise ValueError(f"3D ligand did not preserve the source structure for {mid}")
        if not sdf.exists() or sdf.read_bytes() != content:
            tmp = sdf.with_suffix(".tmp")
            tmp.write_bytes(content)
            tmp.replace(sdf)
        records.append({
            "molecule_id": mid, "qualified_rank": row.qualified_rank, "rf_pic50": row.predicted_pIC50,
            "smiles": row.smiles, "scaffold": row.scaffold, "week1_positions": positions,
            "formal_charge": Chem.GetFormalCharge(source),
            "unspecified_stereo_count": len(stereo_details(source)), "input_source": provenance,
            "sdf_file": f"inputs/{mid}.sdf", "sdf_sha256": hashlib.sha256(content).hexdigest(),
        })
    result = pd.DataFrame(records)
    result.to_csv(HERE / "candidates.tmp", index=False)
    (HERE / "candidates.tmp").replace(HERE / "candidates.csv")
    print(f"{len(result)} ligands, {result.scaffold.nunique()} scaffolds, "
          f"{result.input_source.eq('week3_archived').sum()} archived inputs; RDKit {rdBase.rdkitVersion}")


if __name__ == "__main__":
    main()
