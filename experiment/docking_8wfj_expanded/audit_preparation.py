"""Audit the sole failed geometry and recalculate coverage for the actual prepared panel."""

import csv
import gzip
import json
from pathlib import Path

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem, rdFingerprintGenerator

HERE = Path(__file__).resolve().parent
DESIGN = HERE.parent / "docking_selection_design"
MID = "CHEMBL195"
INCHIKEY = "RKUNBYITZUJHSG-UIDSBSESSA-N"


def trials(smiles):
    records = []
    for seed, random_start in ((42, False), (1, True), (20261122, False)):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        options = AllChem.ETKDGv3()
        options.randomSeed = seed
        options.numThreads = 1
        options.useRandomCoords = random_start
        options.maxIterations = 250
        options.trackFailures = True
        code = AllChem.EmbedMolecule(mol, options)
        counts = options.GetFailureCounts()
        records.append({"seed": seed, "random_start": random_start, "max_iterations": 250,
                        "embed_status": code, "counts": {key: counts[int(value)] for key, value in
                            AllChem.EmbedFailureCauses.names.items() if counts[int(value)]}})
    return records


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def actual_coverage(panel):
    available = [row for row in panel if row["molecule_id"] != MID]
    selected = {r["molecule_id"] for r in available}
    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    def fp(smiles):
        return fpgen.GetFingerprint(Chem.MolFromSmiles(smiles))
    available_fps = [fp(r["smiles"]) for r in available]
    with gzip.open(DESIGN / "pool_decisions.csv.gz", "rt", encoding="utf-8", newline="") as f:
        full = list(csv.DictReader(f))
    with gzip.open(HERE.parent / "full_library/selection/qualified.csv.gz", "rt", encoding="utf-8", newline="") as f:
        smiles = {r["molecule_id"]: r["smiles"] for r in csv.DictReader(f)}
    previous_covered = sum(float(r["nearest_tanimoto"]) >= 0.50 for r in full)
    covered = 0
    for row in full:
        if row["molecule_id"] in selected:
            continue
        similarity = float(row["nearest_tanimoto"])
        if row["nearest_panel_id"] == MID:
            similarity = max(DataStructs.BulkTanimotoSimilarity(fp(smiles[row["molecule_id"]]), available_fps))
        covered += similarity >= 0.50
    remaining = len(full) - len(available)
    if len(full) != 24962 or len(available) != 578 or previous_covered != 12776:
        raise ValueError("Reference panel or previous coverage has changed")
    return {"prepared_total_including_previous": len(available), "scaffolds": len({r["scaffold"] for r in available}),
            "undocked_outside_prepared_panel": remaining, "covered_outside_prepared_panel": covered,
            "coverage_pct_outside_prepared_panel": 100.0 * covered / remaining,
            "threshold_tanimoto": 0.50, "planned_579_coverage_pct_outside_panel": 100 * 12197 / 24383}


def main():
    selection = json.loads((HERE / "selection.json").read_text(encoding="utf-8"))
    panel = csv_rows(DESIGN / "recommended_panel.csv")
    ready = csv_rows(HERE / "candidates.csv")
    gaps = [f["molecule_id"] for f in selection["preparation_failures"]]
    if (gaps != [MID] or rdBase.rdkitVersion != selection["rdkit_version"]
            or {r["molecule_id"] for r in panel if r["docking_status"] == "proposed_new"}
                - {r["molecule_id"] for r in ready} != {MID}):
        raise ValueError("Preparation audit applies only to the documented CHEMBL195 geometry failure")
    row, = [r for r in panel if r["molecule_id"] == MID]
    smiles = row["smiles"]
    parent = Chem.MolFromSmiles(smiles)
    if Chem.MolToInchiKey(parent) != INCHIKEY:
        raise ValueError("The selected structure differs from the reviewed compound")
    original = trials(smiles)
    # This changes the second specified bridge center solely to diagnose the cause.
    comparator = smiles.replace("CC[C@@H]1", "CC[C@H]1")
    if Chem.MolToInchiKey(Chem.MolFromSmiles(comparator)) == INCHIKEY:
        raise ValueError("Diagnostic comparator must be a different stereoisomer")
    diagnostic = trials(comparator)
    if any(r["embed_status"] >= 0 for r in original) or any(r["embed_status"] != 0 for r in diagnostic):
        raise ValueError("Embedding outcomes changed; review experimental eligibility")
    record = {
        "final": True, "unavailable_ids": [MID], "n_requested_new": 512, "n_prepared_new": len(ready),
        "rdkit_version": rdBase.rdkitVersion, "input_smiles": smiles, "source_inchikey": INCHIKEY,
        "stereocenters_zero_based": Chem.FindMolChiralCenters(parent, includeUnassigned=True, includeCIP=True),
        "reason": "The unchanged source's two specified bridge stereocenters could not be embedded. Both archived-seed initializations and three additional diagnostic ETKDGv3 trials failed. Altering one specified center produced a distinct stereoisomer that embedded in all three tests and was excluded.",
        "original_diagnostics": original, "bridge_stereoinversion_diagnostic_only": diagnostic,
        "source_urls": {"chembl": "https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL195.json",
                        "pubchem": "https://pubchem.ncbi.nlm.nih.gov/compound/6321299",
                        "pubchem_3d": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/6321299/SDF?record_type=3d"},
        "source_check": "Exact canonical ChEMBL structure and PubChem CID 6321299 match the archived InChIKey. PubChem returned HTTP 404 for the exact CID's 3D record on 2026-12-04.",
        "coverage_of_prepared_panel": actual_coverage(panel),
    }
    path = HERE / "preparation_resolution.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)
    print(json.dumps(record["coverage_of_prepared_panel"]), flush=True)


if __name__ == "__main__":
    main()
