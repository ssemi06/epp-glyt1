"""Prepare the user-supplied 40-molecule disagreement panel for the archived 8WFJ run."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
RUN = HERE / "run"
sys.path.insert(0, str(EXP))
from docking_8wfj_rank_sensitivity.prepare_inputs import (
    GEOMETRY, PARENTS, PROTOCOL, RECEPTOR, SEED, check_structure, prepare, read_json,
    read_rows, selected_parents, sha, stereo_elements, write_bytes, write_csv,
)

SOURCE = HERE / "candidates.csv"
SELECTION = HERE / "selection.json"
SOURCE_HASH = "f216a6381b3a367b4cf81453cb57646d7baba611136d69927aebe289f18d307a"
SELECTION_HASH = "2ec1460f9ca8b0d47d9dd1eb9fb2e6bb6c7f2c81494a47cc34d2b20033879db1"


def verified_stereo(smiles, sdf):
    if sdf.name != "CHEMBL3781070.sdf":
        return check_structure(smiles, sdf)
    # RDKit leaves the source's terminal guanidine C=NH unspecified even after 3D assignment.
    parent = Chem.MolFromSmiles(smiles)
    with sdf.open("rb") as stream:
        actual, = Chem.ForwardSDMolSupplier(stream, removeHs=True)
    Chem.AssignStereochemistryFrom3D(actual, replaceExistingTags=True)
    source, realized = stereo_elements(parent), stereo_elements(actual)
    if (not actual.GetConformer().Is3D() or Chem.MolToSmiles(parent) != Chem.MolToSmiles(actual)
            or not actual.HasSubstructMatch(parent, useChirality=True)
            or Chem.GetFormalCharge(parent) != Chem.GetFormalCharge(actual)
            or source != realized or set(source) != {"Bond_Double:24"} or source["Bond_Double:24"]["specified"]):
        raise ValueError("Terminal imine or parent stereochemistry changed for CHEMBL3781070")
    return {"source_smiles": smiles, "realized_isomeric_smiles": Chem.MolToSmiles(actual),
            "formal_charge": Chem.GetFormalCharge(parent), "source_elements": source,
            "realized_elements": realized, "note": "Terminal C=NH has no RDKit E/Z assignment in either representation."}


def main():
    protocol, geometry = read_json(PROTOCOL), read_json(GEOMETRY)
    if (sha(SOURCE) != SOURCE_HASH or sha(SELECTION) != SELECTION_HASH
            or rdBase.rdkitVersion != geometry["rdkit_version"] or sha(RECEPTOR) != protocol["receptor_sha256"]):
        raise ValueError("Frozen source panel, selection policy, version or receptor changed.")
    rows = read_rows(SOURCE)
    ids = {r["molecule_id"] for r in rows}
    if len(rows) != len(ids) or len(ids) != read_json(SELECTION)["selected"] or len({r["scaffold"] for r in rows}) != len(ids):
        raise ValueError("Duplicate or missing candidate ID or scaffold in frozen CSV.")
    parents = selected_parents(PARENTS, ids)
    prior_sources = [EXP / "docking_8wfj_expanded/ranking.csv", EXP / "docking_8wfj_rank_sensitivity/candidate_scores.csv"]
    prior = {r["molecule_id"] for path in prior_sources for r in read_rows(path)}
    controls_file = EXP / "docking_8wfj/gnina_runs.json"
    controls = {r["id"] for r in read_json(controls_file)["jobs"]}
    if len(prior) != 589 or ids.intersection(prior | controls):
        raise ValueError("An input overlaps an archived 8WFJ candidate or functional control.")
    inputs = RUN / "inputs"
    inputs.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=RUN) as tmp:
        stage = Path(tmp)
        def make(item):
            position, row = item
            mid = row["molecule_id"]
            parent = parents[mid]
            if (parent["smiles"] != row["smiles"] or parent["scaffold"] != row["scaffold"]
                    or abs(float(parent["predicted_pIC50"]) - float(row["RF"])) > 1e-6):
                raise ValueError(f"Candidate disagrees with archived parent for {mid}")
            record = prepare(dict(parent, panel_position=position, newly_represented_at_0_50=""), inputs_dir=stage)
            stereo = verified_stereo(row["smiles"], stage / f"{mid}.sdf")
            return record, stereo
        with ThreadPoolExecutor(max_workers=4) as executor:
            results = list(executor.map(make, enumerate(rows, 1)))
        candidates = [r for r, _ in results]
        write_csv(stage / "candidates.csv", candidates)
        sources = [SOURCE, SELECTION, PARENTS, PROTOCOL, RECEPTOR, GEOMETRY, controls_file, *prior_sources]
        manifest = {
            "n_total": len(rows), "n_new": len(rows), "n_ready": len(candidates), "n_previous": 0,
            "n_prior_candidates_checked": len(prior), "n_prior_functional_controls_checked": len(controls),
            "new_scaffolds_in_panel": len({r["scaffold"] for r in candidates}),
            "candidate_csv_sha256": sha(stage / "candidates.csv"), "source_csv_sha256": SOURCE_HASH,
            "source_sha256": {f.relative_to(EXP.parent).as_posix(): sha(f) for f in sources},
            "receptor": "8WFJ", "receptor_sha256": protocol["receptor_sha256"], "engine": protocol["release"],
            "engine_sha256": protocol["binary_sha256"], "flags": protocol["flags"], "thread_env": protocol["thread_env"],
            "rdkit_version": rdBase.rdkitVersion, "seed": SEED, "geometry": geometry["geometry"],
            "geometry_methods": dict(Counter(r["geometry_method"] for r in candidates)),
            "panel_positions": "Order in the frozen input CSV.", "preparation_failures": [],
            "stereo_index": "Zero-based heavy-atom/bond index. Coordinate assignments describe one seeded geometry only.",
            "stereochemistry": {r["molecule_id"]: s for r, s in results}}
        (stage / "selection.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
        files = [(stage / f"{mid}.sdf", inputs / f"{mid}.sdf") for mid in ids]
        files.extend((stage / name, RUN / name) for name in ("candidates.csv", "selection.json"))
        if {f.stem for f in inputs.glob("*.sdf")} - ids or any(
                dst.exists() and sha(src) != sha(dst) for src, dst in files):
            raise ValueError("Prepared output conflicts with an existing input.")
        for src, dst in files:
            write_bytes(dst, src.read_bytes())
    print(f"{len(candidates)} verified new 8WFJ inputs; hash {manifest['candidate_csv_sha256']}")


if __name__ == "__main__":
    main()
