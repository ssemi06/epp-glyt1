"""Freeze four baseline ranking lists and prepare their previously unscored 8WFJ ligands."""

import csv
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from docking_8wfj_expanded.prepare_inputs import prepare, read_rows, sha, write_bytes
from prepare_ligands import SEED

AUDIT = EXP / "selection_audit"
RANKINGS = AUDIT / "priority_sensitivity.csv"
MODELS = AUDIT / "whole_library_model_comparison/parents.csv.gz"
PARENTS = EXP / "full_library/selection/qualified.csv.gz"
GEOMETRY = EXP / "week3_docking/panels/manifest.json"
PROTOCOL = EXP / "docking_8wfj/protocol.json"
RECEPTOR = EXP / "docking_validation_followup/second_structure/receptor.pdb"
EXPECTED = {"CHEMBL151463", "CHEMBL2356493", "CHEMBL4520803", "CHEMBL4545680",
            "CHEMBL4558027", "CHEMBL4991028", "CHEMBL86546"}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def selected_parents(path, ids):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["molecule_id"] in ids]
    by_id = {r["molecule_id"]: r for r in rows}
    if set(by_id) != ids or len(rows) != len(by_id):
        raise ValueError(f"Missing or duplicated source IDs in {path}")
    return by_id


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prior_8wfj_sources():
    found = {}
    files = []
    for name, score_table, key, status, size in (
        ("docking_8wfj_expanded", "ranking.csv", "ranking_sha256", "complete_with_replacement", 579),
        ("docking_8wfj_admet_finalists", "candidate_scores.csv", "candidate_scores_sha256", "complete", 3),
    ):
        summary_path, scores = EXP / name / "summary.json", EXP / name / score_table
        summary = read_json(summary_path)
        rows = read_rows(scores)
        mids = {row["molecule_id"] for row in rows}
        if (summary["receptor"] != "8WFJ" or summary["status"] != status or summary[key] != sha(scores)
                or len(rows) != len(mids) or len(rows) != size or summary["ligands"] != size
                or mids.intersection(found)):
            raise ValueError(f"Invalid completed 8WFJ cohort: {name}")
        found.update(dict.fromkeys(mids, name))
        files.extend([summary_path, scores])
    return found, files


def stereo_elements(mol):
    rdCIPLabeler.AssignCIPLabels(mol)
    result = {}
    for item in Chem.FindPotentialStereo(mol):
        kind = str(item.type)
        element = (mol.GetAtomWithIdx(item.centeredOn) if kind == "Atom_Tetrahedral"
                   else mol.GetBondWithIdx(item.centeredOn))
        result[f"{kind}:{item.centeredOn}"] = {
            "specified": item.specified == Chem.StereoSpecified.Specified, "descriptor": str(item.descriptor),
            "CIP": element.GetProp("_CIPCode") if element.HasProp("_CIPCode") else None,
        }
    return result


def check_structure(source_smiles, sdf):
    parent = Chem.MolFromSmiles(source_smiles)
    with sdf.open("rb") as stream:
        mol, = Chem.ForwardSDMolSupplier(stream, removeHs=True)
    if mol is None or not mol.GetConformer().Is3D():
        raise ValueError(f"Missing 3D conformer: {sdf.name}")
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    def atoms(m):
        return [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge()) for a in m.GetAtoms()]
    def bonds(m):
        return sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                       b.GetBondTypeAsDouble()) for b in m.GetBonds())
    if (atoms(parent) != atoms(mol) or bonds(parent) != bonds(mol)
            or Chem.MolToSmiles(parent, isomericSmiles=False) != Chem.MolToSmiles(mol, isomericSmiles=False)
            or not mol.HasSubstructMatch(parent, useChirality=True)):
        raise ValueError(f"Parent connectivity, formal charge or specified stereochemistry changed: {sdf.name}")
    source, realized = stereo_elements(parent), stereo_elements(mol)
    if (source.keys() != realized.keys() or any(not item["specified"] for item in realized.values())
            or any(item != realized[idx] for idx, item in source.items() if item["specified"])):
        raise ValueError(f"Coordinate-derived stereochemistry differs from a specified source element: {sdf.name}")
    return {"source_smiles": source_smiles, "realized_isomeric_smiles": Chem.MolToSmiles(mol),
            "formal_charge": Chem.GetFormalCharge(parent), "source_elements": source, "realized_elements": realized}


def main():
    geometry, protocol = read_json(GEOMETRY), read_json(PROTOCOL)
    if rdBase.rdkitVersion != geometry["rdkit_version"] or sha(RECEPTOR) != protocol["receptor_sha256"]:
        raise ValueError("RDKit version or 8WFJ receptor differs from the archived protocol")
    lists = [r for r in read_rows(RANKINGS) if float(r["min_nearest_train_similarity"]) == 0.30]
    groups = {(r["admet_rule"], r["ranking_model"]) for r in lists}
    if len(lists) != 4 or groups != {(rule, model) for rule in ("fixed", "median") for model in ("RF", "Chemprop")}:
        raise ValueError("Expected the four baseline RF-gated ADMET/ranking combinations")
    mids = {r[f"top{i}"] for r in lists for i in (1, 2, 3)}
    parents, models = selected_parents(PARENTS, mids), selected_parents(MODELS, mids)
    prior, prior_files = prior_8wfj_sources()
    fresh = sorted(mids - prior.keys())
    if set(fresh) != EXPECTED or len(mids) != 10:
        raise ValueError("Baseline finalists or the seven unscored IDs have changed")
    membership = []
    for row in lists:
        gate, model = row["admet_rule"], row["ranking_model"]
        rank_field = f"rank_RF_{model}_" + ("fixed" if gate == "fixed" else "RF_median")
        for rank in (1, 2, 3):
            mid = row[f"top{rank}"]
            parent, comparison = parents[mid], models[mid]
            if (int(comparison[rank_field]) != rank or comparison["smiles"] != parent["smiles"]
                    or comparison["scaffold"] != parent["scaffold"]
                    or abs(float(comparison["RF"]) - float(parent["predicted_pIC50"])) > 1e-6
                    or float(parent["nearest_train_similarity"]) < 0.30):
                raise ValueError(f"Independent model table disagrees with the baseline ranking for {mid}")
            membership.append({"admet_rule": gate, "ranking_model": model, "rank": rank, "molecule_id": mid,
                               "source_cohort": prior.get(mid, HERE.name), "qualified_rank": parent["qualified_rank"],
                               "RF_pIC50": comparison["RF"], "Chemprop_pIC50": comparison["Chemprop"],
                               "nearest_train_similarity": parent["nearest_train_similarity"]})
    inputs = HERE / "inputs"
    inputs.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=HERE) as temp:
        stage = Path(temp)
        candidates, stereo = [], {}
        for position, mid in enumerate(fresh, 1):
            source = dict(parents[mid], panel_position=position, newly_represented_at_0_50="")
            record = prepare(source, inputs_dir=stage)
            if record["geometry_method"] != "archived_protocol":
                raise ValueError(f"Primary archived geometry did not converge: {mid}")
            stereo[mid] = check_structure(source["smiles"], stage / f"{mid}.sdf")
            candidates.append(record)
        write_csv(stage / "membership.csv", membership)
        write_csv(stage / "candidates.csv", candidates)
        files = [RANKINGS, MODELS, PARENTS, GEOMETRY, PROTOCOL, RECEPTOR, *prior_files]
        manifest = {
            "n_total": len(fresh), "n_new": len(fresh), "n_ready": len(candidates), "n_previous": 0,
            "rank_memberships": len(membership), "unique_ranked_ids": len(mids), "reused_prior_8wfj": len(mids)-len(fresh),
            "selection": "RF activity-gated baseline, nearest training Tanimoto >=0.30; four top-three lists by ADMET rule and final ranking model",
            "panel_positions": "Lexicographic ID order for new inputs; per-scenario rank is in membership.csv",
            "candidate_csv_sha256": sha(stage / "candidates.csv"), "membership_csv_sha256": sha(stage / "membership.csv"),
            "source_sha256": {f.relative_to(EXP.parent).as_posix(): sha(f) for f in files},
            "receptor": "8WFJ", "receptor_sha256": protocol["receptor_sha256"], "engine": protocol["release"],
            "engine_sha256": protocol["binary_sha256"], "flags": protocol["flags"], "thread_env": protocol["thread_env"],
            "rdkit_version": rdBase.rdkitVersion, "seed": SEED, "geometry": geometry["geometry"],
            "stereo_index": "Zero-based source heavy-atom or bond index; the realized isomer is for this single conformer only.",
            "stereochemistry": stereo, "geometry_methods": {"archived_protocol": len(fresh)}, "preparation_failures": [],
        }
        (stage / "selection.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
        files = [(stage / f"{mid}.sdf", inputs / f"{mid}.sdf") for mid in fresh]
        files += [(stage / name, HERE / name) for name in ("membership.csv", "candidates.csv", "selection.json")]
        if {p.stem for p in inputs.glob("*.sdf")} - set(fresh) or any(
                dst.exists() and sha(src) != sha(dst) for src, dst in files):
            raise ValueError("Existing cohort files conflict with this preparation")
        for src, dst in files:
            write_bytes(dst, src.read_bytes())
    print(f"Verified {len(membership)} scenario ranks, {len(mids)} distinct IDs, {len(fresh)} new 8WFJ inputs.")


if __name__ == "__main__":
    main()
