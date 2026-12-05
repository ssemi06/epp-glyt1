"""Prepare the approved CHEMBL1160156 follow-up without modifying the original 511 inputs."""

import csv
import gzip
import io
import json
from pathlib import Path
import sys

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
PRIMARY = HERE.parent
EXP = PRIMARY.parent
sys.path.insert(0, str(PRIMARY))
from prepare_inputs import prepare, read_rows, sha, write_bytes


def main():
    proposal_path = PRIMARY / "backup_proposal.json"
    resolution_path = PRIMARY / "preparation_resolution.json"
    proposal = json.loads(proposal_path.read_text(encoding="utf-8"))
    resolution = json.loads(resolution_path.read_text(encoding="utf-8"))
    original = json.loads((PRIMARY / "selection.json").read_text(encoding="utf-8"))
    panel = read_rows(EXP / "docking_selection_design/recommended_panel.csv")
    original_ids = {r["molecule_id"] for r in panel}
    mid, unavailable = proposal["backup_id"], proposal["unusable_id"]
    if (mid != "CHEMBL1160156" or unavailable != "CHEMBL195" or mid in original_ids
            or resolution["unavailable_ids"] != [unavailable] or not resolution["final"]
            or len(original_ids) != 579 or original["n_ready"] != 511
            or sha(PRIMARY / "candidates.csv") != original["candidate_csv_sha256"]
            or rdBase.rdkitVersion != original["rdkit_version"] or rdBase.rdkitVersion != proposal["rdkit"]):
        raise ValueError("Replacement or archived cohort differs from the reviewed selection")
    missing, = [r for r in panel if r["molecule_id"] == unavailable]
    library = EXP / "full_library/selection/qualified.csv.gz"
    with gzip.open(library, "rt", encoding="utf-8", newline="") as stream:
        source, = [r for r in csv.DictReader(stream) if r["molecule_id"] == mid]
    if (source["scaffold"] != missing["scaffold"] or source["scaffold"] != proposal["scaffold"]
            or source["smiles"] != proposal["smiles"] or int(source["qualified_rank"]) != proposal["qualified_rank"]
            or float(source["predicted_pIC50"]) != proposal["rf_pic50"]):
        raise ValueError("Replacement does not match the frozen library, scaffold or model prediction")
    inputs = HERE / "inputs"
    inputs.mkdir(exist_ok=True)
    row = dict(source, panel_position=missing["panel_position"], newly_represented_at_0_50=proposal["newly_covered_parents"])
    item = prepare(row, inputs_dir=inputs)
    if item["geometry_method"] != "archived_protocol" or {p.stem for p in inputs.glob("*.sdf")} != {mid}:
        raise ValueError("Expected exactly one replacement prepared by the original geometry protocol")
    candidates = HERE / "candidates.csv"
    with io.StringIO(newline="") as buf:
        writer = csv.DictWriter(buf, fieldnames=list(item), lineterminator="\n")
        writer.writeheader()
        writer.writerow(item)
        write_bytes(candidates, buf.getvalue().encode("utf-8"))
    raw_ids = original_ids | {mid}
    coverage = proposal["proposed_panel"]
    selected_ids = raw_ids - {unavailable}
    if (len(raw_ids) != 580 or len(selected_ids) != 579 or coverage["scaffolds"] != 536
            or 2 * coverage["covered_unselected"] < coverage["unselected"]):
        raise ValueError("The replacement must restore the approved panel size, scaffold count and coverage target")
    manifest = {
        "n_new": 1, "n_ready": 1, "n_total": len(selected_ids),
        "n_previous": original["n_previous"], "n_main_ready": original["n_ready"],
        "n_distinct_considered": len(raw_ids), "n_originally_considered": len(original_ids),
        "candidate_csv_sha256": sha(candidates), "main_candidates_sha256": original["candidate_csv_sha256"],
        "recommended_panel_sha256": original["recommended_panel_sha256"],
        "replacement": {"unavailable_id": unavailable, "replacement_id": mid, "panel_position": int(missing["panel_position"]),
                        "assessed_after_retaining": 578, "newly_covered_all_parents": proposal["newly_covered_parents"],
                        "reason": "Highest incremental coverage among eligible prepared replacements for the failed candidate's otherwise absent scaffold."},
        "proposal_file": "../backup_proposal.json", "proposal_sha256": sha(proposal_path),
        "failure_file": "../preparation_resolution.json", "failure_sha256": sha(resolution_path),
        "preparation_failures": [], "rdkit_version": rdBase.rdkitVersion, "seed": original["seed"],
        "geometry": original["geometry"], "geometry_methods": {"archived_protocol": 1},
        "realized_panel_coverage": coverage,
    }
    write_bytes(HERE / "selection.json", (json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
