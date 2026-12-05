"""Prepare the three fixed ADMET finalists for the same 8WFJ GNINA protocol."""

import csv
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from docking_8wfj_expanded.prepare_inputs import prepare, sha, write_bytes
from prepare_ligands import SEED

DECISIONS = EXP / "selection_audit/finalist_decisions.csv"
FINALISTS = EXP / "selection_audit/admet_finalists.csv"
PREP_PROTOCOL = EXP / "week3_docking/panels/manifest.json"
EXPECTED_IDS = ["CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903"]


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    protocol = json.loads(PREP_PROTOCOL.read_text(encoding="utf-8"))
    if rdBase.rdkitVersion != protocol["rdkit_version"]:
        raise ValueError(f"Archived conformers require RDKit {protocol['rdkit_version']}")
    finalists = sorted(read_rows(DECISIONS), key=lambda r: int(r["panel_rank"]))
    if ([r["molecule_id"] for r in finalists] != EXPECTED_IDS
            or [int(r["panel_rank"]) for r in finalists] != [1, 2, 3]
            or any(r["scenario"] != "fixed" for r in finalists)):
        raise ValueError("Unexpected fixed ADMET finalist identity, ordering or scenario")
    independent = {r["molecule_id"]: r for r in read_rows(FINALISTS)}
    if set(independent) != set(EXPECTED_IDS):
        raise ValueError("The two ADMET finalist tables disagree")
    for row in finalists:
        other = independent[row["molecule_id"]]
        if any(row[k] != other[k] for k in ("qualified_rank", "smiles", "scaffold")):
            raise ValueError(f"Archived structure or qualified rank differs for {row['molecule_id']}")

    inputs = HERE / "inputs"
    inputs.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp)
        records = []
        for row in finalists:
            data = dict(row, panel_position=row["panel_rank"], newly_represented_at_0_50="")
            record = prepare(data, inputs_dir=stage)
            parent = Chem.MolFromSmiles(row["smiles"])
            with (stage / (record["molecule_id"] + ".sdf")).open("rb") as stream:
                result, = Chem.ForwardSDMolSupplier(stream, removeHs=True)
            if (Chem.MolToSmiles(parent, isomericSmiles=True) != Chem.MolToSmiles(result, isomericSmiles=True)
                    or record["unspecified_stereo_count"] or record["geometry_method"] != "archived_protocol"):
                raise ValueError(f"Expected exact source isomer and primary conformer for {row['molecule_id']}")
            records.append(record)
        with io.StringIO(newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
            (stage / "candidates.csv").write_bytes(stream.getvalue().encode("utf-8"))
        selection = {
            "n_total": 3, "n_new": 3, "n_ready": 3, "n_previous": 0,
            "panel_positions": "Fixed ADMET finalist rank (not a GNINA ranking)",
            "candidate_csv_sha256": sha(stage / "candidates.csv"),
            "source_decisions": "../selection_audit/finalist_decisions.csv",
            "source_decisions_sha256": sha(DECISIONS),
            "finalists_sha256": sha(FINALISTS), "source_protocol_sha256": sha(PREP_PROTOCOL),
            "rdkit_version": rdBase.rdkitVersion, "seed": SEED, "geometry": protocol["geometry"],
            "geometry_methods": {"archived_protocol": 3}, "preparation_failures": [],
        }
        (stage / "selection.json").write_bytes((json.dumps(selection, indent=2) + "\n").encode("utf-8"))
        outputs = [(stage / (mid + ".sdf"), inputs / (mid + ".sdf")) for mid in EXPECTED_IDS]
        outputs.extend((stage / name, HERE / name) for name in ("candidates.csv", "selection.json"))
        # Detect an existing run or conflicting inputs before publishing anything.
        if any(dst.is_file() and src.read_bytes() != dst.read_bytes() for src, dst in outputs):
            raise ValueError("Existing prepared inputs differ; review the existing run")
        if {p.stem for p in inputs.glob("*.sdf")} - set(EXPECTED_IDS):
            raise ValueError("Unexpected ligand file in the finalist input directory")
        for src, dst in outputs:
            write_bytes(dst, src.read_bytes())
            if sha(src) != sha(dst):
                raise ValueError(f"Published input differs: {dst.name}")
    print("Verified fixed ADMET finalists:", ", ".join(EXPECTED_IDS), flush=True)


if __name__ == "__main__":
    main()
