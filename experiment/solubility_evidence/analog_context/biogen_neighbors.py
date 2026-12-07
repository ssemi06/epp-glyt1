"""Compare the same eight query structures with the eligible Biogen assay parents."""
import argparse

from rdkit import Chem, DataStructs

from analyze import EVIDENCE, HERE, MORGAN, as_csv, csv_rows


def compare():
    queries = csv_rows(EVIDENCE / "evidence.csv")
    library = sorted(csv_rows(EVIDENCE / "external_gate/parents.csv"), key=lambda row: row["parent_connectivity"])
    keys = [r["parent_connectivity"] for r in library]
    if len(keys) != 2157 or len(set(keys)) != len(keys) or len({r["molecule_id"] for r in queries}) != 8:
        raise ValueError("Unexpected Biogen benchmark parents or query set")
    fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(k)) for k in keys]
    results = []
    for query in queries:
        key = query["parent_connectivity"]
        fp = MORGAN.GetFingerprint(Chem.MolFromSmiles(key))
        scores = DataStructs.BulkTanimotoSimilarity(fp, fps)
        best = max(scores)
        closest = library[scores.index(best)]  # First in lexical connectivity order if tied.
        results.append({"molecule_id": query["molecule_id"], "group": query["group"],
                        "source_parents": len(keys), "exact_parent_matches": int(key in keys),
                        "tc_ge_0_50": sum(s >= 0.50 for s in scores), "tc_ge_0_70": sum(s >= 0.70 for s in scores),
                        "best_tc": best, "tied_best_parents": scores.count(best),
                        "best_source_ids": closest["source_ids"], "source_parent": closest["parent_connectivity"],
                        "source_measured_logS_mol_L": closest["measured_logS_mol_L"]})
    return as_csv(results).encode("utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "biogen_neighbors.csv"
    contents = compare()
    if args.check:
        if path.read_bytes() != contents:
            raise ValueError("Archived Biogen neighbour table differs")
    else:
        path.write_bytes(contents)
    print(path.name)
