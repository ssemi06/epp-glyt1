"""Independently check archived C-2 panel ranks, operating hits and tied rank metrics."""

import csv
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
C1 = EXP / "retrospective_enrichment"

# SQL first selects qualified rows, then uses an independent per-scaffold window rank.
CONDITIONS = {
    "frozen": ("a AND b AND t AND p", "1"),
    "no_activity": ("b AND t AND p", "1"),
    "no_reference": ("a AND t AND p", "1"),
    "no_train_support": ("a AND b AND p", "1"),
    "no_properties": ("a AND b AND t", "1"),
    "no_scaffold": ("a AND b AND t AND p", "1"),
    "no_similarity": ("a AND p", "1"),
    "scaffold_first": ("1", "a AND b AND t AND p"),
    "scaffold_before_properties": ("a AND b AND t", "p"),
    "no_esol": ("a AND b AND t AND without_esol", "1"),
}
ORDER = "rf DESC, nearest DESC, number ASC"


def source_rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle)


def rows():
    for row in source_rows(C1 / "background.csv.gz"):
        yield row["background"], "background", row
    for row in source_rows(C1 / "heldout_replay.csv"):
        if row["observed_active"] == "True":
            for name in ("random", "matched"):
                yield name, row["source"], row


def prepare_db(db):
    ref = next(source_rows(EXP / "screening/reference.csv"))
    rules = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))
    db.execute("""CREATE TABLE pool (panel, source, id, scaffold, rf REAL, nearest REAL, number INTEGER,
                    scope INTEGER, a INTEGER, b INTEGER, t INTEGER, without_esol INTEGER, p INTEGER)""")
    values = []
    for name, source, row in rows():
        rf, nearest = float(row["rf_pic50"]), float(row["nearest_train_similarity"])
        partial = (float(row["mw_da"]) <= rules["max_mw_da"]
                   and rules["min_logP"] <= float(row["logP"]) <= rules["max_logP"]
                   and float(row["tpsa_A2"]) <= rules["max_tpsa_A2"])
        values.append((name, source, row["molecule_id"], row["scaffold"], rf, nearest,
                       int(row["molecule_id"][6:]), row["chemical_scope"] == "in_scope"
                       and row["molecule_id"] != ref["molecule_id"]
                       and row.get("decision", row.get("first_failure")) != "bitopertin_reference",
                       rf >= rules["min_predicted_pIC50"], float(row["bitopertin_similarity"]) <= rules["max_bitopertin_similarity"]
                       and (not rules["require_distinct_bitopertin_scaffold"] or row["scaffold"] != ref["scaffold"]),
                       nearest >= rules["min_nearest_train_similarity"], partial,
                       partial and float(row["esol_logS"]) >= rules["min_esol_logS_mol_L"]))
    db.executemany("INSERT INTO pool VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", values)
    db.commit()


def check_ranking(scores, truth, old):
    # Solve AUROC by counting active/background score pairs, independent of sklearn's threshold curve.
    background = np.sort(scores[~truth])
    positive = scores[truth]
    lo = np.searchsorted(background, positive, side="left")
    hi = np.searchsorted(background, positive, side="right")
    np.testing.assert_allclose(old.AUROC, np.mean((lo + hi) / (2 * len(background))), atol=1e-10)
    # Integrate exponential rank weights and top k only at positive positions within each tied block.
    ordered = np.sort(-scores)
    left = np.searchsorted(ordered, -positive, side="left")
    right = np.searchsorted(ordered, -positive, side="right")
    size = len(scores)
    weights = np.exp(-20 * np.arange(1, size+1) / size)
    cumulative = np.r_[0., weights.cumsum()]
    weighted = ((cumulative[right]-cumulative[left])/(right-left)).sum()
    best = weights[:truth.sum()].sum()
    worst = weights[-truth.sum():].sum()
    np.testing.assert_allclose(old.BEDROC20, (weighted-worst)/(best-worst), atol=1e-9)
    for pct in (1, 5):
        k = (size*pct + 99)//100
        hits = (np.maximum(0, np.minimum(k, right) - left) / (right-left)).sum()
        np.testing.assert_allclose(old[f"rank_EF_{pct}pct"], hits*size/(truth.sum()*k), atol=1e-10)


def main():
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    for base, field in [(EXP, "input_sha256"), (HERE, "output_sha256")]:
        for name, expected in manifest[field].items():
            with (base / name).open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                    raise ValueError(f"Hash mismatch: {name}")
    summary = pd.read_csv(HERE / "summary.csv").set_index(["panel", "variant"])
    ops = pd.read_csv(HERE / "operations.csv")
    esol = pd.read_csv(HERE / "esol_sensitivity.csv")
    operations = pd.concat([ops, esol], ignore_index=True).set_index(["panel", "variant", "budget"])
    tops = pd.read_csv(HERE / "top_three.csv").groupby(["panel", "variant"]).molecule_id.apply(list)
    recorded = pd.read_csv(HERE / "positive_ranks.csv").set_index(["panel", "variant", "molecule_id"]).eligible_rank.sort_index()
    saved_patterns = pd.read_csv(HERE / "gate_patterns.csv").set_index(
        ["panel", "source", "activity", "reference", "train_support", "properties"]).parents
    rescued = {}
    with sqlite3.connect(":memory:") as db:
        prepare_db(db)
        pattern_query = "SELECT panel,source,a,b,t,p,COUNT(*) FROM pool WHERE scope GROUP BY panel,source,a,b,t,p"
        observed_patterns = defaultdict(int, {tuple(row[:-1]): row[-1] for row in db.execute(pattern_query)})
        if any(n != observed_patterns[key] for key, n in saved_patterns.items()):
            raise ValueError("Independent 16-pattern counts disagree")
        for name in ("random", "matched"):
            population = list(db.execute("SELECT id,source,rf FROM pool WHERE panel=? ORDER BY number", (name,)))
            truth = np.asarray([r[1] != "background" for r in population])
            for variant, (before, after) in CONDITIONS.items():
                leader = "1" if variant == "no_scaffold" else "rank_in_scaffold=1"
                sql = f"""WITH competition AS (
                          SELECT *,row_number() OVER (PARTITION BY scaffold ORDER BY {ORDER}) AS rank_in_scaffold
                          FROM pool WHERE panel=? AND scope AND {before})
                          SELECT id,source FROM competition WHERE {leader} AND {after} ORDER BY {ORDER}"""
                selection = list(db.execute(sql, (name,)))
                ranks = {mol: i for i, (mol, _) in enumerate(selection, 1)}
                id3 = [r[0] for r in selection[:3]]
                if variant != "no_esol":
                    if id3 != tops.loc[(name, variant)]:
                        raise ValueError("Independent top-three rank mismatch")
                    s = summary.loc[(name, variant)]
                    if len(ranks) != s.eligible_parents:
                        raise ValueError("Independent eligible-parent total differs")
                    ordered = np.array([rf if mol in ranks else -1.e9 for mol, _, rf in population])
                    check_ranking(ordered, truth, s)
                    listed = recorded.loc[(name, variant)]
                    for mol, rank in listed.items():
                        if ((pd.isna(rank) and mol in ranks) or (not pd.isna(rank) and rank != ranks.get(mol))):
                            raise ValueError("Positive operational rank mismatch")
                else:
                    if "|".join(id3) != operations.loc[(name, variant, "top3")].top3_ids:
                        raise ValueError("ESOL-only shortlist differs")
                for label in ("top3", "top_1pct", "top_5pct"):
                    op = operations.loc[(name, variant, label)]
                    k = {"top3": 3, "top_1pct": (len(population)+99)//100,
                         "top_5pct": (len(population)*5+99)//100}[label]
                    src = [row[1] for row in selection[:k]]
                    hits = len(src) - src.count("background")
                    if (op.k_requested != k or op.n_selected != len(src) or op.active_hits != hits or
                            op.external_patent_hits != src.count("external_patent") or
                            op.scaffold_test_hits != src.count("scaffold_test")):
                        raise ValueError("Operating counts disagree with SQL selection")
                    np.testing.assert_allclose(op.EF_at_budget, hits / (k*truth.sum()/len(population)), atol=1e-11)
                if variant == "no_train_support":
                    rescued[name] = {mol: ranks[mol] for mol, source in selection if source == "external_patent"}
    rules = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))
    measured = list(source_rows(C1 / "heldout_replay.csv"))
    controls = pd.read_csv(HERE / "measured_gate_controls.csv")
    for c in controls.itertuples(index=False):
        admitted = []
        for row in measured:
            if c.source != "all" and row["source"] != c.source:
                continue
            if row["first_failure"] not in ("failed_physicochemical", "passed"):
                continue
            if c.variant == "frozen" and row["first_failure"] != "passed":
                continue
            if c.variant == "no_esol" and (float(row["mw_da"]) > rules["max_mw_da"]
                                           or not rules["min_logP"] <= float(row["logP"]) <= rules["max_logP"]
                                           or float(row["tpsa_A2"]) > rules["max_tpsa_A2"]):
                continue
            admitted.append(row["observed_active"] == "True")
        if sum(admitted) != c.passing_active or len(admitted)-sum(admitted) != c.passing_below_threshold:
            raise ValueError("Measured gate controls disagree with primary data")
    print(f"Verified {len(summary)} rank summaries, {len(operations)} operating budgets, "
          f"{len(recorded)} positive ranks and {len(saved_patterns)} intersection cells.")
    print(f"Patent ranks after omitting training support: {rescued}")


if __name__ == "__main__":
    main()
