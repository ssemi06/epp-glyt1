"""Apply the frozen GlyT1 selection rules to every scored ChEMBL 37 shard."""
import argparse
import csv
import gzip
import hashlib
import io
import inspect
import json
import math
import shutil
import sqlite3
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from screen import RULE, connectivity, descriptors
from chemistry import standardize_smiles

RESULTS = HERE / "results"
OUT = HERE / "selection"
WORK = HERE / ".work"
PROTOCOL = HERE / "selection_protocol.json"
ATTRS = ["mw_da", "logP", "tpsa_A2", "esol_logS", "rings", "aromatic_rings",
         "amide_groups", "sulfone_groups", "fluorine_atoms"]
QFIELDS = ["molecule_id", "source", "smiles", "scaffold", "selected_model", "predicted_pIC50",
           "bitopertin_similarity", "nearest_train_id", "nearest_train_similarity", *ATTRS,
           "rank", "qualified_rank", "within_scaffold_rank", "seen_training_scaffold", "representative",
           "limitations"]


def sha(path):
    with path.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def numeric(chembl_id):
    if not chembl_id.startswith("CHEMBL") or not chembl_id[6:].isdigit():
        raise ValueError(f"Invalid ChEMBL ID: {chembl_id}")
    return int(chembl_id[6:])


@contextmanager
def csv_output(path, fields):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("wb") as raw:
        stream = gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0, compresslevel=4) if path.suffix == ".gz" else raw
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields)
            yield writer
    tmp.replace(path)


def known_inputs():
    with gzip.open(EXP / "data/raw/glyt1_activities.json.gz", "rt", encoding="utf-8") as f:
        ids = {r["molecule_chembl_id"] for r in json.load(f)}
    keys, evaluated = set(), set()
    for filename in ["data/target_structures.csv", "model_results/splits.csv"]:
        with (EXP / filename).open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                ids.add(row["molecule_id"])
                key = connectivity(Chem.MolFromSmiles(row["smiles"]))
                keys.add(key)
                if filename.endswith("splits.csv"):
                    evaluated.add(key)
    with (EXP / "screening/reference.csv").open(newline="", encoding="utf-8") as f:
        ref = next(csv.DictReader(f))
    return ids, keys, evaluated, ref, connectivity(Chem.MolFromSmiles(ref["smiles"]))


def init_cache(db):
    db.execute("PRAGMA cache_size=-65000")
    db.execute("PRAGMA temp_store=FILE")
    db.execute("""CREATE TABLE IF NOT EXISTS shards
                  (file TEXT PRIMARY KEY, digest TEXT, rows INTEGER, run_signature TEXT)""")
    db.execute("""CREATE TABLE IF NOT EXISTS molecules
                  (id INTEGER PRIMARY KEY, smiles TEXT, connectivity TEXT, scaffold TEXT,
                   score REAL, ref REAL, near REAL, neighbor INTEGER, initial TEXT)""")
    db.execute("CREATE TABLE IF NOT EXISTS meta (name TEXT PRIMARY KEY, value TEXT)")


def check_ingest_signature(db):
    dependencies = [EXP / "screening/protocol.json", EXP / "data/raw/glyt1_activities.json.gz",
                    EXP / "data/target_structures.csv", EXP / "model_results/splits.csv", EXP / "screening/reference.csv"]
    files = "".join(sha(p) for p in dependencies)
    # The base ledger records only score shards and original target-ID evidence.
    # The reviewed exclusion set is applied afresh to the whole ledger on each run.
    functions = "".join(inspect.getsource(f) for f in (numeric, known_inputs, init_cache, ingest_shard))
    digest = hashlib.sha256((files + functions).encode()).hexdigest()
    previous = db.execute("SELECT value FROM meta WHERE name='inputs'").fetchone()
    if previous is not None and previous[0] != digest:
        legacy_protocol = "63d2b6b32798a6b4083bee1d779c622bab86d71fbf67738f06947ff4a40609cf"
        legacy_source = "b951ff08eaf0438d282da189b123dbf4079f1e2f0d80a63d146792f2e7f0f86b"
        legacy_digest = hashlib.sha256((legacy_protocol + legacy_source + files).encode()).hexdigest()
        if previous[0] != legacy_digest:
            raise ValueError("The cached base ledger was generated with different ingest inputs")
    with db:
        db.execute("INSERT OR REPLACE INTO meta VALUES('inputs',?)", (digest,))


def apply_assay_review(db, known, evidence, out):
    """Overlay assessed IDs/connectivities without mutating the immutable raw-score ledger."""
    manifest = read_json(evidence.parent / "extra_activity_manifest.json")
    digest = sha(evidence)
    if digest != manifest["file_sha256"] or manifest["release"]["chembl_db_version"] != "ChEMBL_37":
        raise ValueError("Reviewed assay records differ from their ChEMBL release snapshot")
    ids, keys, assays = set(), set(), set()
    n = 0
    with gzip.open(evidence, "rt", newline="", encoding="utf-8") as h:
        for r in csv.DictReader(h):
            n += 1
            ids.add(r["molecule_id"])
            assays.add(r["assay_id"])
            smi = standardize_smiles(r["canonical_smiles"])
            if smi:
                keys.add(connectivity(Chem.MolFromSmiles(smi)))
    if not ids or "CHEMBL5731811" not in assays:
        raise ValueError("Reviewed known-activity records must include the verified human GlyT1c assay CHEMBL5731811")
    if (len(ids) != manifest["unique_molecule_ids"] or n != manifest["records"]
            or not assays.issubset(manifest["confirmed_assay_ids"])):
        raise ValueError("Reviewed GlyT1 evidence counts disagree with the audit manifest")
    db.execute("CREATE TEMP TABLE extra_ids(id INTEGER PRIMARY KEY)")
    db.execute("CREATE TEMP TABLE extra_keys(key TEXT PRIMARY KEY)")
    db.executemany("INSERT INTO extra_ids VALUES(?)", ((numeric(i),) for i in ids))
    db.executemany("INSERT INTO extra_keys VALUES(?)", ((k,) for k in keys))
    db.execute("""CREATE TEMP TABLE reviewed_match AS SELECT m.id,
        m.id IN (SELECT id FROM extra_ids) AS by_id,
        m.connectivity IN (SELECT key FROM extra_keys) AS by_connectivity, m.initial AS initial
        FROM main.molecules m WHERE m.id IN (SELECT id FROM extra_ids)
        OR m.connectivity IN (SELECT key FROM extra_keys)""")
    db.execute("CREATE UNIQUE INDEX reviewed_idx ON reviewed_match(id)")
    fields = ("id", "smiles", "connectivity", "scaffold", "score", "ref", "near", "neighbor")
    db.execute(f"""CREATE TEMP VIEW molecules AS SELECT {','.join('m.'+x for x in fields)},
        CASE WHEN m.score IS NOT NULL AND m.initial NOT LIKE 'annotation_%'
                  AND m.initial <> 'bitopertin_reference' AND r.id IS NOT NULL
             THEN 'known_human_GlyT1_record' ELSE m.initial END AS initial
        FROM main.molecules m LEFT JOIN reviewed_match r ON r.id=m.id""")
    with csv_output(out / "assay_review_matches.csv.gz",
                    ["molecule_id","matches_reviewed_id","matches_reviewed_connectivity","prior_disposition"]) as w:
        for idx, a, b, initial in db.execute("SELECT * FROM reviewed_match ORDER BY id"):
            w.writerow([f"CHEMBL{idx}",a,b,initial])
    summary = {"reviewed_activity_file": evidence.relative_to(HERE).as_posix(), "sha256":digest,
               "reviewed_activity_records":n,
               "reviewed_assay_ids":sorted(assays), "reviewed_measured_ids":len(ids),
               "reviewed_parent_connectivities":len(keys), "matched_release_structure_ids":
               db.execute("SELECT count(*) FROM reviewed_match").fetchone()[0],
               "new_exclusions_from_previously_in_scope_ids":
               db.execute("SELECT count(*) FROM reviewed_match WHERE initial='in_scope'").fetchone()[0]}
    (out / "exclusion_review.json").write_text(json.dumps(summary,indent=2)+"\n", encoding="utf-8")
    return known[0] | ids, known[1] | keys, *known[2:]


def ingest_shard(db, path, marker, known):
    ids, keys, _, ref, ref_key = known
    if sha(path) != marker["sha256"]:
        raise ValueError("Score shard checksum mismatch: " + path.name)
    payload = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h):
            scored = r["score_status"] == "scored"
            key = r["connectivity"]
            if not scored:
                status = "unscorable_" + r["score_status"]
            elif r["annotation_issue"]:
                status = "annotation_" + r["annotation_issue"]
            elif r["molecule_id"] == ref["molecule_id"] or key == ref_key:
                status = "bitopertin_reference"
            elif r["molecule_id"] in ids or key in keys:
                status = "known_human_GlyT1_record"
            else:
                status = r["chemical_scope"]
                if status not in ("in_scope", "outside_heavy_atom_range", "inorganic_or_unsupported_element"):
                    raise ValueError("Unknown chemistry scope " + status)
            score = float(r["predicted_pIC50"]) if scored else None
            if scored and not math.isfinite(score):
                raise ValueError("Scored record has a missing/nonfinite prediction")
            vals = [float(r[k]) if r[k] else None for k in ("bitopertin_similarity", "nearest_train_similarity")]
            neighbor = numeric(r["nearest_train_id"]) if r["nearest_train_id"] else None
            if status == "in_scope" and (not key or not r["scaffold"] or neighbor is None or
                                        any(v is None or not 0 <= v <= 1 for v in vals)):
                raise ValueError("Incomplete structural annotations for " + r["molecule_id"])
            payload.append((numeric(r["molecule_id"]), r["smiles"], key, r["scaffold"], score,
                            *vals, neighbor, status))
    if len(payload) != marker["rows"]:
        raise ValueError("Wrong row count for " + path.name)
    with db:
        db.executemany("INSERT INTO molecules VALUES(?,?,?,?,?,?,?,?,?)", payload)
        db.execute("INSERT INTO shards VALUES(?,?,?,?)", (path.name, marker["sha256"], len(payload),
                                                         marker["run_signature"]))


def ingest_available(db, known):
    existing = dict(db.execute("SELECT file,digest FROM shards"))
    added = 0
    for mp in sorted(RESULTS.glob("score_[0-9]*.json")):
        m = read_json(mp)
        name = m["file"]
        if name in existing:
            if existing[name] != m["sha256"]:
                raise ValueError(f"Scoring inputs changed for {name}. Use a fresh selection cache.")
            continue
        ingest_shard(db, RESULTS / name, m, known)
        added += m["rows"]
    return added


def reconcile(db, source, scores, missing_path):
    if sha(missing_path) != source["missing_id_file_sha256"]:
        raise ValueError("Missing-ID archive differs from release manifest")
    seen = bytearray(8_000_000)
    scored_records = 0
    for (idx,) in db.execute("SELECT id FROM molecules"):
        if idx >= len(seen):
            seen.extend(bytearray(idx+1-len(seen)))
        seen[idx] = 1
        scored_records += 1
    missing = []
    with gzip.open(missing_path, "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            idx = numeric(row["molecule_id"])
            if idx >= len(seen):
                seen.extend(bytearray(idx+1-len(seen)))
            if seen[idx]:
                raise ValueError("Duplicated release/absent ID: " + row["molecule_id"])
            seen[idx] = 2
            missing.append(idx)
    total = scored_records + len(missing)
    digest = hashlib.sha256(seen.rstrip(b"\0")).hexdigest()
    if (scored_records != source["ids_with_canonical_smiles"] or scored_records != scores["source_rows"]
            or total != source["distinct_compound_ids"] or digest != source["inventory_sha256"]):
        raise ValueError("Release ID inventory and score ledger are different")
    return digest, missing


def density(db, out, join, condition, n):
    with csv_output(out, ["similarity_bin_left", "similarity_bin_right", "pIC50_bin_low", "pIC50_bin_high",
                          "count", "training_support_count"]) as writer:
        total = 0
        sql = f"""SELECT min(99,CAST(m.ref * 100 AS INTEGER)) AS x,
                         CAST(m.score*20 AS INTEGER) - (m.score*20 < CAST(m.score*20 AS INTEGER)) AS y,
                         count(*), sum(m.near >= ?)
                  FROM molecules m {join} WHERE {condition} GROUP BY x,y ORDER BY x,y"""
        for x, y, cnt, supported in db.execute(sql, (RULE["min_nearest_train_similarity"],)):
            writer.writerow([f"{x/100:.2f}", f"{(x+1)/100:.2f}", f"{y/20:.2f}", f"{(y+1)/20:.2f}",
                             cnt, supported])
            total += cnt
    if total != n:
        raise ValueError(f"Inconsistent density total {total} vs {n}")


def calculate_properties(db):
    db.execute("""CREATE TEMP TABLE props(id INTEGER PRIMARY KEY, mw_da, logP, tpsa_A2, esol_logS,
               rings, aromatic_rings, amide_groups, sulfone_groups, fluorine_atoms, failure TEXT)""")
    cursor = db.execute("""SELECT m.id, m.smiles FROM molecules m JOIN eligible e ON e.id=m.id
                           WHERE e.reason='' ORDER BY m.id""")
    while batch := cursor.fetchmany(2048):
        calculated = []
        for idx, smiles in batch:
            try:
                ds = descriptors(Chem.MolFromSmiles(smiles))
                failures = [name for name, valid in (
                    ("mw_da", ds["mw_da"] <= RULE["max_mw_da"]),
                    ("logP", RULE["min_logP"] <= ds["logP"] <= RULE["max_logP"]),
                    ("tpsa_A2", ds["tpsa_A2"] <= RULE["max_tpsa_A2"]),
                    ("esol_logS", ds["esol_logS"] >= RULE["min_esol_logS_mol_L"])) if not valid]
                values = [ds[k] for k in ATTRS]
                if not all(math.isfinite(v) for v in values):
                    raise ValueError("nonfinite descriptor")
                calculated.append((idx, *values, "|".join(failures)))
            except (ValueError, RuntimeError, OverflowError) as exc:
                calculated.append((idx, *[None]*len(ATTRS), f"descriptor_error:{type(exc).__name__}"))
        db.executemany("INSERT INTO props VALUES(?,?,?,?,?,?,?,?,?,?,?)", calculated)


def process(db, known, out, source, scores, missing, inventory_hash):
    out.mkdir(exist_ok=True, parents=True)
    def count(query, params=()):
        return db.execute(query, params).fetchone()[0]
    _, _, evaluated, ref, _ = known
    expected = source["distinct_compound_ids"]
    scored = count("SELECT count(*) FROM molecules WHERE score IS NOT NULL")
    if scored != scores["scored"]:
        raise ValueError("RF prediction count differs from the score manifest")
    db.execute("CREATE TEMP TABLE eligible(id INTEGER PRIMARY KEY, reason TEXT)")
    db.execute("""INSERT INTO eligible SELECT min(id), '' FROM molecules
                  WHERE initial='in_scope' GROUP BY connectivity""")
    eligible = count("SELECT count(*) FROM eligible")
    valid_scaffolds = count("SELECT count(*) FROM (SELECT scaffold FROM molecules WHERE score IS NOT NULL AND scaffold<>'' GROUP BY scaffold)")
    all_parents = count("SELECT count(*) FROM (SELECT connectivity FROM molecules WHERE score IS NOT NULL AND connectivity<>'' GROUP BY connectivity)")
    valid_annotations = count("SELECT count(*) FROM molecules WHERE score IS NOT NULL AND ref IS NOT NULL AND near IS NOT NULL")
    external = " JOIN eligible e ON e.id=m.id "
    density(db, out / "screening_density.csv", external, "1=1", eligible)
    density(db, out / "all_scored_density.csv", "", "m.score IS NOT NULL AND m.ref IS NOT NULL AND m.near IS NOT NULL",
            valid_annotations)
    db.execute("""UPDATE eligible SET reason=(
                  SELECT CASE WHEN score < ? THEN 'failed_predicted_activity'
                    WHEN ref > ? OR scaffold=? THEN 'failed_bitopertin_dissimilarity'
                    WHEN near < ? THEN 'failed_nearest_train_support' ELSE '' END
                  FROM molecules WHERE id=eligible.id)""",
               (RULE["min_predicted_pIC50"], RULE["max_bitopertin_similarity"], ref["scaffold"],
                RULE["min_nearest_train_similarity"]))
    predicate_counts = dict(db.execute("SELECT reason,count(*) FROM eligible GROUP BY reason"))
    after_activity = eligible - predicate_counts.get("failed_predicted_activity", 0)
    after_reference = after_activity - predicate_counts.get("failed_bitopertin_dissimilarity", 0)
    supported = predicate_counts.get("", 0)
    calculate_properties(db)
    db.execute("""CREATE TEMP TABLE ranked AS
                  SELECT m.id, row_number() OVER (ORDER BY m.score DESC,m.near DESC,m.id) AS overall,
                  row_number() OVER (PARTITION BY m.scaffold ORDER BY m.score DESC,m.near DESC,m.id) AS within_group
                  FROM molecules m JOIN props p ON m.id=p.id WHERE p.failure=''""")
    db.execute("CREATE UNIQUE INDEX ranked_idx ON ranked(id)")
    db.execute("""CREATE TEMP TABLE leaders AS
                  SELECT m.scaffold, row_number() OVER (ORDER BY r.overall) AS rank
                  FROM ranked r JOIN molecules m ON m.id=r.id WHERE r.within_group=1""")
    db.execute("CREATE UNIQUE INDEX leaders_idx ON leaders(scaffold)")
    qual = count("SELECT count(*) FROM ranked")
    nscaff = count("SELECT count(*) FROM leaders")
    top = min(RULE["max_representatives"], nscaff)
    with (EXP / "model_results/splits.csv").open(newline="", encoding="utf-8") as f:
        train_scaffolds = {r["scaffold"] for r in csv.DictReader(f) if r["split"] == "train"}
    selected_ids = []
    qsql = f"""SELECT m.id,m.smiles,m.scaffold,m.score,m.ref,m.neighbor,m.near,{','.join('p.'+k for k in ATTRS)},
              l.rank,r.overall,r.within_group FROM ranked r JOIN molecules m ON r.id=m.id
              JOIN props p ON p.id=m.id JOIN leaders l ON l.scaffold=m.scaffold ORDER BY r.overall"""
    with csv_output(out / "qualified.csv.gz", QFIELDS) as qw, csv_output(out / "representatives.csv", QFIELDS) as rw:
        for idx, smi, scaffold, score, reference, nearid, near, *tail in db.execute(qsql):
            rank, overall, within = tail[-3:]
            rep = within == 1 and rank <= top
            row = [f"CHEMBL{idx}", "ChEMBL_37_all", smi, scaffold, "RandomForest", score, reference,
                   f"CHEMBL{nearid}", near, *tail, scaffold in train_scaffolds, rep,
                   "Predicted cellular GlyT1 uptake inhibition. Experimental activity, selectivity and EPP efficacy require verification."]
            qw.writerow(row)
            if rep:
                rw.writerow(row)
                selected_ids.append(f"CHEMBL{idx}")
    shutil.copyfile(EXP / "screening/reference.csv", out / "reference.csv")
    decisions = {}
    decision_query = """SELECT m.id, CASE
        WHEN m.initial<>'in_scope' THEN m.initial
        WHEN e.id IS NULL THEN 'duplicate_parent_connectivity'
        WHEN e.reason<>'' THEN e.reason
        WHEN p.failure<>'' THEN 'failed_physicochemical'
        WHEN r.within_group>1 THEN 'lower_ranked_same_scaffold'
        WHEN l.rank>? THEN 'below_representative_cap'
        WHEN r.within_group=1 AND l.rank<=? THEN 'selected' END, coalesce(p.failure,'')
        FROM molecules m LEFT JOIN eligible e ON e.id=m.id LEFT JOIN props p ON m.id=p.id
        LEFT JOIN ranked r ON m.id=r.id LEFT JOIN leaders l ON r.id IS NOT NULL AND l.scaffold=m.scaffold
        ORDER BY m.id"""
    with csv_output(out / "id_decisions.csv.gz", ["molecule_id","decision","failed_property_rules"]) as w:
        for idx, reason, failures in db.execute(decision_query, (top,top)):
            if not reason:
                raise ValueError("Undetermined selection decision for " + str(idx))
            w.writerow([f"CHEMBL{idx}", reason, failures])
            decisions[reason] = decisions.get(reason, 0) + 1
        for idx in missing:
            w.writerow([f"CHEMBL{idx}", "missing_canonical_smiles", ""])
    decisions["missing_canonical_smiles"] = len(missing)
    if sum(decisions.values()) != expected or decisions.get("selected",0) != len(selected_ids):
        raise ValueError("Decision counts do not reconcile to total release IDs")
    with csv_output(out / "decision_counts.csv", ["decision","id_count"]) as w:
        w.writerows(sorted(decisions.items()))
    scope_count = count("SELECT count(*) FROM molecules WHERE initial='in_scope'")
    raw = source["ids_with_canonical_smiles"]
    after_known = scored - decisions.get("bitopertin_reference",0) - decisions.get("known_human_GlyT1_record",0)
    annotated = scored - sum(v for k,v in decisions.items() if k.startswith("annotation_"))
    flow = [
        ("all_release_ids", expected, "molecule_id"),("with_canonical_smiles", raw, "molecule_id"),
        ("rf_scored", scored, "molecule_id"),("with_selection_annotations", annotated, "molecule_id"),
        ("external_after_reference_and_known_GlyT1", after_known-(scored-annotated), "molecule_id"),
        ("eligible_chemical_scope", scope_count, "molecule_id"),("unique_external_parents", eligible, "unique_parent"),
        ("predicted_activity",after_activity,"unique_parent"),("bitopertin_dissimilarity",after_reference,"unique_parent"),
        ("nearest_train_support",supported,"unique_parent"),("physicochemical",qual,"unique_parent"),
        ("scaffold_representative",nscaff,"scaffold_group"),("top_representatives",top,"unique_parent")]
    with csv_output(out / "flow.csv", ["stage","count","unit"]) as w:
        w.writerows(flow)
    if any(b[1]>a[1] for a,b in zip(flow,flow[1:])):
        raise ValueError("Inconsistent cumulative screening flow")
    diversity = [("all_scored_with_scaffold", "", "m.score IS NOT NULL AND m.scaffold<>''"),
                 ("unique_external_parents", external, "1=1"), ("qualifying_parents", "JOIN ranked r ON r.id=m.id","1=1")]
    with csv_output(out / "diversity.csv", ["stage","molecules","scaffold_groups","acyclic_molecules"]) as w:
        for stage, join, where in diversity:
            stats = db.execute(f"""SELECT coalesce(sum(n),0),count(*),coalesce(sum(CASE WHEN s='ACYCLIC' THEN n ELSE 0 END),0)
                                   FROM (SELECT m.scaffold s,count(*) n FROM molecules m {join} WHERE {where}
                                         GROUP BY m.scaffold)""").fetchone()
            w.writerow([stage,*stats])
    db.execute("CREATE TEMP TABLE measured_keys(key TEXT PRIMARY KEY)")
    db.executemany("INSERT INTO measured_keys VALUES(?)",[(s,) for s in evaluated])
    overlap = count("SELECT count(*) FROM molecules m JOIN eligible e ON m.id=e.id JOIN measured_keys k ON m.connectivity=k.key")
    if overlap:
        raise ValueError("External candidates overlap experimental structures")
    audit = {"release":source["release"],"release_inventory_sha256":inventory_hash,"release_ids":expected,
             "without_canonical_smiles":len(missing),"rf_scored_ids":scored,"unique_scored_connectivities":all_parents,
             "unique_scored_scaffold_groups":valid_scaffolds,"scored_ids_with_density_coordinates":valid_annotations,
             "unique_external_parents":eligible,"external_overlap_any_experimental_split":overlap,
             "passed_all_filters":qual,"distinct_qualifying_scaffolds":nscaff,"selected_ids":selected_ids,
             "known_target_id_count":len(known[0]),"known_target_connectivities":len(known[1]),
             "score_run_signature":scores.get("run_signature"),"selection_protocol_sha256":sha(PROTOCOL)}
    (out / "selection_audit.json").write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(audit, indent=2),flush=True)


def publish(staged):
    # Keep the previous export recoverable while replacing the complete output directory.
    if (OUT.resolve().parent != HERE.resolve() or WORK.resolve().parent != HERE.resolve()
            or staged.resolve().parent != WORK.resolve()):
        raise ValueError("Unexpected project output location")
    backup = Path(tempfile.mkdtemp(prefix="previous_export_", dir=WORK)) / "selection"
    if OUT.exists():
        OUT.rename(backup)
    try:
        staged.rename(OUT)
    except OSError:
        if backup.exists() and not OUT.exists():
            backup.rename(OUT)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true", help="ingest score shards until scoring and input reconciliation finish")
    args = parser.parse_args()
    WORK.mkdir(exist_ok=True)
    pilot = EXP / "screening/protocol.json"
    if sha(pilot) != read_json(PROTOCOL)["pilot_threshold_file_sha256"]:
        raise ValueError("Pilot thresholds differ from the full-library protocol")
    known = known_inputs()
    with sqlite3.connect(WORK / "selection.sqlite") as db:
        init_cache(db)
        # Initial dispositions depend on these files even when the score shards are identical.
        check_ingest_signature(db)
        while True:
            added = ingest_available(db, known)
            if added:
                print(f"Imported {added:,} score rows", flush=True)
            if (RESULTS / "score_manifest.json").exists() and (HERE / "source_manifest.json").exists():
                break
            if not args.watch:
                raise RuntimeError("Scoring and source manifests are required to finalize the full-library selection")
            time.sleep(15)
        ingest_available(db, known)
        source = read_json(HERE / "source_manifest.json")
        scores = read_json(RESULTS / "score_manifest.json")
        expected = {(r["file"], r["sha256"], r["rows"],scores["run_signature"]) for r in scores["shards"]}
        if set(db.execute("SELECT file,digest,rows,run_signature FROM shards")) != expected:
            raise ValueError("Ingested shards differ from final score manifest")
        inventory, missing = reconcile(db, source, scores, HERE / source["missing_id_file"])
        evidence = HERE / "assay_review/extra_glyt1_activities.csv.gz"
        staged = Path(tempfile.mkdtemp(prefix="verified_selection_", dir=WORK))
        known = apply_assay_review(db, known, evidence, staged)
        process(db, known, staged, source, scores, missing, inventory)
        with (staged / "qualified.csv.gz").open("rb") as raw, gzip.open(raw,"rt",newline="",encoding="utf-8") as h:
            passed = {numeric(r["molecule_id"]) for r in csv.DictReader(h)}
        if any(idx in passed for (idx,) in db.execute("SELECT id FROM reviewed_match")):
            raise ValueError("Reviewed known GlyT1 assay participants remain in the qualifying table")
        from select_coverage import main as build_coverage
        build_coverage(staged)
        publish(staged)


if __name__ == "__main__":
    main()
