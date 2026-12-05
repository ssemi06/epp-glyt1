"""Sample external ChEMBL parents and build a topology-dissimilar, property-matched comparison."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Lipinski

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
FULL = EXP / "full_library"
sys.path.insert(0, str(EXP))
from screen import MORGAN, descriptors

SEED = 20261122
RANDOM_N = 30_000
POOL_N = 60_000
PER_ACTIVE = 50
MAX_TANIMOTO = 0.40
PROPERTIES = ["mw_da", "logP", "hbd", "hba", "rotors", "formal_charge"]
SCALES = np.array([50., 1., 1., 2., 2.])
IN_SCOPE = {"failed_predicted_activity", "failed_bitopertin_dissimilarity",
            "failed_nearest_train_support", "failed_physicochemical", "lower_ranked_same_scaffold",
            "below_representative_cap", "selected"}
OUTSIDE = {"outside_heavy_atom_range", "inorganic_or_unsupported_element"}


def chembl_numbers(names):
    return names.str.slice(6).astype(int).to_numpy()


def checked_shard(directory, record):
    data = (directory / record["file"]).read_bytes()
    if sha256(data).hexdigest() != record["sha256"]:
        raise ValueError(f"Score archive changed: {record['file']}")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="The 'float_precision' argument is deprecated.*")
        return pd.read_csv(io.BytesIO(data), compression="gzip", float_precision="round_trip")


def sample_parents(cohort):
    ledger = FULL / "selection/id_decisions.csv.gz"
    totals = pd.read_csv(FULL / "selection/decision_counts.csv").set_index("decision").id_count.to_dict()
    names = sorted(totals)
    codes = {name: i for i, name in enumerate(names)}
    chunks = []
    for rows in pd.read_csv(ledger, chunksize=180_000, usecols=["molecule_id", "decision"]):
        chunks.append((chembl_numbers(rows.molecule_id), rows.decision.map(codes).to_numpy(dtype=np.int8)))
    ids = np.concatenate([idx for idx, _ in chunks])
    labels = np.full(ids.max()+1, -1, dtype=np.int8)
    labels[ids] = np.concatenate([d for _, d in chunks])
    if int((labels >= 0).sum()) != sum(totals.values()):
        raise ValueError("Selection ledger has duplicated or missing IDs")
    for name in names:
        if int(np.sum(labels == codes[name])) != totals[name]:
            raise ValueError(f"Incorrect decision count for {name}")
    eligible = np.flatnonzero(np.isin(labels, [codes[n] for n in IN_SCOPE | OUTSIDE]))
    outside_codes = [codes[n] for n in OUTSIDE]
    shuffled = np.random.default_rng(SEED).permutation(eligible)
    # This upper bound covers even the case where every outside row is a redundant ID.
    prefix = shuffled[:RANDOM_N + POOL_N + sum(totals[n] for n in OUTSIDE) + len(cohort)]
    sample_lookup = np.zeros(len(labels), dtype=bool)
    sample_lookup[prefix] = True
    protected_ids = set(cohort.molecule_id)
    protected_parents = set(cohort.parent_connectivity)
    outside_smallest = {}
    pieces = []
    rf_dir, deep_dir = FULL / "results", FULL / "chemprop_results"
    rf_file, deep_file = rf_dir / "score_manifest.json", deep_dir / "chemprop_manifest.json"
    rf = json.loads(rf_file.read_text(encoding="utf-8"))
    deep = json.loads(deep_file.read_text(encoding="utf-8"))
    if rf["release"] != "ChEMBL_37" or deep["source_manifest_sha256"] != sha256(rf_file.read_bytes()).hexdigest():
        raise ValueError("Unaligned whole-release model manifests")
    for record, secondary in zip(rf["shards"], deep["shards"], strict=True):
        source = checked_shard(rf_dir, record)
        cp = checked_shard(deep_dir, secondary)
        if secondary["signature"]["source_sha256"] != record["sha256"] or not source.molecule_id.equals(cp.molecule_id):
            raise ValueError(f"Unaligned model predictions: {record['file']}")
        numbers = chembl_numbers(source.molecule_id)
        decision = labels[numbers]
        for number, key in zip(numbers[np.isin(decision, outside_codes)],
                               source.loc[np.isin(decision, outside_codes), "connectivity"], strict=True):
            if not isinstance(key, str) or not key:
                raise ValueError("Unscorable parent entered the outside-scope sample frame")
            outside_smallest[key] = min(number, outside_smallest.get(key, number))
        known = np.isin(decision, [codes["known_human_GlyT1_record"], codes["bitopertin_reference"]])
        protected_parents.update(source.loc[known, "connectivity"].dropna())
        take = sample_lookup[numbers]
        part = source.loc[take].copy()
        part["chemprop_pic50"] = cp.loc[take, "chemprop_pIC50"].to_numpy()
        part["number"] = numbers[take]
        part["decision"] = np.asarray(names)[decision[take]]
        pieces.append(part)
    sampled = pd.concat(pieces).set_index("number").loc[prefix].rename(columns={
        "predicted_pIC50": "rf_pic50", "connectivity": "parent_connectivity"})
    in_domain = ~sampled.decision.isin(OUTSIDE)
    if sampled.loc[in_domain, "parent_connectivity"].isin(outside_smallest).any():
        raise ValueError("The chemical envelope is inconsistent across IDs of one parent")
    repeated = (~in_domain) & ~sampled.index.isin(set(outside_smallest.values()))
    protected = sampled.parent_connectivity.isin(protected_parents) | sampled.molecule_id.isin(protected_ids)
    unique = sampled[~repeated & ~protected].iloc[:RANDOM_N + POOL_N].reset_index(drop=True)
    if (len(unique) != RANDOM_N + POOL_N or not unique.parent_connectivity.is_unique
            or not np.isfinite(unique[["rf_pic50", "chemprop_pic50", "nearest_train_similarity",
                                       "bitopertin_similarity"]]).all().all()):
        raise ValueError("Incomplete or duplicated sampled parent structures/scores")
    in_scope_n = sum(totals[n] for n in IN_SCOPE)
    audit = {"release": rf["release"], "release_ids": len(ids),
             "in_scope_distinct_external_parents": in_scope_n,
             "outside_scope_external_ids": sum(totals[n] for n in OUTSIDE),
             "outside_scope_distinct_external_parents": len(outside_smallest),
             "eligible_distinct_external_parents": in_scope_n + len(outside_smallest),
             "selection_ledger_counts": totals, "protected_parents_screened_out_in_sample_prefix": int(protected.sum()),
             "sampled_ids_examined": len(prefix), "outside_alias_ids_in_sample_prefix": int(repeated.sum()),
             "input_sha256": {p.relative_to(EXP).as_posix(): sha256(p.read_bytes()).hexdigest()
                              for p in [ledger, rf_file, deep_file, HERE / "cohort.csv"]}}
    if protected.any():
        raise ValueError("A protected benchmark parent escaped the whole-release exclusion ledger")
    return unique, audit


def property_rows(items):
    rows = []
    for smi in items:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"Invalid archived standardized SMILES: {smi}")
        profile = descriptors(mol)
        rows.append((profile["mw_da"], profile["logP"], Lipinski.NumHDonors(mol),
                     Lipinski.NumHAcceptors(mol), Lipinski.NumRotatableBonds(mol),
                     Chem.GetFormalCharge(mol), profile["tpsa_A2"], profile["esol_logS"],
                     DataStructs.BitVectToBinaryText(MORGAN.GetFingerprint(mol))))
    return rows


def profiles(frame, workers):
    chunks = [frame.smiles.iloc[i:i+128].tolist() for i in range(0, len(frame), 128)]
    if workers == 1:
        rows = [row for items in chunks for row in property_rows(items)]
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            rows = [row for chunk in executor.map(property_rows, chunks) for row in chunk]
    return pd.DataFrame(rows, columns=[*PROPERTIES, "tpsa_A2", "esol_logS", "fingerprint"], index=frame.index)


def matched_controls(pool, active):
    fps = [DataStructs.CreateFromBinaryText(v) for v in pool.fingerprint]
    max_similarity = np.zeros(len(pool))
    for fp in active.fingerprint:
        np.maximum(max_similarity, DataStructs.BulkTanimotoSimilarity(
            DataStructs.CreateFromBinaryText(fp), fps), out=max_similarity)
    pool = pool.assign(max_tanimoto_to_actives=max_similarity)
    valid_topology = max_similarity <= MAX_TANIMOTO
    values = pool[PROPERTIES[:-1]].to_numpy()
    orders = []
    for _, row in active.iterrows():
        differences = (values - row[PROPERTIES[:-1]].to_numpy(dtype=float)) / SCALES
        distance = np.sqrt((differences**2).sum(axis=1))
        valid = np.flatnonzero(valid_topology & pool.formal_charge.eq(row.formal_charge).to_numpy()
                               & pool.scaffold.ne(row.scaffold).to_numpy())
        # Use seeded pool order to break exact property distance ties.
        order = valid[np.argsort(distance[valid], kind="stable")]
        orders.append((row.molecule_id, order, distance))
    used = set()
    matches = []
    cursors = [0] * len(orders)
    # Interleave all queries one neighbor per round; handle the most constrained first.
    order_of_queries = sorted(range(len(orders)), key=lambda i: (len(orders[i][1]), int(orders[i][0][6:])))
    for rank in range(1, PER_ACTIVE+1):
        for i in order_of_queries:
            mol_id, order, distance = orders[i]
            j = cursors[i]
            while j < len(order) and int(order[j]) in used:
                j += 1
            if j >= len(order):
                raise ValueError(f"{mol_id} lacks {PER_ACTIVE} distinct topology- and charge-eligible controls")
            idx = int(order[j])
            used.add(idx)
            matches.append((idx, mol_id, rank, distance[idx]))
            cursors[i] = j + 1
    pairs = pd.DataFrame(matches, columns=["index", "matched_to", "match_order", "property_distance"]).set_index("index")
    matched = pool.loc[pairs.index].join(pairs)
    return matched, int(valid_topology.sum())


def balance(active, deck, population):
    rows = []
    for name in PROPERTIES:
        a, b = active[name], deck[name]
        pooled = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
        difference = b.mean() - a.mean()
        record = {"background": population, "property": name, "active_mean": a.mean(), "background_mean": b.mean(),
                  "active_sd": a.std(), "background_sd": b.std(), "mean_difference": difference,
                  "standardized_mean_difference": difference / pooled if pooled else (0 if difference == 0 else np.nan)}
        if population == "matched":
            diff = (b - deck.matched_to.map(active.set_index("molecule_id")[name])).abs()
            record.update({"median_absolute_pair_difference": diff.median(),
                           "p95_absolute_pair_difference": diff.quantile(.95), "max_absolute_pair_difference": diff.max()})
        rows.append(record)
    return rows


def main():
    cohort = pd.read_csv(HERE / "cohort.csv")
    active = cohort[cohort.observed_active].sort_values("molecule_id").reset_index(drop=True)
    sample, audit = sample_parents(cohort)
    print(f"Sample of {len(sample):,} external parents fixed. Calculating properties.", flush=True)
    active = active.join(profiles(active, 1))
    sample = sample.join(profiles(sample, 6))
    random = sample.iloc[:RANDOM_N].copy()
    pool = sample.iloc[RANDOM_N:].reset_index(drop=True)
    matched, available = matched_controls(pool, active)
    out = pd.concat([random.assign(background="random"), matched.assign(background="matched")],
                    ignore_index=True).drop(columns=["fingerprint", "score_status", "annotation_issue"])
    if not out.parent_connectivity.is_unique or len(matched) != len(active)*PER_ACTIVE:
        raise ValueError("Overlapping comparison decks or incomplete matching")
    source = active.set_index("molecule_id").source
    out["matched_source"] = out.matched_to.map(source)
    prop_bal = pd.DataFrame(balance(active, random, "random") + balance(active, matched, "matched"))
    prop_bal.to_csv(HERE / "background_balance.csv", index=False)
    out.to_csv(HERE / "background.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    audit.update({"seed": SEED, "random_controls": len(random), "random_outside_chemical_scope": int(random.decision.isin(OUTSIDE).sum()),
                  "matching_pool": len(pool), "matching_pool_after_topology_cutoff": available,
                  "matched_controls": len(matched), "matched_per_active": PER_ACTIVE, "active_queries": len(active),
                  "deck_overlap_parents": 0, "cohort_overlap_parents": 0, "cohort_overlap_ids": 0,
                  "random_design": "Uniform without replacement from lowest-numeric-ID external, scored ChEMBL37 parent connectivities. Original known human GlyT1 records, reference and aliases excluded. Outside-envelope scored parents retained after the same connectivity deduplication. Sample ordered using fixed PCG64 permutation of ascending IDs before inspecting properties or either model score. First 30,000 are random controls; the next 60,000 form a separate match pool.",
                  "matched_design": "DUD-E-inspired sampling from ChEMBL, without measured inactivity labels. Match standardized parent net formal charge exactly, require distinct Murcko scaffold from assigned active, and maximum Morgan radius-2 2048-bit achiral Tanimoto <=0.40 to every positive. Among eligible molecules minimize Euclidean distance in MW, RDKit logP, HBD, HBA, rotors with fixed scales, without reuse, one per query per round. Scores/outcomes and training similarity are not used in assignment. These are unmeasured presumed background molecules.",
                  "matched_property_scales": dict(zip(PROPERTIES[:-1], SCALES.tolist())),
                  "max_tanimoto_to_any_active": MAX_TANIMOTO,
                  "dude_source": "https://doi.org/10.1021/jm300687e"})
    (HERE / "background_summary.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {len(random):,} random and {len(matched):,} property-matched controls.", flush=True)


if __name__ == "__main__":
    main()
