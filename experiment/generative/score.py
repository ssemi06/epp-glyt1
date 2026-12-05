"""Apply the fixed ChEMBL GlyT1 screen and Ertl–Schuffenhauer SA score to generated parents."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Contrib.SA_Score import sascorer

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
FULL = EXP / "full_library"
for folder in [EXP, FULL]:
    sys.path.insert(0, str(folder))
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity, descriptors
from select_features import MORGAN, RULES, chemical_scope, make_reference_data, similarity_features
from select_full import known_inputs, read_json, sha

QUALIFIED = FULL / "selection/qualified.csv.gz"
REPRESENTATIVES = FULL / "selection/representatives_all_models.csv"
PAIRED_SCORES = EXP / "feedback/selection_rank_and_cluster_memberships.csv.gz"
BENCHMARK = HERE / "chembl_benchmark.csv.gz"
SA_WEIGHTS = Path(sascorer.__file__).with_name("fpscores.pkl.gz")
ORDER = ["predicted_pIC50", "nearest_train_similarity", "draw_id"]
ASCENDING = [False, False, True]


def prepare():
    draws = pd.read_csv(HERE / "draws.csv", keep_default_na=False)
    if len(draws) == 0 or draws.draw_id.tolist() != list(range(1, len(draws) + 1)):
        raise ValueError("Draw IDs must be consecutive from one and rows must follow sampling order")
    rows, seen, seen_forms = [], {}, set()
    with rdBase.BlockLogs():
        for draw in draws.itertuples(index=False):
            raw = draw.smiles.strip()
            mol = Chem.MolFromSmiles(raw) if raw else None
            valid = mol is not None and mol.GetNumAtoms() > 0
            smiles = standardize_smiles(raw) if valid else None
            key, scaffold, id_ = "", "", ""
            if smiles:
                key = connectivity(Chem.MolFromSmiles(smiles))
                scaffold = scaffold_smiles(smiles)
                if key not in seen:
                    status = "first_connectivity"
                    seen[key] = f"GEN{draw.draw_id:06d}"
                elif smiles not in seen_forms:
                    status = "additional_isomer_same_connectivity"
                else:
                    status = "duplicate_isomer"
                id_ = seen[key]
                seen_forms.add(smiles)
            else:
                status = "standardization_failed" if valid else "invalid_smiles"
            rows.append({"draw_id": draw.draw_id, "raw_smiles": draw.smiles, "rdkit_valid": valid,
                         "smiles": smiles or "", "connectivity": key, "scaffold": scaffold,
                         "molecule_id": id_, "status": status})
    audit = pd.DataFrame(rows)
    path = HERE / "draw_audit.csv"
    tmp = path.with_suffix(".tmp")
    audit.to_csv(tmp, index=False)
    tmp.replace(path)
    return audit


def benchmark():
    archive = pd.read_csv(QUALIFIED, usecols=["molecule_id", "smiles", "predicted_pIC50", "qualified_rank"])
    paired = pd.read_csv(PAIRED_SCORES,
                         usecols=["molecule_id", "qualified_rank", "predicted_pIC50", "chemprop_pIC50"])
    pool = archive.merge(paired, on=["molecule_id", "qualified_rank", "predicted_pIC50"], validate="one_to_one")
    if len(pool) != len(archive) or len(pool) != read_json(FULL / "selection/selection_audit.json")["passed_all_filters"]:
        raise ValueError("ChEMBL comparison does not cover every qualified parent")
    pool["sa_score"] = [sascorer.calculateScore(Chem.MolFromSmiles(s)) for s in pool.smiles]
    pool.drop(columns=["smiles"]).to_csv(BENCHMARK, index=False,
                                         compression={"method": "gzip", "mtime": 0})
    audit = {"input_sha256": {p.name: sha(p) for p in (QUALIFIED, PAIRED_SCORES, SA_WEIGHTS)},
             "output_sha256": sha(BENCHMARK), "rdkit_version": rdBase.rdkitVersion, "qualified_parents": len(pool)}
    (HERE / "benchmark_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
    print(f"Benchmarked {len(pool):,} qualified ChEMBL structures", flush=True)


def exclusion_keys():
    ids, keys, _, ref, reference_key = known_inputs()
    review = FULL / "assay_review/extra_glyt1_activities.csv.gz"
    source = read_json(review.parent / "extra_activity_manifest.json")
    if sha(review) != source["file_sha256"]:
        raise ValueError("Reviewed activity snapshot differs from the ChEMBL-37 source")
    extra = pd.read_csv(review, usecols=["canonical_smiles", "molecule_id"])
    ids.update(extra.molecule_id)
    for raw in extra.canonical_smiles.dropna().unique():
        form = standardize_smiles(raw)
        if form:
            keys.add(connectivity(Chem.MolFromSmiles(form)))
    baseline = read_json(FULL / "selection/selection_audit.json")
    if (len(keys), len(ids)) != (baseline["known_target_connectivities"], baseline["known_target_id_count"]):
        raise ValueError("Human GlyT1 exclusions differ from the full-library screening exclusions")
    return keys, ref, reference_key


def score():
    import joblib
    import torch
    import model
    from retrospective_enrichment.replay import first_failure

    draws = prepare()
    parents = draws.loc[draws.status.eq("first_connectivity")].copy()
    if parents.empty:
        raise ValueError("No valid parent available for scoring")
    parents["draw_count"] = parents.molecule_id.map(draws.molecule_id.value_counts())
    parents["isomeric_forms"] = parents.molecule_id.map(draws.groupby("molecule_id").smiles.nunique())
    controls = pd.read_csv(REPRESENTATIVES).sort_values("qualified_rank")
    seed = controls.iloc[0]
    if seed.molecule_id != "CHEMBL1314552":
        raise ValueError("Roadmap seed differs from the archived rank-one candidate")
    all_smiles = [*parents.smiles, *controls.smiles]
    manifest = read_json(model.RESULTS / "selection.json")
    weights = manifest["artifact_sha256"]
    if (manifest["selected_model"] != "RandomForest" or sha(model.PROTOCOL_PATH) != manifest["protocol_sha256"]
            or sha(EXP / "screening/protocol.json") != read_json(FULL / "selection_protocol.json")["pilot_threshold_file_sha256"]
            or any(sha(model.RESULTS / name) != value for name, value in weights.items())):
        raise ValueError("Screening rules or model checkpoints changed")
    forest = joblib.load(model.RESULTS / "random_forest.joblib")
    forest.n_jobs = 1
    rf = forest.predict(model.fingerprint_matrix(all_smiles))
    torch.set_num_threads(manifest["torch_threads"])
    weights_cp = torch.load(model.RESULTS / "chemprop.pt", weights_only=True, map_location="cpu")
    net = model.graph_model()
    net.load_state_dict(weights_cp["state"])
    cp = np.concatenate([model.graph_predict(net, model.graphs(all_smiles[i:i+128]), weights_cp["mean"], weights_cp["scale"])
                         for i in range(0, len(all_smiles), 128)])
    if not np.isfinite(rf).all() or not np.isfinite(cp).all():
        raise ValueError("Nonfinite model prediction")
    np.testing.assert_allclose(rf[len(parents):], controls.predicted_pIC50, rtol=0, atol=1e-9)
    np.testing.assert_allclose(cp[len(parents):], controls.chemprop_pIC50, rtol=0, atol=1e-4)
    keys, ref, ref_key = exclusion_keys()
    ref_data = make_reference_data()
    seed_mol = Chem.MolFromSmiles(seed.smiles)
    seed_fp, seed_key = MORGAN.GetFingerprint(seed_mol), connectivity(seed_mol)
    records = []
    for item, rf_score, cp_score in zip(parents.itertuples(index=False), rf[:len(parents)], cp[:len(parents)], strict=True):
        mol = Chem.MolFromSmiles(item.smiles)
        sim_ref, near, near_id = similarity_features(mol, ref_data)
        row = {"draw_id": item.draw_id, "molecule_id": item.molecule_id, "smiles": item.smiles,
               "connectivity": item.connectivity, "scaffold": item.scaffold, "draw_count": item.draw_count,
               "isomeric_forms": item.isomeric_forms, "predicted_pIC50": rf_score, "chemprop_pIC50": cp_score,
               "bitopertin_similarity": sim_ref, "nearest_train_similarity": near, "nearest_train_id": near_id,
               "seed_similarity": DataStructs.TanimotoSimilarity(seed_fp, MORGAN.GetFingerprint(mol)),
               "seed_connectivity": item.connectivity == seed_key, "is_reference": item.connectivity == ref_key,
               "known_glyt1_parent": item.connectivity in keys, "chemical_scope": chemical_scope(mol),
               "sa_score": sascorer.calculateScore(mol), **descriptors(mol)}
        if row["known_glyt1_parent"] and not row["is_reference"]:
            row["first_failure"] = "known_human_GlyT1_record"
        else:
            row["first_failure"] = first_failure(dict(row, rf_pic50=rf_score), ref["scaffold"])
        records.append(row)
    scores = pd.DataFrame(records)
    scores["qualified"] = scores.first_failure.eq("passed")
    ranked = scores.loc[scores.qualified].sort_values(ORDER, ascending=ASCENDING)
    scores["qualified_rank"] = pd.Series(range(1, len(ranked)+1), index=ranked.index).reindex(scores.index).astype("Int64")
    leaders = ranked.drop_duplicates("scaffold")
    scores["scaffold_leader"] = scores.index.isin(leaders.index)
    reps = leaders.head(RULES["max_representatives"])
    scores["representative"] = scores.index.isin(reps.index)
    benchmark_pool = pd.read_csv(BENCHMARK)
    for col, source in [("rf", "predicted_pIC50"), ("chemprop", "chemprop_pIC50")]:
        ordered = np.sort(benchmark_pool[source])
        scores[f"n_chembl_qualified_above_{col}"] = len(ordered) - np.searchsorted(ordered, scores[source], side="right")
    if (not scores.sa_score.between(1, 10).all() or not scores.connectivity.is_unique or not scores.molecule_id.is_unique):
        raise ValueError("Unexpected synthetic accessibility value or repeated unique parent")
    scores.to_csv(HERE / "scores.csv", index=False)
    valid = draws.loc[draws.smiles.ne("")]
    flow = [("sampled", len(draws), "draw"), ("RDKit_valid", int(draws.rdkit_valid.sum()), "draw"),
            ("standardized", len(valid), "draw"), ("unique_isomeric_parents", valid.smiles.nunique(), "structure"),
            ("unique_connectivities_scored", len(scores), "connectivity")]
    remaining = len(scores)
    for name, failures in [("external", ["known_human_GlyT1_record", "bitopertin_reference"]),
                           ("chemical_scope", ["outside_heavy_atom_range", "inorganic_or_unsupported_element"]),
                           *[(stage, ["failed_" + stage]) for stage in RULES["flow_order"][:4]]]:
        remaining -= int(scores.first_failure.isin(failures).sum())
        flow.append((name, remaining, "connectivity"))
    if remaining != len(ranked):
        raise ValueError("Cascade counts do not reconcile")
    flow.extend([("scaffold_representative", len(leaders), "scaffold"), ("top_representatives", len(reps), "connectivity")])
    pd.DataFrame(flow, columns=["stage", "count", "unit"]).to_csv(HERE / "flow.csv", index=False)
    pool_stats = []
    for label, subset in [("generated_unique", scores), ("generated_qualified", ranked),
                          ("ChEMBL37_qualified", benchmark_pool)]:
        for metric in ["predicted_pIC50", "chemprop_pIC50", "sa_score"]:
            pool_stats.append({"pool": label, "metric": metric, "n": len(subset), **dict(
                zip(["min","p25","median","p75","max"], subset[metric].quantile([0.,.25,.5,.75,1]), strict=True))})
    pd.DataFrame(pool_stats).to_csv(HERE / "score_distributions.csv", index=False)
    summary = {"seed": seed.molecule_id, "selection": "Original assay exclusions, chemistry, activity, neighbor and property gates. Resolve tied RF scores by nearest-training similarity then first draw ID. Select at most three distinct scaffolds.",
               "duplicates": "First sampled standardized isomer per stereo/isotope-blind parent connectivity.",
               "scored": len(scores), "qualified": len(ranked), "qualified_scaffolds": len(leaders),
               "all_generated_scaffolds": scores.scaffold.nunique(), "generated_selected": reps.molecule_id.tolist(),
               "release_benchmark_n": len(benchmark_pool), "known_human_GlyT1_keys": len(keys),
               "SA_score": "RDKit Contrib Ertl–Schuffenhauer synthetic accessibility estimate, 1 easier to 10 harder. Used descriptively.",
               "SA_source": "https://pubmed.ncbi.nlm.nih.gov/20298526/",
               "control_replay_max_abs_difference": {"RF": float(np.max(abs(rf[len(parents):]-controls.predicted_pIC50))),
                                                      "Chemprop": float(np.max(abs(cp[len(parents):]-controls.chemprop_pIC50)))},
               "model_sha256": weights, "draws_sha256": sha(HERE / "draws.csv"),
               "SA_fragment_weights_sha256": sha(SA_WEIGHTS), "benchmark_sha256": sha(BENCHMARK),
               "screening_protocol_sha256": sha(EXP / "screening/protocol.json"), "rdkit_version": rdBase.rdkitVersion,
               "scores_sha256": sha(HERE / "scores.csv")}
    (HERE / "screen_audit.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(pd.DataFrame(flow, columns=["stage", "count", "unit"]).to_string(index=False))


def shortlist():
    scores = pd.read_csv(HERE / "scores.csv")
    novelty = pd.read_csv(HERE / "novelty.csv")
    cols = ["molecule_id", "connectivity", "release_connectivity_id_count", "release_scaffold_id_count"]
    pool = scores.merge(novelty[cols], on=["molecule_id", "connectivity"], validate="one_to_one")
    if len(pool) != len(scores) or len(pool) != len(novelty):
        raise ValueError("Release overlap table is missing a scored parent")
    qualified = pool.loc[pool.qualified].sort_values(ORDER, ascending=ASCENDING)
    unmatched = qualified.loc[qualified.release_connectivity_id_count.eq(0)]
    novel_leaders = unmatched.drop_duplicates("scaffold")
    cap = RULES["max_representatives"]
    novel_picks = novel_leaders.head(cap).copy()
    novel_picks.insert(0, "rank_unmatched_scaffolds", range(1, len(novel_picks)+1))
    if novel_picks.seed_connectivity.any():
        raise ValueError("The ChEMBL seed cannot be a release-unmatched generated parent")
    novel_picks.to_csv(HERE / "novel_representatives.csv", index=False)
    bench = pd.read_csv(BENCHMARK)
    control = pd.read_csv(REPRESENTATIVES).sort_values("qualified_rank")
    control = control.merge(bench[["molecule_id", "sa_score"]], validate="one_to_one")
    summary_fields = ["molecule_id", "smiles", "scaffold", "predicted_pIC50", "chemprop_pIC50", "sa_score",
                      "nearest_train_similarity", "nearest_train_id", "mw_da", "logP", "tpsa_A2", "esol_logS"]
    table = pd.concat([part[summary_fields].assign(cohort=name, cohort_rank=range(1, len(part)+1))
                       for name, part in [("ChEMBL37", control), ("generated", qualified.loc[qualified.representative]),
                                          ("generated_release_unmatched", novel_picks)]], ignore_index=True)
    table.to_csv(HERE / "representative_comparison.csv", index=False)
    seed = control.iloc[0]
    comparisons = {}
    for name, group in [("generated_qualified", qualified), ("qualified_release_unmatched", unmatched)]:
        # The archived controls reproduce to 1e-9 RF and 1e-4 Chemprop pIC50.
        exceeds_rf = group.predicted_pIC50 > seed.predicted_pIC50 + 1e-9
        exceeds_cp = group.chemprop_pIC50 > seed.chemprop_pIC50 + 1e-4
        comparisons[name] = {"n": len(group), "RF_above_seed": int(exceeds_rf.sum()),
                             "Chemprop_above_seed": int(exceeds_cp.sum()),
                             "both_above_seed": int((exceeds_cp & exceeds_rf).sum())}
    result = {"definition": "Additional post-hoc shortlist. Only generated connectivities absent from the archived structurally comparable ChEMBL release and passing the original filters are eligible. Apply the same ranking, scaffold budget, and generation-order tie rule.",
              "generated_release_unmatched": int(pool.release_connectivity_id_count.eq(0).sum()),
              "qualified_release_unmatched": len(unmatched), "qualified_unmatched_scaffolds": len(novel_leaders),
              "qualified_unmatched_also_release_unmatched_scaffold": int(unmatched.release_scaffold_id_count.eq(0).sum()),
              "selected": novel_picks.molecule_id.tolist(), "comparison_to_seed": comparisons,
              "comparison_tolerances_pIC50": {"RF": 1e-9, "Chemprop": 1e-4},
              "SA_source": "https://pubmed.ncbi.nlm.nih.gov/20298526/",
              "scores_sha256": sha(HERE / "scores.csv"), "novelty_sha256": sha(HERE / "novelty.csv")}
    (HERE / "novel_shortlist_summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(table[["cohort", "cohort_rank", "molecule_id", "predicted_pIC50", "chemprop_pIC50", "sa_score"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["benchmark", "prepare", "score", "shortlist"], nargs="?", default="score")
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare()
    elif args.stage == "benchmark":
        benchmark()
    elif args.stage == "shortlist":
        shortlist()
    else:
        marker = HERE / "benchmark_audit.json"
        audit = read_json(marker) if marker.is_file() else {}
        if (not BENCHMARK.is_file() or audit.get("output_sha256") != sha(BENCHMARK)
                or audit.get("input_sha256") != {p.name: sha(p) for p in (QUALIFIED, PAIRED_SCORES, SA_WEIGHTS)}
                or audit.get("rdkit_version") != rdBase.rdkitVersion):
            benchmark()
        score()
