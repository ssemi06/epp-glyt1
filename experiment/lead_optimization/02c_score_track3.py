"""Step 2 (Track 3): score the clean-seed control track with the frozen models and
the identical six-step filter, then merge the result into the shared outputs.

The scoring functions are imported from 02_score_and_filter.py so that Track 3 cannot
drift from Tracks 1 and 2. Track 3 uses the Track 2 distance window
(0.50 <= tc_seed <= 0.80, tc_train >= 0.30); steps 3-6 are byte-identical thresholds.
No post-hoc relaxation. 8WFJ docking is deliberately not run for this track.

Outputs: scored_track3.csv (track-only), and merged rows appended to
scored_all.csv / funnel_ab.csv / summary.json. Tracks 1 and 2 rows are never rewritten.
"""
import importlib.util
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
TRACK = "track3_clean_seed"
T3_SEEDS = ("CHEMBL3717903", "CHEMBL5005384")

_spec = importlib.util.spec_from_file_location("lo_step2", OUT / "02_score_and_filter.py")
step2 = importlib.util.module_from_spec(_spec)
sys.modules["lo_step2"] = step2
_spec.loader.exec_module(step2)

from rdkit import Chem, rdBase  # noqa: E402  (after step2 sets up sys.path)
from chemistry import scaffold_smiles, standardize_smiles  # noqa: E402
from screen import connectivity, fingerprint  # noqa: E402


def main():
    t_start = time.perf_counter()
    seeds_df = pd.read_csv(OUT / "seeds_track3.csv", keep_default_na=False)
    raw_df = pd.read_csv(OUT / "raw_generated_track3.csv", keep_default_na=False)

    splits = pd.read_csv(EXP / "model_results" / "splits.csv")
    train = splits.loc[splits["split"] == "train"].sort_values("molecule_id").reset_index(drop=True)
    train_ids = train["molecule_id"].tolist()
    train_fps = [fingerprint(s) for s in train["smiles"].tolist()]
    seed_fps = {row.seed_id: fingerprint(row.smiles) for row in seeds_df.itertuples(index=False)}
    seed_conns = set(seeds_df["connectivity"].tolist())

    print("Scoring 2 Track 3 seed molecules...", flush=True)
    seeds_scored = step2.score_molecules(seeds_df, train_ids, train_fps, seed_fps)
    seeds_scored["activity_threshold_rf"] = np.maximum(7.50, seeds_scored["rf_glyt1_pic50"] - 0.50)
    seeds_scored["pass_fixed_admet5"] = (
        (seeds_scored["hERG"] < 0.50)
        & (seeds_scored["AMES"] < 0.50)
        & (seeds_scored["DILI"] < 0.50)
        & (seeds_scored["CYP3A4_Veith"] < 0.50)
        & (seeds_scored["Solubility_AqSolDB"] >= -5.0)
    )
    seeds_scored["pass_bbb"] = seeds_scored["BBB_Martins"] < 0.50
    seed_rf_map = dict(zip(seeds_scored["seed_id"], seeds_scored["rf_glyt1_pic50"]))
    seed_thresh_map = dict(zip(seeds_scored["seed_id"], seeds_scored["activity_threshold_rf"]))
    seeds_scored.to_csv(OUT / "seeds_track3.csv", index=False)

    # Step 1
    print("Step 1: Parsing, standardizing, and deduplicating raw Track 3 draws...", flush=True)
    sub = raw_df.sort_values("track_draw_id")
    n_valid = n_standardized = 0
    seen_conn: dict[str, dict] = {}
    seen_isomers: dict[str, set[str]] = {}
    seen_seeds: dict[str, set[str]] = {}
    with rdBase.BlockLogs():
        for row in sub.itertuples(index=False):
            raw_smi = str(row.raw_smiles).strip()
            mol = Chem.MolFromSmiles(raw_smi) if raw_smi else None
            if mol is None or mol.GetNumAtoms() == 0:
                continue
            n_valid += 1
            std_smi = standardize_smiles(raw_smi)
            if not std_smi:
                continue
            n_standardized += 1
            std_mol = Chem.MolFromSmiles(std_smi)
            conn = connectivity(std_mol)
            if conn not in seen_conn:
                seen_conn[conn] = {
                    "molecule_id": f"LO_T3_{len(seen_conn) + 1:04d}",
                    "track": TRACK,
                    "seed_id": row.seed_id,
                    "first_draw_id": int(row.draw_id),
                    "first_track_draw_id": int(row.track_draw_id),
                    "smiles": std_smi,
                    "connectivity": conn,
                    "scaffold": scaffold_smiles(std_smi),
                    "nll": float(row.nll),
                    "draw_count": 1,
                }
                seen_isomers[conn] = {std_smi}
                seen_seeds[conn] = {row.seed_id}
            else:
                seen_conn[conn]["draw_count"] += 1
                seen_isomers[conn].add(std_smi)
                seen_seeds[conn].add(row.seed_id)
    records = []
    for conn, rec in seen_conn.items():
        rec["isomeric_forms"] = len(seen_isomers[conn])
        rec["generated_by_seeds"] = "|".join(sorted(seen_seeds[conn]))
        rec["is_seed_duplicate"] = conn in seed_conns
        records.append(rec)
    cand_df = pd.DataFrame(records)

    print(f"Checking {cand_df['connectivity'].nunique()} unique connectivities against ChEMBL 37 shards...", flush=True)
    t_ch = time.perf_counter()
    chembl_matches = step2.lookup_chembl37_connectivities(set(cand_df["connectivity"].tolist()))
    print(f"ChEMBL 37 lookup finished in {time.perf_counter() - t_ch:.1f}s ({len(chembl_matches)} matches)", flush=True)

    cand_df["chembl37_match_id"] = cand_df["connectivity"].map(lambda c: chembl_matches.get(c, ""))
    cand_df["is_chembl37_duplicate"] = cand_df["chembl37_match_id"].ne("")
    cand_df["pass_step1"] = (~cand_df["is_seed_duplicate"]) & (~cand_df["is_chembl37_duplicate"])

    step1_stats = {
        "raw_draws": int(len(sub)),
        "rdkit_valid": n_valid,
        "standardized": n_standardized,
        "unique_connectivities": len(seen_conn),
        "seed_duplicates": int(cand_df["is_seed_duplicate"].sum()),
        "chembl37_duplicates_excl_seed": int(((~cand_df["is_seed_duplicate"]) & cand_df["is_chembl37_duplicate"]).sum()),
        "chembl37_duplicates_total": int(cand_df["is_chembl37_duplicate"].sum()),
        "step1_pass": int(cand_df["pass_step1"].sum()),
    }

    novel_df = cand_df.loc[cand_df["pass_step1"]].reset_index(drop=True)
    print(f"Scoring {len(novel_df)} Step-1 novel unique Track 3 molecules...", flush=True)
    t_sc = time.perf_counter()
    scored = step2.score_molecules(novel_df, train_ids, train_fps, seed_fps)
    print(f"Scoring finished in {time.perf_counter() - t_sc:.1f}s", flush=True)

    scored["seed_rf_pic50"] = scored["seed_id"].map(seed_rf_map)
    scored["activity_threshold_rf"] = scored["seed_id"].map(seed_thresh_map)

    # Step 2: distance (Track 2 window, as declared before the run)
    scored["pass_tc_seed"] = scored["tc_seed"].between(0.50, 0.80)
    scored["pass_tc_train"] = scored["tc_train"] >= 0.30
    scored["pass_step2"] = scored["pass_tc_seed"] & scored["pass_tc_train"]

    # Step 3
    scored["pass_mw"] = scored["mw_da"] <= 550.0
    scored["pass_logp"] = scored["logP"].between(-1.0, 5.0)
    scored["pass_esol"] = scored["esol_logS"] >= -5.0
    scored["pass_tpsa"] = scored["tpsa_A2"].between(90.0, 135.0)
    scored["pass_step3"] = scored["pass_mw"] & scored["pass_logp"] & scored["pass_esol"] & scored["pass_tpsa"]

    # Step 4
    scored["pass_rascore"] = scored["rascore"] >= 0.80
    scored["pass_scscore"] = scored["scscore"] <= 3.90
    scored["pass_step4"] = scored["pass_rascore"] & scored["pass_scscore"]

    # Step 5
    scored["pass_bbb"] = scored["BBB_Martins"] < 0.50
    scored["pass_fixed_admet5"] = (
        (scored["hERG"] < 0.50)
        & (scored["AMES"] < 0.50)
        & (scored["DILI"] < 0.50)
        & (scored["CYP3A4_Veith"] < 0.50)
        & (scored["Solubility_AqSolDB"] >= -5.0)
    )
    scored["pass_step5"] = scored["pass_bbb"] & scored["pass_fixed_admet5"]

    # Step 6
    scored["pass_rf_activity"] = scored["rf_glyt1_pic50"] >= scored["activity_threshold_rf"]
    scored["pass_rf_selectivity"] = scored["rf_delta_glyt1_glyt2"] >= 0.50
    scored["pass_step6"] = scored["pass_rf_activity"] & scored["pass_rf_selectivity"]
    scored["chemprop_pass_activity_ref"] = scored["chemprop_glyt1_pic50"] >= 7.50
    scored["chemprop_pass_selectivity_ref"] = scored["chemprop_delta_glyt1_glyt2"] >= 0.50

    scored["cum_step1"] = True
    for s in range(2, 7):
        scored[f"cum_step{s}"] = scored[f"cum_step{s - 1}"] & scored[f"pass_step{s}"]

    def first_fail(row):
        for s in range(2, 7):
            if not getattr(row, f"cum_step{s}"):
                return f"step{s}"
        return "passed_all"

    scored["first_failed_step"] = [first_fail(r) for r in scored.itertuples(index=False)]

    counts = {
        "0_raw_draws": step1_stats["raw_draws"],
        "1a_rdkit_valid": step1_stats["rdkit_valid"],
        "1b_standardized": step1_stats["standardized"],
        "1c_unique_connectivity": step1_stats["unique_connectivities"],
        "1_novel_dedup": step1_stats["step1_pass"],
        "2_distance": int(scored["cum_step2"].sum()),
        "3_physchem": int(scored["cum_step3"].sum()),
        "4_synthesis": int(scored["cum_step4"].sum()),
        "5_admet": int(scored["cum_step5"].sum()),
        "6_activity_selectivity": int(scored["cum_step6"].sum()),
    }

    # ---- merge into the shared outputs -------------------------------------------------
    all_path = OUT / "scored_all.csv"
    existing = pd.read_csv(all_path, keep_default_na=False, low_memory=False)
    missing = [c for c in existing.columns if c not in scored.columns]
    if missing:
        raise ValueError(f"Track 3 scored frame is missing columns: {missing}")
    scored = scored.reindex(columns=list(existing.columns))
    scored.to_csv(OUT / "scored_track3.csv", index=False)
    kept = existing.loc[existing["track"] != TRACK]
    pd.concat([kept, scored], ignore_index=True).to_csv(all_path, index=False)

    funnel_path = OUT / "funnel_ab.csv"
    funnel = pd.read_csv(funnel_path)
    funnel = funnel.loc[funnel["track"] != TRACK]
    label_map = dict(zip(funnel["stage_key"], funnel["stage_label"]))
    label_map["2_distance"] = (
        "Step 2: Distance (T1 0.45<=tc_seed<=0.75 / T2,T3 0.50<=tc_seed<=0.80 & tc_train>=0.30)"
    )
    funnel["stage_label"] = funnel["stage_key"].map(label_map)
    rows, prev, raw_n = [], None, counts["0_raw_draws"]
    for key in [
        "0_raw_draws", "1a_rdkit_valid", "1b_standardized", "1c_unique_connectivity",
        "1_novel_dedup", "2_distance", "3_physchem", "4_synthesis", "5_admet",
        "6_activity_selectivity",
    ]:
        n = counts[key]
        step_rate = (n / prev) if (prev is not None and prev > 0) else (1.0 if prev is None else 0.0)
        rows.append({
            "track": TRACK,
            "stage_key": key,
            "stage_label": label_map[key],
            "count": n,
            "step_retention_rate": round(step_rate, 6),
            "cumulative_rate_from_raw": round(n / raw_n if raw_n else 0.0, 6),
        })
        prev = n
    pd.concat([funnel, pd.DataFrame(rows)], ignore_index=True).to_csv(funnel_path, index=False)

    # Pareto representatives (annotation only; this track is not docked)
    final_sub = scored.loc[scored["cum_step6"]]
    if len(final_sub):
        pool, source = final_sub, "final_survivors"
    else:
        for s_idx in (4, 3, 2, 1):
            cand = scored.loc[scored[f"cum_step{s_idx}"]]
            if len(cand):
                pool, source = cand, f"fallback_step{s_idx}_passers"
                break
        else:
            pool, source = scored.iloc[0:0], "empty"
    front = step2.extract_pareto_2d(pool)
    if len(front):
        front["pareto_source"] = source
        front["selected_for_docking"] = False  # Track 3 is explicitly not docked
    pareto_path = OUT / "pareto_front.csv"
    pareto = pd.read_csv(pareto_path, keep_default_na=False)
    pareto = pareto.loc[pareto["track"] != TRACK]
    if len(front):
        front = front.reindex(columns=list(pareto.columns))
        pareto = pd.concat([pareto, front], ignore_index=True)
    pareto.to_csv(pareto_path, index=False)

    # summary.json
    summary_path = OUT / "summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    summary["tracks"][TRACK] = {
        "seed_ids": list(T3_SEEDS),
        "draws_per_seed": 1024,
        "draws": 2048,
        "role": "clean-seed control: both seeds already clear the gate that blocked Tracks 1 and 2",
        "docking_8wfj": "not run (declared out of scope for this control track)",
    }
    summary["seeds"] = [s for s in summary["seeds"] if s["seed_id"] not in T3_SEEDS] + seeds_scored[[
        "track", "seed_id", "seed_name", "mw_da", "logP", "esol_logS", "tpsa_A2",
        "rascore", "scscore", "tc_train", "BBB_Martins", "pass_fixed_admet5",
        "rf_glyt1_pic50", "rf_glyt2_pic50", "rf_delta_glyt1_glyt2",
        "chemprop_glyt1_pic50", "chemprop_glyt2_pic50", "chemprop_delta_glyt1_glyt2",
        "activity_threshold_rf",
    ]].round(4).to_dict("records")
    summary["thresholds_frozen_no_posthoc_relaxation"]["step2_track3"] = (
        "0.50 <= tc_seed <= 0.80 and tc_train >= 0.30 (identical to Track 2)"
    )
    summary["funnel"][TRACK] = counts
    summary["track3_by_seed"] = {
        sid: {f"step{i}": int(scored.loc[scored["seed_id"] == sid, f"cum_step{i}"].sum()) for i in range(1, 7)}
        for sid in T3_SEEDS
    }
    s4 = scored.loc[scored["cum_step4"]]
    s5 = scored.loc[scored["cum_step5"]]
    summary["diagnostics"][TRACK] = {
        "step1_dedup_detail": step1_stats,
        "step2_tc_seed_only": int(scored["pass_tc_seed"].sum()),
        "step2_tc_train_only": int(scored["pass_tc_train"].sum()),
        "step2_both": int(scored["pass_step2"].sum()),
        "step2_tc_seed_dropped_by_tc_train": int(scored["pass_tc_seed"].sum() - scored["pass_step2"].sum()),
        "among_step4_passers": {
            "n": int(len(s4)),
            "pass_bbb_lt_0_50": int(s4["pass_bbb"].sum()) if len(s4) else 0,
            "pass_fixed_admet5": int(s4["pass_fixed_admet5"].sum()) if len(s4) else 0,
            "pass_step5_both": int(s4["pass_step5"].sum()) if len(s4) else 0,
            "bbb_min": round(float(s4["BBB_Martins"].min()), 4) if len(s4) else None,
            "bbb_median": round(float(s4["BBB_Martins"].median()), 4) if len(s4) else None,
            "rf_pic50_max": round(float(s4["rf_glyt1_pic50"].max()), 4) if len(s4) else None,
            "rf_pic50_median": round(float(s4["rf_glyt1_pic50"].median()), 4) if len(s4) else None,
        },
        "among_step5_passers": {
            "n": int(len(s5)),
            "pass_rf_activity": int(s5["pass_rf_activity"].sum()) if len(s5) else 0,
            "pass_rf_selectivity": int(s5["pass_rf_selectivity"].sum()) if len(s5) else 0,
            "pass_step6_both": int(s5["pass_step6"].sum()) if len(s5) else 0,
            "pass_chemprop_activity_ge_7_50": int(s5["chemprop_pass_activity_ref"].sum()) if len(s5) else 0,
            "pass_chemprop_selectivity_ge_0_50": int(s5["chemprop_pass_selectivity_ref"].sum()) if len(s5) else 0,
        },
    }
    summary["pareto"][TRACK] = {
        "pareto_source": source,
        "pool_size": int(len(pool)),
        "pareto_size": int(len(front)),
        "selected_for_docking_count": 0,
        "selected_for_docking_ids": [],
    }
    gen_meta = json.loads((OUT / "generation_meta_track3.json").read_text(encoding="utf-8"))
    summary["runtime"]["track3_generation_wall_seconds"] = gen_meta["total_wall_seconds"]
    summary["runtime"]["track3_scoring_and_filtering_wall_seconds"] = round(time.perf_counter() - t_start, 2)
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(json.dumps(counts, indent=2), flush=True)
    print("pareto_source:", source, "pool:", len(pool), "front:", len(front), flush=True)


if __name__ == "__main__":
    main()
