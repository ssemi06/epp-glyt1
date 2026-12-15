"""Step 2: Deduplicate (seed + ChEMBL37), score with frozen models, apply sequential filters, and extract Pareto fronts."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time

import joblib
import numpy as np
import pandas as pd
import torch
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Contrib.SA_Score import sascorer
from threadpoolctl import threadpool_limits

RDLogger.DisableLog("rdApp.*")

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
FULL = EXP / "full_library"
sys.path.insert(0, str(EXP))
sys.path.append(str(EXP / "synthetic_accessibility"))

import model as glyt1_model
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity, descriptors, fingerprint
from rascore.rascore_model import score_smiles as ra_score_smiles
from scscore.scscore_model import score_smiles as sc_score_smiles

from admet_ai import ADMETModel
from chemprop.data import MoleculeDatapoint, MoleculeDataset, build_dataloader

TRACKS = ("track1_bitopertin", "track2_mpo")
ADMET_FIXED5 = [
    ("hERG", "lt", 0.50),
    ("AMES", "lt", 0.50),
    ("DILI", "lt", 0.50),
    ("CYP3A4_Veith", "lt", 0.50),
    ("Solubility_AqSolDB", "ge", -5.0),
]
ADMET_KEEP = ["BBB_Martins", "hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB"]


def digest(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def lookup_chembl37_connectivities(query_conns: set[str]) -> dict[str, str]:
    """Return {connectivity: earliest_chembl_id} for any query connectivity present in ChEMBL 37."""
    found: dict[str, int] = {}
    manifest_path = FULL / "results" / "score_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for shard in manifest["shards"]:
        path = FULL / "results" / shard["file"]
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            id_col = header.index("molecule_id")
            conn_col = header.index("connectivity")
            status_col = header.index("score_status")
            for row in reader:
                if row[status_col] != "scored":
                    continue
                c = row[conn_col]
                if c in query_conns:
                    cid_num = int(row[id_col][6:]) if row[id_col].startswith("CHEMBL") else 10**12
                    if c not in found or cid_num < found[c]:
                        found[c] = cid_num
    # Also check curated GlyT1 splits/data in case any known active was excluded from scored shards
    for extra_csv in (EXP / "model_results" / "splits.csv", EXP / "data" / "curated.csv"):
        if extra_csv.is_file():
            df = pd.read_csv(extra_csv, usecols=["molecule_id", "smiles"])
            for mid, smi in zip(df.molecule_id, df.smiles):
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    continue
                c = connectivity(mol)
                if c in query_conns and c not in found:
                    cid_num = int(mid[6:]) if str(mid).startswith("CHEMBL") else 10**12
                    found[c] = cid_num
    return {c: f"CHEMBL{num}" for c, num in found.items()}


def predict_chemprop_bundle(ckpt_path: Path, smiles_list: list[str]) -> np.ndarray:
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=True)
    net = glyt1_model.graph_model()
    net.load_state_dict(ckpt["state"])
    return glyt1_model.graph_predict(net, glyt1_model.graphs(smiles_list), ckpt["mean"], ckpt["scale"])


@torch.inference_mode()
def predict_admet_all(smiles_list: list[str], batch_size: int = 64) -> pd.DataFrame:
    torch.set_num_threads(4)
    admet_model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in admet_model.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for tasks in admet_model.task_lists for task in tasks]
    mols = [Chem.MolFromSmiles(s) for s in smiles_list]
    if any(m is None for m in mols):
        raise ValueError("Invalid standardized SMILES passed to ADMET-AI")
    data = MoleculeDataset([MoleculeDatapoint(mol=mol) for mol in mols])
    loader = build_dataloader(data, batch_size=batch_size, shuffle=False, num_workers=0, drop_last=False)
    batches = []
    for batch_index, batch in enumerate(loader):
        outputs = []
        for ensemble in admet_model.model_lists:
            members = [member.predict_step(batch, batch_index) for member in ensemble]
            outputs.append(torch.stack(members).mean(dim=0))
        batches.append(torch.cat(outputs, dim=1).cpu().numpy())
    arr = np.concatenate(batches, axis=0)
    df = pd.DataFrame(arr, columns=endpoints)
    return df[ADMET_KEEP].copy()


def score_molecules(df: pd.DataFrame, train_ids: list[str], train_fps: list, seed_fps: dict[str, object]) -> pd.DataFrame:
    smiles = df["smiles"].tolist()
    n = len(smiles)
    if n == 0:
        return df.copy()

    # Physicochemical descriptors + fingerprints + similarities
    desc_rows = []
    tc_seed_list, tc_train_list, nearest_train_ids = [], [], []
    with rdBase.BlockLogs():
        for smi, sid in zip(smiles, df["seed_id"].tolist()):
            mol = Chem.MolFromSmiles(smi)
            d = descriptors(mol)
            d["sa_score"] = float(sascorer.calculateScore(mol))
            desc_rows.append(d)
            fp = fingerprint(smi)
            tc_seed_list.append(float(DataStructs.TanimotoSimilarity(fp, seed_fps[sid])))
            sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
            idx = int(np.argmax(sims))
            tc_train_list.append(float(sims[idx]))
            nearest_train_ids.append(train_ids[idx])

    desc_df = pd.DataFrame(desc_rows, index=df.index)
    out = df.copy()
    for col in ("mw_da", "logP", "esol_logS", "tpsa_A2", "sa_score", "rings", "aromatic_rings"):
        out[col] = desc_df[col].to_numpy(dtype=float)
    out["tc_seed"] = tc_seed_list
    out["tc_train"] = tc_train_list
    out["nearest_train_id"] = nearest_train_ids

    # Synthetic accessibility: RAscore & SCScore
    with threadpool_limits(limits=2, user_api="blas"):
        out["rascore"] = np.asarray(ra_score_smiles(smiles), dtype=float)
        out["scscore"] = np.asarray(sc_score_smiles(smiles), dtype=float)

    # GlyT1 & GlyT2 RF + Chemprop
    fp_mat = glyt1_model.fingerprint_matrix(smiles)
    rf_glyt1 = joblib.load(EXP / "model_results" / "random_forest.joblib")
    rf_glyt2 = joblib.load(EXP / "glyt2_selectivity" / "single_forest.joblib")
    out["rf_glyt1_pic50"] = rf_glyt1.predict(fp_mat).astype(float)
    out["rf_glyt2_pic50"] = rf_glyt2.predict(fp_mat).astype(float)
    out["rf_delta_glyt1_glyt2"] = out["rf_glyt1_pic50"] - out["rf_glyt2_pic50"]

    torch.set_num_threads(4)
    out["chemprop_glyt1_pic50"] = predict_chemprop_bundle(EXP / "model_results" / "chemprop.pt", smiles)
    out["chemprop_glyt2_pic50"] = predict_chemprop_bundle(EXP / "glyt2_selectivity" / "single_chemprop.pt", smiles)
    out["chemprop_delta_glyt1_glyt2"] = out["chemprop_glyt1_pic50"] - out["chemprop_glyt2_pic50"]

    # ADMET-AI
    admet_df = predict_admet_all(smiles)
    for col in ADMET_KEEP:
        out[col] = admet_df[col].to_numpy(dtype=float)

    return out


def extract_pareto_2d(df: pd.DataFrame) -> pd.DataFrame:
    """Non-dominated front for min(BBB_Martins) x max(rf_glyt1_pic50)."""
    if df.empty:
        return df.copy()
    ordered = df.sort_values(["BBB_Martins", "rf_glyt1_pic50", "molecule_id"], ascending=[True, False, True])
    keep_idx = []
    best_rf = -np.inf
    for idx, row in ordered.iterrows():
        rf_val = float(row["rf_glyt1_pic50"])
        # Strict improvement in RF as BBB increases (handle exact BBB ties via sorting rf desc)
        if rf_val > best_rf + 1e-12:
            keep_idx.append(idx)
            best_rf = rf_val
    front = ordered.loc[keep_idx].copy().reset_index(drop=True)
    front["pareto_order_by_bbb"] = np.arange(1, len(front) + 1)
    return front


def select_docking_subset(front: pd.DataFrame, max_k: int = 5) -> np.ndarray:
    """Pick up to max_k (3-5) evenly spaced representatives spanning the Pareto front."""
    n = len(front)
    mask = np.zeros(n, dtype=bool)
    if n == 0:
        return mask
    if n <= max_k:
        mask[:] = True
        return mask
    indices = np.unique(np.round(np.linspace(0, n - 1, max_k)).astype(int))
    mask[indices] = True
    return mask


def main():
    t_start = time.perf_counter()
    seeds_df = pd.read_csv(OUT / "seeds.csv", keep_default_na=False)
    raw_df = pd.read_csv(OUT / "raw_generated.csv", keep_default_na=False)

    # Load GlyT1 training set for tc_train
    splits = pd.read_csv(EXP / "model_results" / "splits.csv")
    train = splits.loc[splits["split"] == "train"].sort_values("molecule_id").reset_index(drop=True)
    train_ids = train["molecule_id"].tolist()
    train_fps = [fingerprint(s) for s in train["smiles"].tolist()]
    seed_fps = {row.seed_id: fingerprint(row.smiles) for row in seeds_df.itertuples(index=False)}
    seed_conns = set(seeds_df["connectivity"].tolist())

    # Score seeds first
    print("Scoring 3 seed molecules...", flush=True)
    seeds_scored = score_molecules(seeds_df, train_ids, train_fps, seed_fps)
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
    seeds_scored.to_csv(OUT / "seeds.csv", index=False)

    # Step 1: Parse, standardize, deduplicate within track, check seed & ChEMBL37 overlap
    print("Step 1: Parsing, standardizing, and deduplicating raw draws...", flush=True)
    step1_stats = {}
    candidate_records = []
    for track in TRACKS:
        sub = raw_df.loc[raw_df["track"] == track].sort_values("track_draw_id")
        n_raw = len(sub)
        n_valid = 0
        n_standardized = 0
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
                scaf = scaffold_smiles(std_smi)
                if conn not in seen_conn:
                    prefix = "LO_T1" if track == "track1_bitopertin" else "LO_T2"
                    seen_conn[conn] = {
                        "molecule_id": f"{prefix}_{len(seen_conn) + 1:04d}",
                        "track": track,
                        "seed_id": row.seed_id,
                        "first_draw_id": int(row.draw_id),
                        "first_track_draw_id": int(row.track_draw_id),
                        "smiles": std_smi,
                        "connectivity": conn,
                        "scaffold": scaf,
                        "nll": float(row.nll),
                        "draw_count": 1,
                    }
                    seen_isomers[conn] = {std_smi}
                    seen_seeds[conn] = {row.seed_id}
                else:
                    seen_conn[conn]["draw_count"] += 1
                    seen_isomers[conn].add(std_smi)
                    seen_seeds[conn].add(row.seed_id)
        for conn, rec in seen_conn.items():
            rec["isomeric_forms"] = len(seen_isomers[conn])
            rec["generated_by_seeds"] = "|".join(sorted(seen_seeds[conn]))
            rec["is_seed_duplicate"] = conn in seed_conns
            candidate_records.append(rec)
        step1_stats[track] = {
            "raw_draws": n_raw,
            "rdkit_valid": n_valid,
            "standardized": n_standardized,
            "unique_connectivities": len(seen_conn),
            "seed_duplicates": sum(1 for r in seen_conn.values() if r["is_seed_duplicate"]),
        }

    cand_df = pd.DataFrame(candidate_records)
    print(f"Checking {cand_df['connectivity'].nunique()} unique connectivities against ChEMBL 37 shards...", flush=True)
    t_ch = time.perf_counter()
    chembl_matches = lookup_chembl37_connectivities(set(cand_df["connectivity"].tolist()))
    print(f"ChEMBL 37 lookup finished in {time.perf_counter() - t_ch:.1f}s ({len(chembl_matches)} matches)", flush=True)

    cand_df["chembl37_match_id"] = cand_df["connectivity"].map(lambda c: chembl_matches.get(c, ""))
    cand_df["is_chembl37_duplicate"] = cand_df["chembl37_match_id"].ne("")
    cand_df["pass_step1"] = (~cand_df["is_seed_duplicate"]) & (~cand_df["is_chembl37_duplicate"])

    for track in TRACKS:
        sub = cand_df.loc[cand_df["track"] == track]
        step1_stats[track]["chembl37_duplicates_excl_seed"] = int(((~sub["is_seed_duplicate"]) & sub["is_chembl37_duplicate"]).sum())
        step1_stats[track]["chembl37_duplicates_total"] = int(sub["is_chembl37_duplicate"].sum())
        step1_stats[track]["step1_pass"] = int(sub["pass_step1"].sum())

    # Score all Step-1 surviving novel unique molecules
    novel_df = cand_df.loc[cand_df["pass_step1"]].reset_index(drop=True)
    print(f"Scoring {len(novel_df)} Step-1 novel unique molecules with RDKit, RAscore, SCScore, RF, Chemprop, GlyT2, ADMET-AI...", flush=True)
    t_sc = time.perf_counter()
    scored = score_molecules(novel_df, train_ids, train_fps, seed_fps)
    print(f"Scoring finished in {time.perf_counter() - t_sc:.1f}s", flush=True)

    # Seed reference thresholds
    scored["seed_rf_pic50"] = scored["seed_id"].map(seed_rf_map)
    scored["activity_threshold_rf"] = scored["seed_id"].map(seed_thresh_map)

    # Evaluate individual step conditions (NO post-hoc threshold relaxation!)
    # Step 2: Distance
    is_t1 = scored["track"].eq("track1_bitopertin")
    is_t2 = scored["track"].eq("track2_mpo")
    scored["pass_tc_seed"] = (
        (is_t1 & scored["tc_seed"].between(0.45, 0.75))
        | (is_t2 & scored["tc_seed"].between(0.50, 0.80))
    )
    scored["pass_tc_train"] = scored["tc_train"] >= 0.30
    scored["pass_step2"] = scored["pass_tc_seed"] & scored["pass_tc_train"]

    # Step 3: Physicochemical properties
    scored["pass_mw"] = scored["mw_da"] <= 550.0
    scored["pass_logp"] = scored["logP"].between(-1.0, 5.0)
    scored["pass_esol"] = scored["esol_logS"] >= -5.0
    scored["pass_tpsa"] = scored["tpsa_A2"].between(90.0, 135.0)
    scored["pass_step3"] = scored["pass_mw"] & scored["pass_logp"] & scored["pass_esol"] & scored["pass_tpsa"]

    # Step 4: Synthetic accessibility
    scored["pass_rascore"] = scored["rascore"] >= 0.80
    scored["pass_scscore"] = scored["scscore"] <= 3.90
    scored["pass_step4"] = scored["pass_rascore"] & scored["pass_scscore"]

    # Step 5: ADMET (BBB < 0.50 + fixed 5 ADMET gates)
    scored["pass_bbb"] = scored["BBB_Martins"] < 0.50
    scored["pass_fixed_admet5"] = (
        (scored["hERG"] < 0.50)
        & (scored["AMES"] < 0.50)
        & (scored["DILI"] < 0.50)
        & (scored["CYP3A4_Veith"] < 0.50)
        & (scored["Solubility_AqSolDB"] >= -5.0)
    )
    scored["pass_step5"] = scored["pass_bbb"] & scored["pass_fixed_admet5"]

    # Step 6: Activity & Selectivity retention (RF primary; Chemprop side-by-side)
    scored["pass_rf_activity"] = scored["rf_glyt1_pic50"] >= scored["activity_threshold_rf"]
    scored["pass_rf_selectivity"] = scored["rf_delta_glyt1_glyt2"] >= 0.50
    scored["pass_step6"] = scored["pass_rf_activity"] & scored["pass_rf_selectivity"]
    scored["chemprop_pass_activity_ref"] = scored["chemprop_glyt1_pic50"] >= 7.50
    scored["chemprop_pass_selectivity_ref"] = scored["chemprop_delta_glyt1_glyt2"] >= 0.50

    # Cumulative sequential flags
    scored["cum_step1"] = True
    scored["cum_step2"] = scored["cum_step1"] & scored["pass_step2"]
    scored["cum_step3"] = scored["cum_step2"] & scored["pass_step3"]
    scored["cum_step4"] = scored["cum_step3"] & scored["pass_step4"]
    scored["cum_step5"] = scored["cum_step4"] & scored["pass_step5"]
    scored["cum_step6"] = scored["cum_step5"] & scored["pass_step6"]

    def first_fail(row):
        for s in range(2, 7):
            if not getattr(row, f"cum_step{s}"):
                return f"step{s}"
        return "passed_all"

    scored["first_failed_step"] = [first_fail(r) for r in scored.itertuples(index=False)]
    scored.to_csv(OUT / "scored_all.csv", index=False)

    # Build funnel_ab.csv
    funnel_rows = []
    stage_defs = [
        ("0_raw_draws", "Raw Mol2Mol draws"),
        ("1a_rdkit_valid", "RDKit valid SMILES"),
        ("1b_standardized", "Standardized parent SMILES"),
        ("1c_unique_connectivity", "Unique connectivity within track"),
        ("1_novel_dedup", "Step 1: Valid, standardized, seed & ChEMBL37 deduplicated"),
        ("2_distance", "Step 2: Distance (T1 0.45<=tc_seed<=0.75 / T2 0.50<=tc_seed<=0.80 & tc_train>=0.30)"),
        ("3_physchem", "Step 3: Physchem (MW<=550, -1<=logP<=5, ESOL>=-5, 90<=TPSA<=135)"),
        ("4_synthesis", "Step 4: Synthesis (RAscore>=0.80, SCScore<=3.90)"),
        ("5_admet", "Step 5: ADMET (BBB_Martins<0.50 + fixed ADMET 5 gates)"),
        ("6_activity_selectivity", "Step 6: Activity & Selectivity (RF pIC50>=max(7.50,seed_rf-0.50), RF delta>=0.50)"),
    ]
    funnel_summary = {}
    for track in TRACKS:
        st = step1_stats[track]
        sub = scored.loc[scored["track"] == track]
        counts = {
            "0_raw_draws": st["raw_draws"],
            "1a_rdkit_valid": st["rdkit_valid"],
            "1b_standardized": st["standardized"],
            "1c_unique_connectivity": st["unique_connectivities"],
            "1_novel_dedup": st["step1_pass"],
            "2_distance": int(sub["cum_step2"].sum()),
            "3_physchem": int(sub["cum_step3"].sum()),
            "4_synthesis": int(sub["cum_step4"].sum()),
            "5_admet": int(sub["cum_step5"].sum()),
            "6_activity_selectivity": int(sub["cum_step6"].sum()),
        }
        funnel_summary[track] = counts
        prev = None
        raw_n = counts["0_raw_draws"]
        for key, label in stage_defs:
            n = counts[key]
            step_rate = (n / prev) if (prev is not None and prev > 0) else (1.0 if prev is None else 0.0)
            cum_rate = n / raw_n if raw_n > 0 else 0.0
            funnel_rows.append({
                "track": track,
                "stage_key": key,
                "stage_label": label,
                "count": n,
                "step_retention_rate": round(step_rate, 6),
                "cumulative_rate_from_raw": round(cum_rate, 6),
            })
            prev = n
    funnel_df = pd.DataFrame(funnel_rows)
    funnel_df.to_csv(OUT / "funnel_ab.csv", index=False)

    # Extract Pareto front per track: final survivors (if 0 -> fallback to step4 passers)
    pareto_frames = []
    pareto_meta = {}
    for track in TRACKS:
        sub = scored.loc[scored["track"] == track]
        final_sub = sub.loc[sub["cum_step6"]]
        if len(final_sub) > 0:
            pool = final_sub
            source = "final_survivors"
        else:
            step4_sub = sub.loc[sub["cum_step4"]]
            if len(step4_sub) > 0:
                pool = step4_sub
                source = "fallback_step4_passers"
            else:
                # Deepest non-empty stage fallback (still strictly labeled)
                for s_idx in (3, 2, 1):
                    cand = sub.loc[sub[f"cum_step{s_idx}"]]
                    if len(cand) > 0:
                        pool = cand
                        source = f"fallback_step{s_idx}_passers"
                        break
                else:
                    pool = sub.iloc[0:0]
                    source = "empty"

        front = extract_pareto_2d(pool)
        front["pareto_source"] = source
        front["selected_for_docking"] = select_docking_subset(front, max_k=5)
        pareto_frames.append(front)
        pareto_meta[track] = {
            "pareto_source": source,
            "pool_size": int(len(pool)),
            "pareto_size": int(len(front)),
            "selected_for_docking_count": int(front["selected_for_docking"].sum()),
            "selected_for_docking_ids": front.loc[front["selected_for_docking"], "molecule_id"].tolist(),
        }

    pareto_cols = [
        "track", "pareto_source", "pareto_order_by_bbb", "selected_for_docking",
        "molecule_id", "seed_id", "smiles", "scaffold", "tc_seed", "tc_train",
        "mw_da", "logP", "esol_logS", "tpsa_A2", "rascore", "scscore",
        "BBB_Martins", "hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB",
        "pass_step5", "pass_step6",
        "rf_glyt1_pic50", "rf_glyt2_pic50", "rf_delta_glyt1_glyt2",
        "chemprop_glyt1_pic50", "chemprop_glyt2_pic50", "chemprop_delta_glyt1_glyt2",
    ]
    pareto_df = pd.concat(pareto_frames, ignore_index=True) if pareto_frames else pd.DataFrame(columns=pareto_cols)
    pareto_df = pareto_df.reindex(columns=pareto_cols)
    pareto_df.to_csv(OUT / "pareto_front.csv", index=False)

    # Diagnostic breakdowns for summary.json
    diagnostics = {}
    for track in TRACKS:
        sub = scored.loc[scored["track"] == track]
        s2_tcs = int(sub["pass_tc_seed"].sum())
        s2_tct = int(sub["pass_tc_train"].sum())
        s2_both = int(sub["pass_step2"].sum())
        s4 = sub.loc[sub["cum_step4"]]
        s5 = sub.loc[sub["cum_step5"]]
        diagnostics[track] = {
            "step1_dedup_detail": step1_stats[track],
            "step2_tc_seed_only": s2_tcs,
            "step2_tc_train_only": s2_tct,
            "step2_both": s2_both,
            "step2_tc_seed_dropped_by_tc_train": s2_tcs - s2_both,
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

    # Track 2 per-seed breakdown
    t2_seed_breakdown = {}
    for sid in ("CHEMBL4575765", "CHEMBL4931612"):
        sub = scored.loc[(scored["track"] == "track2_mpo") & (scored["seed_id"] == sid)]
        t2_seed_breakdown[sid] = {
            f"step{i}": int(sub[f"cum_step{i}"].sum()) for i in range(1, 7)
        }

    gen_meta = json.loads((OUT / "generation_meta.json").read_text(encoding="utf-8"))
    summary = {
        "experiment": "EPP peripheral-restricted GlyT1 lead optimization A/B pipeline",
        "tracks": {
            "track1_bitopertin": {"seed_ids": ["CHEMBL1171829"], "draws": 2048},
            "track2_mpo": {"seed_ids": ["CHEMBL4575765", "CHEMBL4931612"], "draws_per_seed": 1024, "draws": 2048},
        },
        "seeds": seeds_scored[[
            "track", "seed_id", "seed_name", "mw_da", "logP", "esol_logS", "tpsa_A2",
            "rascore", "scscore", "tc_train", "BBB_Martins", "pass_fixed_admet5",
            "rf_glyt1_pic50", "rf_glyt2_pic50", "rf_delta_glyt1_glyt2",
            "chemprop_glyt1_pic50", "chemprop_glyt2_pic50", "chemprop_delta_glyt1_glyt2",
            "activity_threshold_rf",
        ]].round(4).to_dict("records"),
        "thresholds_frozen_no_posthoc_relaxation": {
            "step1": "RDKit valid, standardized FragmentParent+Uncharger, deduplicated by connectivity within track, not seed duplicate, not in ChEMBL 37",
            "step2_track1": "0.45 <= tc_seed <= 0.75 and tc_train >= 0.30",
            "step2_track2": "0.50 <= tc_seed <= 0.80 and tc_train >= 0.30",
            "step3": "MW <= 550, -1 <= logP <= 5, ESOL >= -5, 90 <= TPSA <= 135",
            "step4": "RAscore >= 0.80, SCScore <= 3.90",
            "step5": "BBB_Martins < 0.50 and fixed ADMET 5 (hERG<0.50, AMES<0.50, DILI<0.50, CYP3A4_Veith<0.50, Solubility_AqSolDB>=-5.0)",
            "step6": "RF GlyT1 pIC50 >= max(7.50, seed_rf - 0.50) and RF delta(GlyT1-GlyT2) >= 0.50 (Chemprop reported alongside)",
        },
        "funnel": funnel_summary,
        "track2_by_seed": t2_seed_breakdown,
        "diagnostics": diagnostics,
        "pareto": pareto_meta,
        "docking_8wfj": {"status": "pending"},
        "runtime": {
            "generation_wall_seconds": gen_meta["total_wall_seconds"],
            "scoring_and_filtering_wall_seconds": round(time.perf_counter() - t_start, 2),
        },
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Step 2 completed in {summary['runtime']['scoring_and_filtering_wall_seconds']}s", flush=True)
    print(funnel_df.pivot(index="stage_key", columns="track", values="count").to_string(), flush=True)
    print("Pareto meta:", json.dumps(pareto_meta, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
