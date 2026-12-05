"""Compare one 5+3 pilot and one 5+4 trial using complete GNINA intervals and prior ligand costs."""
import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

import produce as tail

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ORIGINAL = BASE.parent / "docking_8wfj_67"
TICK = 20
PILOT_HIGH_QOS_UTC = "2026-12-04T05:58:37.685+00:00"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def features(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return [1, mol.GetNumHeavyAtoms(), rdMolDescriptors.CalcNumRotatableBonds(mol)]


def model():
    original = {r["molecule_id"]: r for r in rows(ORIGINAL / "candidates.csv")}
    verified = tail.read(ORIGINAL / "gnina_runs.json")["jobs"]
    if len(verified) != 67 or len({r["id"] for r in verified}) != 67:
        raise ValueError("The original 67 validated reference timings are required.")
    x = np.array([features(original[r["id"]]["smiles"]) for r in verified], dtype=float)
    y = np.array([r["elapsed_guest_seconds"] for r in verified], dtype=float)
    loo = []
    for i in range(len(y)):
        mask = np.arange(len(y)) != i
        fit = np.linalg.lstsq(x[mask], y[mask], rcond=None)[0]
        loo.append(float(x[i] @ fit))
    coeff = np.linalg.lstsq(x, y, rcond=None)[0]
    return coeff, {"trained_n": len(y), "features": ["intercept", "heavy_atoms", "rotatable_bonds"],
                   "coefficients": coeff.tolist(), "leave_one_out_pearson": round(float(np.corrcoef(loo, y)[0, 1]), 4),
                   "leave_one_out_mae_seconds": round(float(np.mean(abs(np.array(loo) - y))), 1)}


def digest_intervals(folder, predicted):
    manifest = tail.read(folder / "gnina_runs.json", {"jobs": []})
    sessions = []
    for r in manifest["jobs"]:
        begin, end = r["guest_start_unix"], r["guest_finish_unix"]
        if r["exit_code"] or end <= begin or end - begin != r["elapsed_guest_seconds"]:
            raise ValueError(f"Invalid verified GNINA interval: {r['id']}")
        sessions.append((begin, end, predicted[r["id"]] / (end - begin), r["id"]))
    return sessions


def iso(t):
    return datetime.fromtimestamp(t, tz=timezone.utc).isoformat()


def sampling_summary(resource_rows, begin, end, workers):
    samples = [v for v in resource_rows if v["side_workers"] == str(workers) and v["main_active"] == "5"
               and v["side_active"] == str(workers) and begin <= datetime.fromisoformat(v["utc"]).timestamp() <= end]
    direct = len(samples)
    ac_readings = [v["battery_ac"] for v in samples if v.get("battery_ac") in ("True", "False")]
    if workers == 3:
        # Independent console capture 72249. PDH page traffic includes file-backed hard faults.
        readings = rows(HERE / "pilot_high_qos_samples.csv")
        samples.extend(v for v in readings if begin <= datetime.fromisoformat(v["interval_start_kst"]).timestamp()
                       and datetime.fromisoformat(v["interval_end_kst"]).timestamp() <= end)
    result = {"samples": len(samples), "observer_samples": direct,
              "independent_30s_samples": len(samples)-direct, "ac_observations": len(ac_readings),
              "all_on_ac": bool(ac_readings) and all(v == "True" for v in ac_readings)}
    for field in ("host_cpu_percent", "available_gib", "pages_in_sec", "pages_out_sec", "paging_file_percent"):
        values = [float(v[field]) for v in samples if v.get(field) not in (None, "")]
        result[field] = {"n": len(values), "min": round(min(values), 3), "max": round(max(values), 3),
                         "p90": round(float(np.percentile(values, 90)), 3),
                         "median": round(float(np.median(values)), 3)} if values else {"n": 0}
    return result


def measure(side, primary, workers, samples, qos_verified_utc):
    if len(side) < workers:
        raise ValueError("The sidecar cohort has too few verified jobs.")
    starts = sorted(r[0] for r in side)
    ends = sorted(r[1] for r in side)
    begin = max(starts[workers - 1], datetime.fromisoformat(qos_verified_utc).timestamp())
    end = ends[len(side) - workers]
    if end <= begin:
        raise ValueError("Empty full-concurrency observation window.")
    mid = (begin + end) / 2
    halves, per_source = [[], []], [[], []]
    unique = set()
    ticks = list(range(int(begin) + 1, int(end), TICK))
    for t in ticks:
        active_s = [r for r in side if r[0] <= t < r[1]]
        active_m = [r for r in primary if r[0] <= t < r[1]]
        if len(active_s) != workers or len(active_m) != 5:
            continue
        side_rate, main_rate = sum(r[2] for r in active_s), sum(r[2] for r in active_m)
        halves[int(t >= mid)].append(side_rate + main_rate)
        per_source[0].append(main_rate)
        per_source[1].append(side_rate)
        unique.update(r[3] for r in active_s + active_m)
    accepted = sum(len(v) for v in halves)
    rates = halves[0] + halves[1]
    loads = [0.] * workers
    for start, finish, rate, _ in sorted(side, key=lambda row: row[0]):
        earliest = min(range(workers), key=loads.__getitem__)
        loads[earliest] += (finish - start) * rate
    elapsed = max(ends) - min(starts)
    return {"full_pool_window_utc": [iso(begin), iso(end)], "high_qos_verified_utc": qos_verified_utc,
            "full_pool_minutes": round((end-begin)/60, 2),
            "observed_side_wall_minutes": round(elapsed/60, 2), "side_jobs": len(side),
            "reference_predicted_side_wall_minutes": round(max(loads)/60, 2),
            "predicted_side_reference_job_minutes": round(sum(loads)/60, 2),
            "observed_side_jobs_per_hour": round(len(side)*3600/elapsed, 2),
            "side_guest_seconds": sum(r[1]-r[0] for r in side), "unique_validated_jobs_contributing": len(unique),
            "validated_coverage": round(accepted / len(ticks), 4) if ticks else 0,
            "normalized_reference_seconds_per_host_second": round(float(np.mean(rates)), 4) if rates else None,
            "half_rates": [round(float(np.mean(v)), 4) if v else None for v in halves],
            "main_and_side_reference_rates": [round(float(np.mean(v)), 4) if v else None for v in per_source],
            "resources": sampling_summary(samples, begin, end, workers)}


def decide():
    decision_path = HERE / "speed_decision.json"
    result = {"updated_utc": tail.runner.utc(), "selected_steady_side_workers": 3, "default": 3,
              "pilot": "tranche_0001", "trial": "tranche_0002",
              "method": "Use fully occupied, post-HighQoS 20-second intervals. Sum fitted reference seconds divided by actual ligand elapsed seconds for all live validated searches. Aggregate main and side work rates assume uniform work within each ligand; separate molecule cohorts and one three-ligand pilot limit causal interpretation."}
    try:
        tranches = tail.read(HERE / "queue.json")["tranches"]
        trial = next(t for t in tranches if t["name"] == result["trial"])
        if trial.get("stage") != "verified" or not trial.get("four_worker_trial"):
            result["reasons"] = ["The bounded four-worker trial did not complete under its entry conditions."]
            return result
        fit, fit_info = model()
        result["reference_model"] = fit_info
        predicted = {r["molecule_id"]: max(60., float(features(r["smiles"]) @ fit))
                     for r in rows(BASE / "candidates.csv")}
        primary = digest_intervals(BASE, predicted)
        resources = rows(HERE / "resource_samples.csv")
        qos = tail.read(HERE / "trial_high_qos.json")
        if not qos or not qos.get("verified_utc") or not qos.get("main_pid") or not qos.get("side_pid"):
            raise ValueError("Both trial guests require observed HighQoS readback on AC.")
        pilot = measure(digest_intervals(HERE / "tranche_0001", predicted), primary, 3, resources, PILOT_HIGH_QOS_UTC)
        trial = measure(digest_intervals(HERE / "tranche_0002", predicted), primary, 4, resources, qos["verified_utc"])
        result.update(pilot_metrics=pilot, trial_metrics=trial)
        reasons = []
        if qos.get("unhealthy_full_pool_observations", 0) or qos.get("full_pool_observations", 0) < 6:
            reasons.append("Repeated HighQoS/AC readback failed or the trial has fewer than six full-pool confirmations.")
        if fit_info["leave_one_out_pearson"] < .65:
            reasons.append("The reference cost model's leave-one-out correlation is below 0.65.")
        for key, m in (("pilot", pilot), ("trial", trial)):
            if m["validated_coverage"] < .8 or m["full_pool_minutes"] < 10:
                reasons.append(f"{key} has insufficient validated time coverage (requires 80% and 10 minutes).")
            mem = m["resources"]
            if mem["samples"] < 6 or not mem["all_on_ac"] or min(
                    mem[f]["n"] for f in ("available_gib","pages_in_sec","pages_out_sec","paging_file_percent")) < 6:
                reasons.append(f"{key} has inadequate AC, memory or paging samples (needs at least six).")
        if all(pilot["half_rates"] + trial["half_rates"]):
            baseline = pilot["normalized_reference_seconds_per_host_second"]
            added = trial["normalized_reference_seconds_per_host_second"]
            gain = added / baseline - 1
            half_gains = [b/a-1 for a,b in zip(pilot["half_rates"], trial["half_rates"])]
            result.update(aggregate_gain_percent=round(100*gain, 2),
                          half_gains_percent=[round(100*g, 2) for g in half_gains])
            if gain < .08 or min(half_gains) < .03:
                reasons.append("The estimated aggregate gain is below 8% or either half gains less than 3%.")
        else:
            reasons.append("A half-window has no complete validated matches.")
        p, t = pilot["resources"], trial["resources"]
        if all(m[f]["n"] for m in (p,t) for f in ("available_gib","pages_in_sec","pages_out_sec","paging_file_percent")):
            if t["available_gib"]["min"] < 1.5:
                reasons.append("Trial available physical memory fell below 1.5 GiB.")
            if t["pages_in_sec"]["p90"] > max(40, 1.5*p["pages_in_sec"]["p90"]):
                reasons.append("Trial page-input traffic rose above the comparison bound.")
            if t["pages_out_sec"]["p90"] > max(4, 1.5*p["pages_out_sec"]["p90"]):
                reasons.append("Trial page-output traffic rose above the comparison bound.")
            if t["paging_file_percent"]["max"] > p["paging_file_percent"]["max"] + 1:
                reasons.append("Trial paging-file usage grew over one percentage point.")
        result["reasons"] = reasons or ["All throughput, interval coverage, AC and memory checks passed."]
        if not reasons:
            result["selected_steady_side_workers"] = 4
        return result
    except Exception as exc:
        result["reasons"] = ["Insufficient comparison evidence; retain three workers.", repr(exc)]
        return result
    finally:
        tail.runner.replace_json(decision_path, result)


if __name__ == "__main__":
    decide()
