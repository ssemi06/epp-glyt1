"""Measure a pilot replay and estimate full scoring CPU time from stratified archive shards."""
import json
import platform
import random
import shutil
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
FULL = EXPERIMENT / "full_library"
sys.path[:0] = [str(FULL), str(EXPERIMENT)]
import score_full
import deep_score
import model
import pandas as pd
import screen
import torch


def timed(function, *args):
    cpu, wall = time.process_time(), time.perf_counter()
    result = function(*args)
    return result, {"cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - wall}


def main():
    pilot = screen.OUT
    manifest = json.loads((FULL / "results/score_manifest.json").read_text())
    seed = 20261122
    rng = random.Random(seed)
    shards = manifest["shards"]
    # Draw one complete production shard in each of six contiguous archive strata.
    strata = {}
    for k in range(6):
        lo, hi = len(shards) * k // 6, len(shards) * (k + 1) // 6
        strata[rng.randrange(lo, hi)] = sum(s["rows"] for s in shards[lo:hi])
    audit = {"seed": seed, "processor": platform.processor(), "platform": platform.platform(),
             "timer": "time.process_time (all threads in this process); seconds",
             "historical_cpu_recorded": False, "pilot_replay": {}, "sampled_shards": []}
    with tempfile.TemporaryDirectory() as name:
        scratch = Path(name)
        screen.OUT = scratch
        for source in ("reference_source.json", "library_source.csv", "protocol.json"):
            shutil.copyfile(pilot / source, scratch / source)
        for stage, function, args in (
            ("prepare", screen.prepare, ()),
            ("rf_predict", model.predict_candidates, (scratch / "library_ready.csv", scratch / "model_predictions.csv")),
            ("select", screen.select, ())):
            _, audit["pilot_replay"][stage] = timed(function, *args)
        original = pd.read_csv(pilot / "model_predictions.csv").set_index("molecule_id").sort_index()
        replay = pd.read_csv(scratch / "model_predictions.csv").set_index("molecule_id").sort_index()
        pd.testing.assert_frame_equal(original, replay, atol=1e-9, rtol=0)
        selected = pd.read_csv(scratch / "representatives.csv").molecule_id.tolist()
        assert selected == pd.read_csv(pilot / "representatives.csv").molecule_id.tolist()
        screen.OUT = pilot
        audit["pilot_replay_rows"] = len(replay)
        score_dir, deep_dir = scratch / "rf", scratch / "deep"
        score_dir.mkdir()
        deep_dir.mkdir()
        deep_score.RESULTS, deep_score.OUT = score_dir, deep_dir
        torch.set_num_threads(2)
        score_full.initialize_worker()
        predictor = deep_score.Predictor()
        deep_script = score_full.sha_file(FULL / "deep_score.py")
        for i, (rows, digest) in enumerate(score_full.chunks(FULL / "chembl_37_chemreps.txt.gz")):
            if i not in strata:
                continue
            rf, rf_time = timed(score_full.write_shard, i, rows, digest, manifest["run_signature"], score_dir)
            if rf["sha256"] != shards[i]["sha256"]:
                raise ValueError(f"RF replay differs at shard {i}")
            marker = score_dir / f"score_{i:05}.json"
            pred, deep_time = timed(deep_score.run_shard, marker, predictor, deep_script)
            actual = pd.read_csv(deep_dir / pred["file"])
            saved = pd.read_csv(FULL / "chemprop_results" / pred["file"])
            pd.testing.assert_frame_equal(actual, saved, atol=1e-4, rtol=0)
            audit["sampled_shards"].append({"shard": i, "sample_rows": len(rows), "stratum_rows": strata[i],
                                            "rf_and_structure": rf_time, "chemprop": deep_time})
            print(f"Timed and verified production shard {i}", flush=True)
    samples = audit["sampled_shards"]
    assert len(samples) == 6 and sum(s["stratum_rows"] for s in samples) == manifest["source_rows"]
    audit["full_estimated_cpu_s"] = {
        stage: sum(s[stage]["cpu_s"] * s["stratum_rows"] / s["sample_rows"] for s in samples)
        for stage in ("rf_and_structure", "chemprop")}
    audit["scope"] = ("Pilot replay prepares local inputs, predicts with RF and selects. Full projection sums stratum "
                      "row counts times measured CPU per row for structure processing, RF with annotations and Chemprop, "
                      "including checkpoint writes. Excludes download, sampling archive I/O, worker/model startup, final "
                      "selection, ADMET and figures. Historical CPU and end-to-end wall time were not instrumented.")
    (HERE / "cpu_benchmark.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
