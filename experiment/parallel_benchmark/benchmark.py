"""Compare one and two fresh GlyT1 RF workers on the same frozen ChEMBL inputs."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import multiprocessing
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import psutil


HERE = Path(__file__).resolve().parent
LIB = HERE.parent / "full_library"
sys.path.insert(0, str(LIB))
import score_full as scorer


# Zero-based offsets within original release shards, aligned to the RF's 512-row model batches.
BLOCKS = {5: 0, 6: 3072, 19: 7168, 104: 3072}
ORDER = (1, 2, 2, 1, 1, 2)
POLL_SECONDS = 0.05
# The second scorer added support for a two-column input file. Both hashes refer
# to specific releases. Any subsequent change must establish its own equivalence.
ARCHIVED_SCORER = "4296668f3d14dcd91a91a8d05144c7d11de214d3159787e8bf06162848a1ca76"
TWO_COLUMN_SCORER = "45a0681da08284778aeba14a46eaf571b74bbb29a94cd2690e749f14fbbd52b7"


def write_gzip(path, fields, rows):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


def read_rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def verify_signatures(current, manifest):
    archived = manifest["signature"]
    def digest(signature):
        return hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()

    archive_id = digest(archived)
    if archive_id != manifest["run_signature"]:
        raise ValueError("Archived RF signature checksum mismatch")
    expected = archived.copy()
    if (archived["score_script_sha256"], current["score_script_sha256"]) == (ARCHIVED_SCORER, TWO_COLUMN_SCORER):
        expected["score_script_sha256"] = TWO_COLUMN_SCORER
    if current != expected:
        raise ValueError("RF, software, input, or selection context differs from the archived full release")
    return {"rf_run_signature": digest(current), "archive_rf_run_signature": archive_id,
            "scorer_sha256": current["score_script_sha256"], "archive_scorer_sha256": archived["score_script_sha256"]}


def prepare(sample_path):
    manifest = json.loads((scorer.RESULTS / "score_manifest.json").read_text(encoding="utf-8"))
    signatures = verify_signatures(scorer.signature(scorer.SOURCE), manifest)
    raw_rows, expected = [], []
    for shard, (chunk, _) in enumerate(scorer.chunks(scorer.SOURCE)):
        if shard not in BLOCKS:
            continue
        proof = manifest["shards"][shard]
        archive = scorer.RESULTS / proof["file"]
        if scorer.sha_file(archive) != proof["sha256"]:
            raise ValueError(f"Stored score shard {shard} failed its SHA-256 check")
        archive_rows = read_rows(archive)
        start = BLOCKS[shard]
        for offset in range(start, start + scorer.MODEL_BATCH):
            idx, smi = chunk[offset]
            original = archive_rows[offset]
            if idx != original["molecule_id"]:
                raise ValueError(f"Source and archive ID mismatch in shard {shard}, row {offset}")
            raw_rows.append({"release_shard": shard, "shard_offset": offset, "molecule_id": idx, "canonical_smiles": smi})
            expected.append(original)
        if shard == max(BLOCKS):
            break
    ids = [r["molecule_id"] for r in raw_rows]
    if len(ids) != len(BLOCKS) * scorer.MODEL_BATCH or len(set(ids)) != len(ids):
        raise ValueError("Fixed sample is incomplete or contains duplicate IDs")
    write_gzip(sample_path, raw_rows[0], raw_rows)
    return expected, signatures


def score_piece(shard, rows, signature_id, out):
    digest = hashlib.sha256()
    for idx, smi in rows:
        digest.update(f"{idx}\t{smi}\n".encode("ascii"))
    return os.getpid(), scorer.write_shard(shard, rows, digest.hexdigest(), signature_id, out)


def worker_task(workers, sample, out, signature_id):
    inputs = read_rows(sample)
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, initializer=scorer.initialize_worker, mp_context=ctx) as pool:
        futures = []
        for shard in BLOCKS:
            rows = [(r["molecule_id"], r["canonical_smiles"]) for r in inputs if int(r["release_shard"]) == shard]
            futures.append(pool.submit(score_piece, shard, rows, signature_id, out))
        finished = [f.result() for f in futures]
    merged = {}
    for _, marker in finished:
        for row in read_rows(out / marker["file"]):
            idx = row["molecule_id"]
            if idx in merged:
                raise ValueError(f"Duplicate worker output for {idx}")
            merged[idx] = row
    ids = [r["molecule_id"] for r in inputs]
    if set(ids) != merged.keys() or len(ids) != len(merged):
        raise ValueError("Merged worker output differs from the unique input ID set")
    write_gzip(out / "merged.csv.gz", scorer.FIELDS, (merged[idx] for idx in ids))
    worker_pids = {pid for pid, _ in finished}
    if len(worker_pids) != workers:
        raise ValueError("Not all requested workers produced an output block")
    (out / "workers.json").write_text(json.dumps(sorted(worker_pids)), encoding="utf-8")


def rss_tree(root):
    try:
        procs = [root, *root.children(recursive=True)]
    except psutil.NoSuchProcess:
        return 0
    total = 0
    for proc in procs:
        try:
            total += proc.memory_info().rss
        except psutil.NoSuchProcess:
            pass
    return total


def measure(workers, sample, out, signature_id):
    command = [sys.executable, str(Path(__file__).resolve()), "--task", str(workers),
               "--sample", str(sample), "--output", str(out), "--signature", signature_id]
    started = time.perf_counter()
    with subprocess.Popen(command) as child:
        root = psutil.Process(child.pid)
        peak, samples = 0, 0
        while child.poll() is None:
            peak = max(peak, rss_tree(root))
            samples += 1
            try:
                child.wait(timeout=POLL_SECONDS)
            except subprocess.TimeoutExpired:
                pass
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, command)
    elapsed = time.perf_counter() - started
    return elapsed, peak, samples


def benchmark(output_dir=HERE):
    runs = []
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output_dir) as directory:
        stage = Path(directory)
        sample = stage / "sample.csv.gz"
        expected, signatures = prepare(sample)
        expected_counts = Counter(row["score_status"] for row in expected)
        failures = len(expected) - expected_counts["scored"]
        started_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
        for i, workers in enumerate(ORDER, start=1):
            out = stage / str(i)
            out.mkdir()
            elapsed, peak, samples = measure(workers, sample, out, signatures["rf_run_signature"])
            # Compare all archived fields in input order, including blank scores for failures.
            actual = read_rows(out / "merged.csv.gz")
            if actual != expected:
                raise ValueError(f"Run {i} differs from the original full-release RF output")
            runs.append({"run": i, "workers": workers, "elapsed_seconds": round(elapsed, 4),
                         "peak_tree_rss_mib": round(peak / 2**20, 3), "memory_samples": samples,
                         "input_ids": len(expected), "scored": expected_counts["scored"], "failed": failures,
                         "duplicate_ids": 0, "archive_mismatched_rows": 0})
            print(f"Run {i}, {workers} worker(s): {elapsed:.2f}s, {peak / 2**20:.1f} MiB", flush=True)
        prediction_fields = ["molecule_id", "score_status", "predicted_pIC50"]
        write_gzip(stage / "predictions.csv.gz", prediction_fields,
                   ({key: r[key] for key in prediction_fields} for r in actual))
        with (stage / "runs.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=runs[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(runs)
        medians = {w: {field: statistics.median(r[field] for r in runs if r["workers"] == w)
                       for field in ("elapsed_seconds", "peak_tree_rss_mib")} for w in set(ORDER)}
        summary = {"started_utc": started_utc, "model": "RandomForest", "release": "ChEMBL_37",
                   **signatures, "source_sha256": scorer.RELEASE_SHA256,
                   "sample_sha256": scorer.sha_file(sample),
                   "predictions_sha256": scorer.sha_file(stage / "predictions.csv.gz"),
                   "runs_sha256": scorer.sha_file(stage / "runs.csv"), "release_shard_start_offsets": BLOCKS,
                   "block_size": scorer.MODEL_BATCH, "order": ORDER, "status_counts_per_run": dict(expected_counts),
                   "median_by_workers": medians, "serial_over_parallel_median_wall": medians[1]["elapsed_seconds"] / medians[2]["elapsed_seconds"],
                   "rss_sampling_wait_seconds": POLL_SECONDS, "memory": "largest sampled sum of concurrent RSS for timed coordinator and all its descendants",
                   "python": sys.version, "platform": platform.platform(), "processor": platform.processor(),
                   "cpu_logical": psutil.cpu_count(), "physical_memory_bytes": psutil.virtual_memory().total,
                   "psutil_version": psutil.__version__, "thread_limit_per_worker": 1}
        (stage / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        for name in ("sample.csv.gz", "predictions.csv.gz", "runs.csv", "summary.json"):
            (stage / name).replace(output_dir / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE,
                        help="Directory for measured runs, sample, predictions and summary")
    parser.add_argument("--task", type=int, choices=[1, 2], help=argparse.SUPPRESS)
    parser.add_argument("--sample", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--output", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--signature", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.task:
        worker_task(args.task, args.sample, args.output, args.signature)
    else:
        benchmark(args.output_dir)
