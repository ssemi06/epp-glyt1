"""Validate the two disjoint docking queues and publish complete checkpoint pairs."""

from contextlib import contextmanager
import json
import msvcrt
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from uuid import uuid4

HERE = Path(__file__).resolve().parent
MAIN = HERE.parent
sys.path.insert(0, str(MAIN))
import launch as primary

runner = primary.runner
FROZEN = "9625e9736ebb65e4b7fbb1ff5984288b53f457bb87c228583efe76460a64611e"
FLOOR = 321


def read(path, default=None):
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else default


@contextmanager
def owned(path):
    with path.open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        yield


def claims(queue, ids):
    if queue["source_candidate_csv_sha256"] != FROZEN or queue["tail_floor_1based"] != FLOOR:
        raise ValueError("Unexpected frozen candidate table or tail boundary")
    result = {}
    high = len(ids)
    for index, tranche in enumerate(queue["tranches"], 1):
        positions = tranche["positions_1based"]
        if (not positions or tranche["name"] != f"tranche_{index:04d}"
                or positions != list(range(high, high - len(positions), -1)) or min(positions) < FLOOR
                or tranche["ids"] != [ids[i - 1] for i in positions]):
            raise ValueError("Overlapping or out-of-order tail reservation")
        high = min(positions) - 1
        result[tranche["name"]] = set(tranche["ids"])
    return result


def records(folder, valid, signature, table_hash):
    data = read(folder / "gnina_runs.json")
    if not data:
        return {}
    if (data["candidate_csv_sha256"] != table_hash or data["binary_sha256"] != signature["binary_sha256"]
            or data["thread_env"] != signature["thread_env"]
            or data["archive_protocol_sha256"] != runner.archive.PROTOCOL_SHA256):
        raise ValueError(f"Runtime signature differs in {folder}")
    checked = {}
    for row in data["jobs"]:
        key = row["id"]
        if key not in valid or key in checked or row["exit_code"] != 0:
            raise ValueError(f"Unexpected, duplicated or failed result in {folder}: {key}")
        fields = runner.archive.evidence(valid[key], folder)
        if any(row[name] != value for name, value in fields.items()):
            raise ValueError(f"Invalid GNINA logs, poses or hash for {key}")
        checked[key] = row
    return checked


def publish_pair(key, folder, row, jobs):
    for directory, suffix, field in (("logs", ".log", "log_sha256"), ("poses", ".sdf", "pose_sha256")):
        path = Path(directory) / (key + suffix)
        dest = MAIN / path
        if not dest.exists():
            temp = dest.with_suffix(f".{uuid4().hex}.tmp")
            try:
                shutil.copyfile(folder / path, temp)
                if runner.digest(temp) != row[field]:
                    raise ValueError(f"Corrupt staged copy {key}")
                temp.replace(dest)
            finally:
                temp.unlink(missing_ok=True)
        if runner.digest(dest) != row[field]:
            raise ValueError(f"Conflicting pre-existing {path}")
    if any(row[k] != v for k, v in runner.archive.evidence(jobs[key], MAIN).items()):
        raise ValueError(f"Published checkpoint failed readback: {key}")


def salvage(scratch, canonical, jobs):
    """Replay fully closed serial frames after a host loss; incomplete frames never become checkpoints."""
    if not scratch or not (scratch / "console.log").is_file():
        return []
    if scratch.resolve().parent != primary.RUNTIME.resolve():
        raise ValueError("Unexpected source for main-worker checkpoint recovery")
    found = []
    with (scratch / "console.log").open(encoding="utf-8", errors="replace") as stream, TemporaryDirectory() as tmp:
        key, lines = None, []
        folder = Path(tmp)
        for raw in stream:
            line = raw.rstrip("\r\n")
            if line.startswith("__RESULT__ "):
                parts = line.split()
                key = None
                if len(parts) == 5 and parts[1] in jobs and parts[1] not in canonical and parts[4] == "0":
                    key, start, end = parts[1:4]
                    lines = []
            elif key and line == "__END__ " + key:
                if not 0 < int(start) <= int(end):
                    raise ValueError(f"Invalid recorded guest interval for {key}")
                row = runner.checkpoint(lines, jobs[key], folder, folder, int(start), int(end), 0)
                publish_pair(key, folder, row, jobs)
                canonical[key] = row
                found.append(key)
                key = None
            elif key:
                lines.append(line)
    return found


def merge(plan, jobs, source_rows):
    """Caller owns canonical and sidecar writer locks. Replays after interrupted copies."""
    if runner.digest(MAIN / "candidates.csv") != FROZEN:
        raise ValueError("Frozen 511 candidate snapshot changed")
    queue = read(HERE / "queue.json")
    reserved = claims(queue, list(jobs))
    canonical = records(MAIN, jobs, plan, FROZEN)
    canonical_file = MAIN / "gnina_runs.json"
    manifest = read(canonical_file)
    before = len(canonical)
    progress = read(MAIN / "progress.json", {})
    recovered = salvage(Path(progress["scratch"]), canonical, jobs) if progress.get("scratch") else []
    isolated = {}
    for item in queue["tranches"]:
        name = item["name"]
        folder = HERE / name
        if not (folder / "gnina_runs.json").exists():
            if item["stage"] == "verified":
                raise ValueError(f"Missing verified tranche {name}")
            continue
        if primary.read_rows(folder / "candidates.csv") != [source_rows[key] for key in item["ids"]]:
            raise ValueError(f"Source membership mismatch for {name}")
        _, subset = runner.inputs(folder)
        if set(subset) != reserved[name]:
            raise ValueError(f"Invalid input selection for {name}")
        rows = records(folder, {key: jobs[key] for key in subset}, plan, runner.digest(folder / "candidates.csv"))
        if item["stage"] == "verified" and rows.keys() != reserved[name]:
            raise ValueError(f"Incomplete purportedly verified tranche {name}")
        for key, row in rows.items():
            if key in canonical and canonical[key] != row:
                raise ValueError(f"Independent checkpoint collision for {key}")
            isolated[key] = (folder, row)
    # Copy raw evidence first. Uncommitted single-file remnants must match exactly on retry.
    for key, (folder, row) in isolated.items():
        publish_pair(key, folder, row, jobs)
        canonical[key] = row
    manifest["jobs"] = [canonical[key] for key in jobs if key in canonical]
    runner.replace_json(canonical_file, manifest)
    if records(MAIN, jobs, plan, FROZEN) != canonical:
        raise ValueError("Canonical post-merge verification failed")
    runner.replace_json(HERE / "merge.json", {
        "source_candidate_csv_sha256": FROZEN, "source_tranches": {k: str(folder.relative_to(HERE))
            for k, (folder, _) in isolated.items()}, "canonical_before": before,
        "recovered_complete_serial_frames": recovered, "verified_on_canonical": len(canonical),
        "remaining_ids": [key for key in jobs if key not in canonical],
        "merged_utc": runner.utc(), "canonical_manifest_sha256": runner.digest(canonical_file)})
