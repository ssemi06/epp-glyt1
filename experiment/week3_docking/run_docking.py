"""Verify the saved GNINA experiment, or rerun it with the official Linux CPU binary."""

import argparse
import csv
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GNINA_SHA256 = "cd5f12d88f63bef2f637ef183beb24f1620ba97944d88173b76fbd373e46d84f"
GNINA_RELEASE = "https://github.com/gnina/gnina/releases/tag/v1.1"
THREAD_ENV = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs():
    with (HERE / "panels/panel.csv").open(encoding="utf-8", newline="") as f:
        panel = list(csv.DictReader(f))
    return [("iclepertin", HERE / "structure/iclepertin_input.sdf"),
            *((r["molecule_id"], HERE / r["sdf_file"]) for r in panel)]


def flags(protocol):
    args = []
    for name, parameters in (("center", protocol["center_angstrom"]), ("size", protocol["size_angstrom"])):
        for axis, value in zip("xyz", parameters, strict=True):
            args.extend([f"--{name}_{axis}", str(value)])
    for key in ("seed", "exhaustiveness", "num_modes", "cnn_scoring", "cnn", "num_mc_saved"):
        args.extend([f"--{key}", str(protocol[key])])
    return args + ["--no_gpu", "--cpu", "2"]


def manifest(results):
    protocol = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
    required = ["protocol.json", "structure/receptor.pdb", "structure/iclepertin_native.sdf", "panels/panel.csv"]
    required.extend(str(path.relative_to(HERE).as_posix()) for _, path in inputs())
    files = {}
    for name, _ in inputs():
        pose, log = results / "poses" / (name + ".sdf"), results / "logs" / (name + ".log")
        log_text = log.read_text(encoding="utf-8")
        if not pose.read_bytes().rstrip().endswith(b"$$$$") or "gnina v1.1" not in log_text:
            raise ValueError(f"Incomplete output for {name}")
        command, = [line.split() for line in log_text.splitlines() if line.startswith("Commandline:")]
        expected = flags(protocol)
        for i, token in enumerate(expected):
            if not token.startswith("--"):
                continue
            if command.count(token) != 1:
                raise ValueError(f"Missing or duplicate GNINA option for {name}: {token}")
            if token == "--no_gpu":
                continue
            actual, wanted = command[command.index(token) + 1], expected[i + 1]
            same = actual == wanted if token in {"--cnn", "--cnn_scoring"} else float(actual) == float(wanted)
            if not same:
                raise ValueError(f"Different GNINA option for {name}: {token}")
        if "--score_only" in command or "--local_only" in command:
            raise ValueError(f"{name} is missing the global search")
        files["poses/" + pose.name] = digest(pose)
        files["logs/" + log.name] = digest(log)
    return {"gnina_release": GNINA_RELEASE, "binary_sha256": GNINA_SHA256, "flags": flags(protocol), "thread_env": THREAD_ENV,
            "input_sha256": {k: digest(HERE / k) for k in required}, "output_sha256": files}


def rerun(binary, results):
    binary = binary.resolve()
    if digest(binary) != GNINA_SHA256:
        raise ValueError("Use the archived v1.1 binary for this fixed experiment (SHA-256 differs).")
    args = flags(json.loads((HERE / "protocol.json").read_text(encoding="utf-8")))
    for subdir in ("poses", "logs"):
        (results / subdir).mkdir(parents=True, exist_ok=True)
    for name, ligand in inputs():
        with tempfile.TemporaryDirectory(dir=results) as scratch:
            pose, log = Path(scratch) / "out.sdf", Path(scratch) / "out.log"
            command = [str(binary), "-r", str(HERE / "structure/receptor.pdb"), "-l", str(ligand),
                       *args, "-o", str(pose)]
            with log.open("wb") as stream:
                job = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, **THREAD_ENV})
            if job.returncode or not pose.is_file() or not pose.read_bytes().rstrip().endswith(b"$$$$"):
                log.replace(results / "logs" / (name + ".failed.log"))
                job.check_returncode()
                raise ValueError(f"GNINA did not complete the pose file for {name}")
            log.replace(results / "logs" / (name + ".log"))
            pose.replace(results / "poses" / (name + ".sdf"))
    (results / "run_manifest.json").write_text(json.dumps(manifest(results), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="Run all 12 dockings with this GNINA v1.1 binary.")
    parser.add_argument("--output-dir", type=Path, help="Output directory (fresh runs default to replay/).")
    options = parser.parse_args()
    if options.binary is not None:
        rerun(options.binary, options.output_dir or HERE / "replay")
    else:
        results = options.output_dir or HERE
        saved = json.loads((results / "run_manifest.json").read_text(encoding="utf-8"))
        if saved != manifest(results):
            raise ValueError("Saved input, output or protocol hashes differ.")
        print("Verified receptor, ligand inputs, protocol, pose and log hashes for the saved GNINA experiment.")
