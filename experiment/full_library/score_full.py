"""Score every chemical representation in ChEMBL 37 with the frozen GlyT1 forest.

One CSV row is emitted for every release input row, before biological or chemical
selection. A checkpoint can be reused only if its inputs, model and result match.
"""
import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import csv
import gzip
import hashlib
import io
from importlib.metadata import version
import json
import os
from pathlib import Path
import time

# Each independent worker has its own forest and processes modest contiguous batches.
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
SOURCE = HERE / "chembl_37_chemreps.txt.gz"
RESULTS = HERE / "results"
MODEL = EXPERIMENT / "model_results" / "random_forest.joblib"
SELECTION = EXPERIMENT / "model_results" / "selection.json"
RELEASE_SHA256 = "ea6181ce8dc7af41974e35b92e1febb0c9dcbe2c62f7ccc4a5d983ac19f696e7"
# 수업에서 배포한 chembl_37_id_smiles.txt는 위 아카이브에서 chembl_id와 canonical_smiles
# 두 열만 뽑은 파일이다. 전체 2,897,819행이 바이트 단위로 같음을 확인했다. 아래 값은 이
# 스크립트가 실제로 읽는 두 열만 이어 붙인 스트림의 SHA-256이다.
ID_SMILES_STREAM_SHA256 = "e746043f44a982dd44ee994f521f8ca4232ccc0d6f076b08630b187faf52194e"
# 입력 파싱을 두 열 파일까지 넓히기 전의 이 스크립트 해시. 점수 계산 로직은 바뀌지 않았다.
PREVIOUS_SCRIPT_SHA256 = "4296668f3d14dcd91a91a8d05144c7d11de214d3159787e8bf06162848a1ca76"
SHARD_ROWS = 8192
MODEL_BATCH = 512
FIELDS = ("molecule_id", "smiles", "connectivity", "scaffold", "predicted_pIC50",
          "bitopertin_similarity", "nearest_train_similarity", "nearest_train_id",
          "chemical_scope", "score_status", "annotation_issue")


def sha_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def json_atomic(path, payload):
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def signature(source):
    selection = json.loads(SELECTION.read_text(encoding="utf-8"))
    if selection["selected_model"] != "RandomForest":
        raise ValueError("Frozen validation winner is not the random forest")
    versions = {package: version(package) for package in ("rdkit", "scikit-learn", "numpy", "joblib")}
    if any(v != selection["versions"][package] for package, v in versions.items()):
        raise ValueError("Use the library versions recorded with the frozen forest")
    files = {
        "software_versions": versions,
        "chemreps_sha256": sha_file(source),
        "rf_sha256": sha_file(MODEL),
        "rf_protocol_sha256": sha_file(EXPERIMENT / "model_protocol.json"),
        "screening_protocol_sha256": sha_file(EXPERIMENT / "screening" / "protocol.json"),
        "score_script_sha256": sha_file(Path(__file__)),
        "feature_script_sha256": sha_file(HERE / "select_features.py"),
        "training_splits_sha256": sha_file(EXPERIMENT / "model_results" / "splits.csv"),
        "reference_sha256": sha_file(EXPERIMENT / "screening" / "reference.csv"),
    }
    if files["chemreps_sha256"] != RELEASE_SHA256:
        files["source_stream_sha256"] = stream_digest(source)
        if files["source_stream_sha256"] != ID_SMILES_STREAM_SHA256:
            raise ValueError("Structure source is neither the ChEMBL 37 archive nor the distributed ID/SMILES file")
        files["source_note"] = ("Scored from the distributed two-column chembl_id/SMILES file. Its chembl_id "
                                "and SMILES stream is identical to the ChEMBL 37 archive.")
    if files["rf_sha256"] != selection["artifact_sha256"][MODEL.name]:
        raise ValueError("Random forest checkpoint checksum mismatch")
    if files["rf_protocol_sha256"] != selection["protocol_sha256"]:
        raise ValueError("Model protocol checksum mismatch")
    return files


def open_source(path):
    """EBI 배포 아카이브(.gz)와 수업 배포 두 열 파일(.txt)을 모두 연다."""
    return gzip.open(path, "rb") if Path(path).suffix == ".gz" else open(path, "rb")


def stream_digest(source):
    """이 스크립트가 읽는 두 열만 이어 붙인 SHA-256. 파일 형식이 달라도 내용이 같으면 일치한다."""
    digest = hashlib.sha256()
    for rows, _ in chunks(source):
        for mol_id, smiles in rows:
            digest.update(mol_id.encode("ascii") + b"\t" + smiles.encode("ascii") + b"\n")
    return digest.hexdigest()


def chunks(source):
    with open_source(source) as handle:
        headers = handle.readline().rstrip(b"\r\n").split(b"\t")
        if headers[:2] not in ([b"chembl_id", b"canonical_smiles"], [b"chembl_id", b"smiles"]):
            raise ValueError("Unexpected structure source columns")
        rows = []
        digest = hashlib.sha256()
        for line in handle:
            fields = line.rstrip(b"\r\n").split(b"\t")
            if len(fields) < 2 or not fields[0] or not fields[1]:
                raise ValueError("Malformed chemical representation row")
            mol_id, smiles = fields[0], fields[1]
            rows.append((mol_id.decode("ascii"), smiles.decode("ascii")))
            digest.update(mol_id + b"\t" + smiles + b"\n")
            if len(rows) == SHARD_ROWS:
                yield rows, digest.hexdigest()
                rows = []
                digest = hashlib.sha256()
        if rows:
            yield rows, digest.hexdigest()


def initialize_worker():
    global Chem, Standardize, MurckoScaffold, GENERATOR, UNCHARGER, forest, REFERENCES, features, np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.MolStandardize import rdMolStandardize as Standardize
    from rdkit.Chem.Scaffolds import MurckoScaffold
    import numpy as np
    import joblib
    import select_features as features

    RDLogger.DisableLog("rdApp.*")
    UNCHARGER = Standardize.Uncharger()
    cfg = json.loads((EXPERIMENT / "model_protocol.json").read_text(encoding="utf-8"))["random_forest"]
    GENERATOR = rdFingerprintGenerator.GetMorganGenerator(radius=cfg["fingerprint_radius"],
                    fpSize=cfg["fingerprint_bits"], includeChirality=cfg["include_chirality"])
    forest = joblib.load(MODEL)
    forest.n_jobs = 1
    REFERENCES = features.make_reference_data()


def score_batch(rows):
    output, fingerprints, valid = [], [], []
    for molecule_id, smiles in rows:
        record = dict.fromkeys(FIELDS, "")
        record["molecule_id"] = molecule_id
        output.append(record)
        if not smiles:
            record["score_status"] = "missing_smiles"
            continue
        try:
            stage = "parse"
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or not mol.GetNumAtoms():
                record["score_status"] = "invalid_smiles"
                continue
            stage = "standardize"
            parent = Standardize.FragmentParent(mol)
            parent = UNCHARGER.uncharge(parent)
            Chem.SanitizeMol(parent)
            canonical = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
            record["smiles"] = canonical
            # The pilot model reparses each standardized SMILES before fingerprinting.
            stage = "canonical_parent"
            mol = Chem.MolFromSmiles(canonical)
            if mol is None or not mol.GetNumAtoms():
                record["score_status"] = "invalid_standardized_parent"
                continue
            stage = "fingerprint"
            fp = GENERATOR.GetFingerprintAsNumPy(mol)
        except (ValueError, RuntimeError, OverflowError) as exc:
            record["score_status"] = f"{stage}_error:{type(exc).__name__}"
            continue
        valid.append(record)
        fingerprints.append(fp)
        record["score_status"] = "scored"
        try:
            record["connectivity"] = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            core = MurckoScaffold.GetScaffoldForMol(mol)
            record["scaffold"] = Chem.MolToSmiles(core, canonical=True, isomericSmiles=False) or "ACYCLIC"
            record["chemical_scope"] = features.chemical_scope(mol)
            ref, near, nearest_id = features.similarity_features(mol, REFERENCES)
            record.update(bitopertin_similarity=ref, nearest_train_similarity=near, nearest_train_id=nearest_id)
        except (ValueError, RuntimeError, OverflowError) as exc:
            record["annotation_issue"] = type(exc).__name__
    if valid:
        scores = forest.predict(np.stack(fingerprints))
        if not np.isfinite(scores).all():
            raise ValueError("Forest returned nonfinite predictions")
        for record, score in zip(valid, scores, strict=True):
            record["predicted_pIC50"] = float(score)
    return output


def write_shard(index, rows, digest, signature_id, results):
    stem = f"score_{index:05}"
    destination = results / (stem + ".csv.gz")
    temp = results / (stem + f".{os.getpid()}.tmp")
    status_counts, annotation_issues = Counter(), Counter()
    with temp.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                                               compresslevel=1, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
            writer.writeheader()
            for offset in range(0, len(rows), MODEL_BATCH):
                output = score_batch(rows[offset:offset + MODEL_BATCH])
                writer.writerows(output)
                status_counts.update(r["score_status"] for r in output)
                annotation_issues.update(r["annotation_issue"] for r in output if r["annotation_issue"])
    os.replace(temp, destination)
    manifest = {"shard": index, "file": destination.name, "rows": len(rows),
                "input_digest": digest, "run_signature": signature_id,
                "first_id": rows[0][0], "last_id": rows[-1][0],
                "status_counts": dict(status_counts), "annotation_issues": dict(annotation_issues),
                "sha256": sha_file(destination)}
    json_atomic(results / (stem + ".json"), manifest)
    return manifest


def existing(index, count, digest, signature_id, results):
    marker = results / f"score_{index:05}.json"
    if not marker.is_file():
        return None
    data = json.loads(marker.read_text(encoding="utf-8"))
    blob = results / data["file"]
    if (data["rows"] == count and data["input_digest"] == digest
            and data["run_signature"] == signature_id and blob.is_file()
            and data["sha256"] == sha_file(blob)):
        return data
    return None


def run(source, results, workers):
    params = signature(source)
    signature_id = hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest()
    results.mkdir(parents=True, exist_ok=True)
    all_markers, pending = {}, set()
    total_done, started = 0, time.monotonic()

    def accept(record):
        nonlocal total_done
        all_markers[record["shard"]] = record
        total_done += record["rows"]
        if len(all_markers) <= 2 or len(all_markers) % 10 == 0:
            elapsed = time.monotonic() - started
            print(f"{len(all_markers)} complete shards; {total_done:,} input rows; wall {elapsed:.0f}s", flush=True)

    with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker) as pool:
        for index, (rows, digest) in enumerate(chunks(source)):
            cached = existing(index, len(rows), digest, signature_id, results)
            if cached is not None:
                accept(cached)
                continue
            pending.add(pool.submit(write_shard, index, rows, digest, signature_id, results))
            if len(pending) >= workers + 2:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for job in done:
                    accept(job.result())
        while pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for job in done:
                accept(job.result())
    ordered = [all_markers[i] for i in range(len(all_markers))]
    counts = Counter()
    issues = Counter()
    for record in ordered:
        counts.update(record["status_counts"])
        issues.update(record["annotation_issues"])
    if not ordered or sum(counts.values()) != total_done:
        raise AssertionError("Incomplete score set")
    manifest = {"release": "ChEMBL_37", "model": "RandomForest", "signature": params,
                "run_signature": signature_id, "source_rows": total_done, "scored": counts["scored"],
                "status_counts": dict(counts), "annotation_issues": dict(issues),
                "shard_rows": SHARD_ROWS, "shards": [{"file": r["file"], "rows": r["rows"], "sha256": r["sha256"]}
                                                     for r in ordered], "workers": workers}
    json_atomic(results / "score_manifest.json", manifest)
    print(f"Complete: {total_done:,} release rows, {counts['scored']:,} scored", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--workers", type=int, default=8)
    options = parser.parse_args()
    if options.workers < 1:
        parser.error("--workers must be positive")
    run(options.source, options.results, options.workers)
