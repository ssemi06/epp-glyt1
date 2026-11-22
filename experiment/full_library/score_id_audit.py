"""Compare every input ChEMBL release ID with the scored row at the same position."""
import csv
import gzip
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def main():
    source = ROOT / "chembl_37_chemreps.txt.gz"
    manifest = json.loads((RESULTS / "score_manifest.json").read_text(encoding="utf-8"))
    release_ids, score_ids = hashlib.sha256(), hashlib.sha256()
    total = 0
    with gzip.open(source, "rb") as raw:
        if raw.readline().split(b"\t", 1)[0] != b"chembl_id":
            raise ValueError("Unexpected source header")
        for shard in manifest["shards"]:
            path = RESULTS / shard["file"]
            marker = json.loads(path.with_suffix("").with_suffix(".json").read_text(encoding="utf-8"))
            digest = hashlib.sha256()
            count = 0
            with gzip.open(path, "rt", encoding="utf-8", newline="") as scores:
                records = csv.reader(scores)
                if next(records)[0] != "molecule_id":
                    raise ValueError(f"Unexpected output header in {path.name}")
                for row in records:
                    line = raw.readline()
                    if not line:
                        raise ValueError("More score IDs than source IDs")
                    input_id, smiles, _ = line.split(b"\t", 2)
                    score_id = row[0].encode("ascii")
                    if input_id != score_id:
                        raise ValueError(f"Release ID order diverges at data row {total + count + 1}")
                    digest.update(input_id + b"\t" + smiles + b"\n")
                    release_ids.update(input_id + b"\n")
                    score_ids.update(score_id + b"\n")
                    count += 1
            if count != shard["rows"] or digest.hexdigest() != marker["input_digest"]:
                raise ValueError(f"Raw input checksum or count differs for {path.name}")
            total += count
        if raw.readline():
            raise ValueError("More release IDs than score rows")
    if total != manifest["source_rows"] or release_ids.digest() != score_ids.digest():
        raise ValueError("Release and score IDs differ")
    audit = {"release": "ChEMBL_37", "source": source.name, "score_shards": len(manifest["shards"]),
             "ordered_ids_verified": total, "ordered_id_mismatches": 0,
             "raw_id_smiles_shard_digests_verified": len(manifest["shards"]),
             "source_id_stream_sha256": release_ids.hexdigest(),
             "scored_id_stream_sha256": score_ids.hexdigest()}
    destination = ROOT / "score_id_audit.json"
    temporary = destination.with_suffix(".tmp")
    temporary.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    temporary.replace(destination)
    print(f"Exact match on all {total:,} release ID positions and {len(manifest['shards'])} input checksums.")


if __name__ == "__main__":
    main()
