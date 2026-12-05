"""Project every record of the published ADMET-AI DrugBank reference into screening input."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
COMMIT = "c65bf0418e19c65d7228f9e40da5d0152aade756"
REPO = "https://github.com/swansonk14/admet_ai"
RAW_URL = f"https://raw.githubusercontent.com/swansonk14/admet_ai/{COMMIT}/admet_ai/resources/data/drugbank_approved.csv"
UPSTREAM_SHA256 = "85ebf5960916a2410ca979e4c5a8c8c5d29d4d71bac5d70b9c336f9b847de40b"


def prepare(source: Path | None, out_dir: Path) -> None:
    if source is None:
        with urlopen(RAW_URL, timeout=60) as response:
            data = response.read()
    else:
        # A Windows Git checkout may expand the original LF line endings to CRLF.
        data = source.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(data).hexdigest() != UPSTREAM_SHA256:
        raise ValueError("The reference CSV differs from the pinned public release.")

    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8"), newline="")))
    output = io.StringIO(newline="")
    fields = ["source_id", "name", "raw_smiles", "drugbank_ids", "atc"]
    writer = csv.DictWriter(output, fields, lineterminator="\n")
    writer.writeheader()
    identifiers = set()
    structures = set()
    alias_rows = 0
    for row in rows:
        source_id = row["id"].split(";")[0]
        if not re.fullmatch(r"DB\d{5}", source_id) or source_id in identifiers:
            raise ValueError(f"Invalid or duplicate first-listed DrugBank ID {source_id!r}.")
        if not row["smiles"] or not row["name"]:
            raise ValueError(f"Missing SMILES or drug name for {source_id}.")
        identifiers.add(source_id)
        structures.add(row["smiles"])
        alias_rows += ";" in row["id"]
        writer.writerow(dict(source_id=source_id, name=row["name"], raw_smiles=row["smiles"],
                             drugbank_ids=row["id"], atc=row["atc"]))

    raw_csv = output.getvalue().encode("utf-8")
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "drugbank_approved.csv.gz"
    with csv_path.open("wb") as file, gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as gz:
        gz.write(raw_csv)
    if gzip.decompress(csv_path.read_bytes()) != raw_csv:
        raise ValueError("The screening input failed gzip round-trip verification.")

    manifest = {
        "cohort": "DrugBank v5.1.14 approved reference distributed with ADMET-AI v2",
        "release_record": "https://doi.org/10.5281/zenodo.18673143",
        "drugbank_release": "https://go.drugbank.com/releases/5-1-14",
        "attribution": "DrugBank and the ADMET-AI authors (Kyle Swanson et al.)",
        "access": "Public versioned ADMET-AI research software reference CSV. DrugBank documents separate terms for its database releases. The ADMET-AI software MIT license alone does not establish an unrestricted license for third-party data.",
        "software_license": f"{REPO}/blob/{COMMIT}/LICENSE.txt",
        "source_commit": COMMIT,
        "source_url": RAW_URL,
        "source_sha256": UPSTREAM_SHA256,
        "source_bytes": len(data),
        "upstream_selection_code": f"{REPO}/blob/{COMMIT}/scripts/get_drugbank_approved.py",
        "upstream_selection": "DrugBank entries carrying the approved group and a SMILES property. The authors deduplicated the initial SMILES, removed RDKit-unparseable entries and canonicalized SMILES. Drugs may have other status groups. This reference does not certify current regulatory approval, jurisdiction or indication.",
        "local_selection": "All published CSV rows in original order. source_id is the first DrugBank identifier listed per row. drugbank_ids preserves the full original field including secondary and salt identifiers. raw_smiles is the published SMILES.",
        "source_rows": len(rows),
        "export_rows": len(identifiers),
        "unique_first_listed_drugbank_ids": len(identifiers),
        "unique_published_smiles": len(structures),
        "rows_with_secondary_identifiers": alias_rows,
        "output": csv_path.name,
        "uncompressed_output_sha256": hashlib.sha256(raw_csv).hexdigest(),
        "compressed_output_sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    }
    (out_dir / "source_manifest.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    print(f"Wrote {len(identifiers):,} of {len(rows):,} reference rows to {csv_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Optional local copy of the pinned CSV (LF or Git CRLF).")
    parser.add_argument("--out-dir", type=Path, default=HERE)
    args = parser.parse_args()
    prepare(args.source, args.out_dir)
