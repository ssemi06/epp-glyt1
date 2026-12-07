"""Join the JAR uptake assay to the named examples in US9045445B2.

Default mode reuses the archived output of OPSIN. --opsin-jar reproduces
that output locally with OPSIN and Java. No fitting or activity selection.
"""
import argparse
import csv
import gzip
import hashlib
import re
import subprocess
from collections import Counter
from pathlib import Path

from bs4 import BeautifulSoup
from rdkit import Chem
from rdkit.Chem import Descriptors


HERE = Path(__file__).resolve().parent
HTML_DIGEST = "f101824cf328dc9be0d47ce6d2da8ca3a3270059d0587ca3713012ee53715bfb"
OPSIN_DIGEST = "300f6635384eb0971c5c9814cadd8de7f68c12d8e646650e1253a4056d8caf45"


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def numeric_rows(soup, table_id):
    tables = soup.find(id=table_id).select("table")
    body = max(tables, key=lambda table: len(table.select("tr")))
    rows = {}
    for tr in body.select("tr"):
        cells = tr.find_all("td", recursive=False)
        if cells and cells[0].get_text(strip=True).isdigit():
            index = int(cells[0].get_text(strip=True))
            if index in rows:
                raise ValueError(f"Duplicate example {index} in {table_id}")
            rows[index] = cells
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--opsin-jar", type=Path)
    args = parser.parse_args()
    raw = gzip.decompress((HERE / "US9045445B2.html.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != HTML_DIGEST:
        raise ValueError("The archived US9045445B2 source has changed.")
    soup = BeautifulSoup(raw, "lxml")
    structures = numeric_rows(soup, "TABLE-US-00001")
    activities = numeric_rows(soup, "TABLE-US-00002")
    if set(structures) != set(range(1, 286)) or set(activities) != set(range(1, 284)):
        raise ValueError("Unexpected patent table example numbers.")
    examples = []
    for i, cells in structures.items():
        name = cells[1].get_text(" ", strip=True)
        # Only remove the salt suffix and typesetting whitespace inside a name.
        parent_name = re.sub(r"\s+Hydrochloride$", "", name, flags=re.I)
        opsin_name = "".join(parent_name.split())
        spectral = cells[3].get_text(" ", strip=True)
        positive_ion = re.search(r"MS\s*\((?:ESI|APCI|DUIS)\s*\+\s*\)\s*(?:m\s*/\s*[z2]\s*[:=]?\s*)?(\d+(?:\.\d+)?)", spectral, re.I)
        value = activities[i][1].get_text(strip=True).replace(",", "") if i in activities else ""
        if value and not value.isdigit():
            raise ValueError(f"Unexpected GlyT1 concentration for example {i}: {value}")
        examples.append(dict(record=i, name=name, opsin_name=opsin_name,
                             drawing=cells[2].find("img")["src"], nM=value,
                             positive_ms=positive_ion.group(1) if positive_ion else ""))

    cache = HERE / "opsin_structures.csv"
    if args.opsin_jar:
        if hashlib.sha256(args.opsin_jar.read_bytes()).hexdigest() != OPSIN_DIGEST:
            raise ValueError("Use the official OPSIN 2.10.0 CLI JAR.")
        names = [row["opsin_name"] for row in examples]
        proc = subprocess.run([args.java, "-Dfile.encoding=UTF-8", "-jar", str(args.opsin_jar), "-osmi"],
                              input="\n".join(names) + "\n", text=True, encoding="utf-8",
                              capture_output=True, check=True)
        smiles = proc.stdout.splitlines()
        if len(smiles) != len(names):
            raise ValueError(f"Expected {len(names)} OPSIN outputs, obtained {len(smiles)}")
        write_csv(cache, [dict(record=row["record"], opsin_name=row["opsin_name"], smiles=s)
                          for row, s in zip(examples, smiles)])
    with cache.open(encoding="utf-8", newline="") as stream:
        named = {int(row["record"]): row for row in csv.DictReader(stream)}
    records = []
    for row in examples:
        parsed = named[row["record"]]
        if parsed["opsin_name"] != row["opsin_name"]:
            raise ValueError(f"Cached structure name mismatch at {row['record']}")
        smiles = parsed["smiles"].strip()
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        mass = Descriptors.ExactMolWt(mol) + 1.00727647 if mol is not None else None
        if not row["nM"]:
            status = "no_uptake_result"
        elif mol is None:
            status = "unresolved_structure_name"
        elif not row["positive_ms"]:
            status = "no_verifiable_positive_ion"
        elif abs(mass - float(row["positive_ms"])) > 0.55:
            status = "positive_ion_mismatch"
        else:
            status = "included"
        row.update(smiles=smiles, calculated_MH=round(mass, 4) if mass is not None else "", status=status)
        if status == "included":
            records.append(dict(source="US9045445B2", record=row["record"],
                                molecule_id=f"US9045445B2-{row['record']}", document_id="US9045445B2",
                                assay_id="US9045445B2_JAR_table2", smiles=Chem.MolToSmiles(mol), nM=row["nM"]))
    write_csv(HERE / "patent_example_audit.csv", examples)
    write_csv(HERE / "patent_uptake.csv", records)
    print(Counter(row["status"] for row in examples))


if __name__ == "__main__":
    main()
