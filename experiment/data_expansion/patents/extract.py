"""Read the primary patent tables and match the human assay to BindingDB example structures."""

import csv
import gzip
import hashlib
import json
import re
from decimal import Decimal
from pathlib import Path
from urllib.request import Request, urlopen

from bs4 import BeautifulSoup

OUT = Path(__file__).resolve().parent
RAW = OUT / "raw"
BI = "https://patents.google.com/patent/US9233953B2/en"
WO = "https://patents.google.com/patent/WO2015055698A1/en"
ROCHE = "https://patents.google.com/patent/EP2470498B1/en"
ENTRY = "https://www.bindingdb.org/rwd/jsp/dbsearch/PrimarySearch_ki.jsp?entryid=7549&tag=entry"


def read_page(name, url, sources):
    path = RAW / (name + ".html.gz")
    if path.exists():
        raw = gzip.decompress(path.read_bytes())
    else:
        with urlopen(Request(url, headers={"User-Agent": "GlyT1-course-source-review/1.0"}), timeout=45) as response:
            raw = response.read()
        path.write_bytes(gzip.compress(raw, mtime=0))
    sources[name] = {"url": url, "sha256_uncompressed": hashlib.sha256(raw).hexdigest()}
    return BeautifulSoup(raw, "html.parser")


def save_csv(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def primary_table(page):
    table = page.select_one("#TABLE-US-00003")
    caption = table.get_text(" ", strip=True)
    if "IC50 [nM]" not in caption or "low solubility" not in caption:
        raise ValueError("Review the concentration unit and qualification in the original table")
    result = {}
    for tr in table.select("tr"):
        cells = [td.get_text(" ", strip=True) for td in tr.select("td")]
        if len(cells) == 3 and cells[1].isdigit():
            example = int(cells[1])
            value = re.fullmatch(r"(\d+)(\*?)", cells[2])
            if example in result or value is None:
                raise ValueError(cells)
            result[example] = (int(value[1]), bool(value[2]))
    return result


def wipo_table(page):
    rows = {}
    for i in range(243, 324):
        text = page.select_one(f"#p{i:04}").get_text(" ", strip=True).split("Example number")[0]
        tokens = text.split()
        if len(tokens) not in (2, 4):
            raise ValueError(tokens)
        for number, value in zip(tokens[::2], tokens[1::2], strict=True):
            if int(number) in rows:
                raise ValueError(number)
            rows[int(number)] = (int(value.rstrip("*")), value.endswith("*"))
    return rows


def main():
    RAW.mkdir(exist_ok=True)
    sources = {}
    us = read_page("US9233953B2", BI, sources)
    wo = read_page("WO2015055698A1", WO, sources)
    if "human SK-N-MC cells" not in us.get_text(" ", strip=True):
        raise ValueError("Could not locate the cell system")
    grant = us.get_text(" ", strip=True)
    for statement in ("The absolute configuration of Example 74 is R", "the absolute configuration of Example 75 is S"):
        if statement not in grant:
            raise ValueError("Review the example-specific absolute configuration in the primary grant")
    values = primary_table(us)
    if set(values) != set(range(1, 162)) or values != wipo_table(wo):
        raise ValueError("Paired US and WO activity tables disagree")
    ligands = []
    for start in (0, 50, 100, 150):
        page = read_page(f"entry7549_{start}", ENTRY + f"&startPg={start}&Increment=50", sources)
        for a in page.select("a.big[href*=monomerid]"):
            names = list(re.finditer(r"US9233953,\s*(\d+)", str(a.next_sibling)))
            group = a.parent.parent
            smiles = re.fullmatch(r"setClipboard\('(.*)'\)", a.parent.select_one("button")["onclick"])[1]
            score = group.select_one("span.big").get_text(" ", strip=True).replace("\xa0", " ")
            if not names or "glycine transporter 1" not in group.get_text(" ", strip=True):
                raise ValueError(str(a))
            reported = Decimal(re.fullmatch(r"IC50:\s*([0-9.,E+\-]+)\s*nM", score)[1].replace(",", ""))
            quantum = Decimal(1).scaleb(reported.as_tuple().exponent)
            matches = [int(n[1]) for n in names
                       if Decimal(values[int(n[1])][0]).quantize(quantum) == reported]
            if len(matches) != 1:
                raise ValueError((names, reported, matches))
            example = matches[0]
            ligands.append({"example": example, "bindingdb_id": a.get_text(strip=True),
                            "bindingdb_aliases": str(a.next_sibling), "source_smiles": smiles,
                            "bindingdb_display_nM": str(reported),
                            "uptake_ic50_nM": values[example][0], "low_solubility_flag": values[example][1]})
    if sorted(row["example"] for row in ligands) != sorted(values):
        raise ValueError("Incomplete BindingDB matching")
    save_csv("bi_examples.csv", sorted(ligands, key=lambda r: r["example"]))

    roche = read_page("EP2470498B1", ROCHE, sources)
    if not re.search(r"transfected with mGlyT-1b cDNA", roche.get_text(" ", strip=True), re.I):
        raise ValueError("Review the nonhuman assay annotation")
    mouse_table = next(t for t in roche.select("table") if "IC 50 data" in t.get_text(" ", strip=True))
    mouse = []
    for row in mouse_table.select("tr")[1:]:
        cells = [c.get_text(" ", strip=True) for c in row.select("td")]
        for ex, val in zip(cells[::2], cells[1::2], strict=True):
            if ex:
                mouse.append({"example": int(ex), "mGlyT1b_ic50_uM": float(val)})
    if not mouse or len(set(row["example"] for row in mouse)) != len(mouse):
        raise ValueError("Incomplete mouse table")
    save_csv("roche_mouse_examples.csv", mouse)
    (OUT / "sources.json").write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")
    print(f"Matched {len(ligands)} human measurements; inventor solubility flags: {sum(r['low_solubility_flag'] for r in ligands)}. Roche mouse examples: {len(mouse)}.")


if __name__ == "__main__":
    main()
