"""Reproduce the wild-type human radiolabeled-glycine uptake reference table."""
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path
from xml.etree import ElementTree


HERE = Path(__file__).resolve().parent


def snapshot(filename, sha256):
    blob = (HERE / filename).read_bytes()
    if filename.endswith(".gz"):
        blob = gzip.decompress(blob)
    if hashlib.sha256(blob).hexdigest() != sha256:
        raise ValueError(f"Unexpected source: {filename}")
    return blob


def main():
    bioc = json.loads(snapshot("li_2025_bioc.json.gz",
                       "19c43ce7daa64cd2b47731bf18abc1837659b809f535aacf7fd2ca0b3c8f56d9"))
    pmid = ElementTree.fromstring(snapshot("jar_2003_pubmed.xml.gz",
                                  "2b5f9861540fdddbbeb65033364b91de3b4b747c65277eb8b536b009aa69332b"))
    pubchem = json.loads(snapshot("reference_pubchem.json",
                          "fec08bd0756d16dfdfb8533bc918ad7a54cdc5b1563a890cc10b486b0b012b75"))
    smiles = {row["CID"]: row["SMILES"] for row in pubchem["PropertyTable"]["Properties"]}
    passages = bioc[0]["documents"][0]["passages"]
    captions = {p["infons"]["id"]: p["text"] for p in passages if p["infons"].get("type") == "fig_caption"}
    records = []

    def add(source, record, cid, doc, assay, nM):
        records.append([source, record, f"CID{cid}", doc, assay, smiles[cid], f"{nM:g}"])

    # The first of each explicitly ordered series is the wild-type human GlyT1 measurement.
    figs = [("Fig2", "Fig2g", 1088, "sarcosine", "GlyT1, G319ST1, GlyT2 and S479GT2"),
            ("Fig3", "Fig3f", 155259577, "iclepertin", "WT and L422T")]
    for fig, panel, cid, compound, ordered_targets in figs:
        caption = captions[fig]
        if compound not in caption or "[3H]glycine uptake" not in caption:
            raise ValueError(f"Unexpected assay description in {fig}")
        match = re.search(r"The IC50 values of " + re.escape(ordered_targets) +
                          r" are ([0-9.]+)\s*±\s*[0-9.]+\s*([μµ]M|nM)", caption)
        if match is None:
            raise ValueError(f"Could not identify the WT value in {fig}")
        value, unit = match.groups()
        add("Li2025", panel, cid, "10.1038/s41467-025-57613-z", "WT_GlyT1_HEK293F",
            float(value) * (1 if unit == "nM" else 1000))

    abstract = pmid.findtext(".//AbstractText")
    if pmid.findtext(".//PMID") != "12963052":
        raise ValueError("Unexpected PubMed record")
    start = abstract.index("sarcosine, ALX-5407, and Org-24598")
    segment = abstract[start:abstract.index("respectively", start)]
    values = re.findall(r"([0-9.]+)\+/-[0-9.]+\s*(microM|nM)", segment)
    if len(values) != 3 or "[14C]glycine uptake" not in segment:
        raise ValueError("Could not extract the three JAR glycine uptake IC50s")
    for (compound, cid), (value, unit) in zip([("sarcosine", 1088), ("ALX-5407", 6604909),
                                               ("Org24598", 5311285)], values):
        add("JAR2003", compound, cid, "PMID12963052", "JAR_14C",
            float(value) * (1000 if unit == "microM" else 1))

    with (HERE / "reference_uptake.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["source", "record", "molecule_id", "document_id", "assay_id", "smiles", "nM"])
        writer.writerows(records)


if __name__ == "__main__":
    main()
