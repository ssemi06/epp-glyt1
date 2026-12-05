"""Freeze the human SLC6A9 PubChem target index and measured compound assay records."""
from datetime import datetime, timezone
import gzip
from hashlib import sha256
import json
from pathlib import Path
import time

import requests


HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
ELINK = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=gene&db=pcassay&id=6536&retmode=json"
HUMAN_RNAI_SCREENS = {
    1904, 624099, 651810, 651811, 743121, 743454, 1117281, 1117357, 1159506,
    1159578, 1159584, 1224830, 1508588,
}


def fetch_snapshot():
    RAW.mkdir(exist_ok=True)
    manifest = HERE / "sources.json"
    records = json.loads(manifest.read_text("utf8")) if manifest.exists() else {}
    session = requests.Session()

    def get(name, url):
        path = RAW / (name + ".gz")
        if name in records:
            data = gzip.decompress(path.read_bytes())
            if records[name]["url"] != url or sha256(data).hexdigest() != records[name]["sha256_uncompressed"]:
                raise ValueError(f"Snapshot URL or hash differs: {name}")
            return data
        for attempt in range(5):
            try:
                response = session.get(url, timeout=95)
                response.raise_for_status()
                break
            except requests.RequestException:
                if attempt == 4:
                    raise
                time.sleep(2**attempt)
        data = response.content
        path.write_bytes(gzip.compress(data, mtime=0))
        records[name] = dict(url=url, utc=datetime.now(timezone.utc).isoformat(),
                             sha256_uncompressed=sha256(data).hexdigest())
        manifest.write_text(json.dumps(records, indent=2) + "\n", encoding="utf8")
        time.sleep(0.32)
        return data

    genes = json.loads(get("gene.json", PUG + "/assay/target/geneid/6536/aids/JSON"))["IdentifierList"]["AID"]
    protein = json.loads(get("protein.json", PUG + "/assay/target/accession/P48067/aids/JSON"))["IdentifierList"]["AID"]
    entrez = json.loads(get("entrez.json", ELINK))["linksets"][0]["linksetdbs"]
    links = next(el["links"] for el in entrez if el["linkname"] == "gene_pcassay_alltarget_list")
    aids = sorted(set(genes) | set(protein) | set(map(int, links)))
    summaries = []
    for start in range(0, len(aids), 10):
        batch = aids[start:start+10]
        ids = ",".join(map(str, batch))
        rows = json.loads(get(f"summaries_{batch[0]}.json", f"{PUG}/assay/aid/{ids}/summary/JSON"))["AssaySummaries"]["AssaySummary"]
        if set(batch) != {r["AID"] for r in rows}:
            raise ValueError(f"Incomplete summaries for {ids}")
        summaries.extend(rows)
    for row in summaries:
        aid = row["AID"]
        if aid in HUMAN_RNAI_SCREENS:
            continue
        get(f"data_{aid}.csv", f"{PUG}/assay/aid/{aid}/CSV")
    get("ssr103800_structure.json", PUG + "/compound/cid/53316381/property/SMILES,InChIKey,Title/JSON")
    get("ssr103800_reference.json",
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A18621075%20AND%20SRC%3AMED&format=json&resultType=core")
    print(f"Cached {len(aids)} assay summaries and {len(aids)-len(HUMAN_RNAI_SCREENS)} compound result tables", flush=True)


if __name__ == "__main__":
    fetch_snapshot()
