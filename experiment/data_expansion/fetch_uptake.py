"""Capture quality and variant flags for the two reviewed human uptake assays with exact IC50s."""

import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import pandas as pd

OUT = Path(__file__).resolve().parent
REVIEW = OUT.parent / "full_library/assay_review"
BASE = "https://www.ebi.ac.uk/chembl/api/data"
ASSAYS = ["CHEMBL1034791", "CHEMBL1211224"]
URL = BASE + "/activity.json?assay_chembl_id__in=" + ",".join(ASSAYS) + "&order_by=activity_id&limit=100"


def main():
    data = OUT / "uptake_activities.json.gz"
    if not data.exists():
        version_url = BASE + "/status.json"
        with urlopen(version_url, timeout=40) as response:
            release = json.load(response)["chembl_db_version"]
        if release != "ChEMBL_37":
            raise ValueError("The reviewed assay mapping is for ChEMBL 37")
        with urlopen(URL, timeout=45) as response:
            raw = response.read()
        response = json.loads(raw)
        if response["page_meta"]["next"] or len(response["activities"]) != response["page_meta"]["total_count"]:
            raise ValueError("Incomplete uptake assay snapshot")
        data.write_bytes(gzip.compress(raw, mtime=0))
    rows = pd.DataFrame(json.loads(gzip.decompress(data.read_bytes()))["activities"])
    rows = rows.rename(columns={"assay_chembl_id": "assay_id", "molecule_chembl_id": "molecule_id"})
    frozen = pd.read_csv(REVIEW / "extra_glyt1_activities.csv.gz", keep_default_na=False)
    expected = frozen[frozen.assay_id.isin(ASSAYS)].set_index("activity_id").sort_index()
    actual = rows.set_index("activity_id").sort_index().fillna("")
    for field in expected.columns:
        if field == "standard_value":
            pd.testing.assert_series_equal(pd.to_numeric(actual[field]), pd.to_numeric(expected[field]), check_dtype=False)
        else:
            pd.testing.assert_series_equal(actual[field], expected[field], check_dtype=False)
    info = {"release": "ChEMBL_37", "url": URL, "rows": len(actual),
            "assays": ASSAYS, "sha256": hashlib.sha256(data.read_bytes()).hexdigest()}
    (OUT / "uptake_source.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    print(f"Reconciled {len(actual)} records with the original assay review")


if __name__ == "__main__":
    main()
