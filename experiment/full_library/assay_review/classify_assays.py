"""Apply the human-reviewed release-37 assay decisions to the archived global search."""
import csv
import gzip
import hashlib
import json
from collections import Counter
from fetch_review import DIR, TARGET, csv_file


# The ChEMBL assay descriptions were inspected regardless of their annotated
# target, and original publications were checked where needed. A ratio qualifies
# only when the compound's own measured human GlyT1 endpoint enters the ratio.
CONFIRMED = {
    "CHEMBL1211224": ("direct_uptake", "Recombinant human GlyT1 expressed in CHO cells; radiolabelled glycine uptake.",
                       "https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL1211224.json"),
    "CHEMBL1034791": ("native_human_cell_uptake", "The source paper reports glycine uptake inhibition in human T98G cells for the GlyT1 inhibitor tetrapeptide series. The same group's characterization of this assay uses a selective GlyT1 inhibitor as control. This is an endogenous-cell uptake endpoint.",
                       "https://doi.org/10.1016/j.bmcl.2008.10.104 ; https://doi.org/10.1016/j.tetlet.2008.03.054"),
    "CHEMBL5731542": ("direct_uptake", "Human GlyT1c expressing recombinant CHO cells; the readout is glycine uptake.",
                       "https://patents.google.com/patent/US9586942B2/en"),
    "CHEMBL5731543": ("direct_human_GlyT1_assay", "The assay describes recombinant CHO cells expressing human GlyT1c and binding/uptake measurements. The assigned transferase is unrelated.",
                       "https://patents.google.com/patent/US9586945B2/en"),
    "CHEMBL5731811": ("direct_binding", "Radioligand binding to recombinant CHO membranes expressing human GlyT1c. The assigned glycosyltransferase is unrelated.",
                       "https://patents.google.com/patent/US9656955B2/en"),
}
for assay in ["CHEMBL864593", "CHEMBL1007114", "CHEMBL1639754", "CHEMBL4219903"]:
    CONFIRMED[assay] = ("derived_human_selectivity_ratio", "The recorded compound-specific selectivity measure compares human GlyT1 and human GlyT2. This establishes testing at human GlyT1 without using the ratio as an activity label.",
                        f"https://www.ebi.ac.uk/chembl/api/data/assay/{assay}.json")
for assay in ["CHEMBL1639790", "CHEMBL3268914"]:
    CONFIRMED[assay] = ("derived_exposure_to_human_GlyT1_ratio", "The assay explicitly divides the compound's rat brain exposure by its human GlyT1 EC50. The ratio supplies prior-test evidence; it is not a GlyT1 potency label.",
                        f"https://www.ebi.ac.uk/chembl/api/data/assay/{assay}.json")


def verdict(r):
    assay, target = r["assay_chembl_id"], r["target_chembl_id"]
    if assay in CONFIRMED:
        return ("confirmed_human_GlyT1", *CONFIRMED[assay])
    url = f"https://www.ebi.ac.uk/chembl/api/data/assay/{assay}.json"
    if assay in ("CHEMBL680371", "CHEMBL1116235", "CHEMBL2175929", "CHEMBL1764443"):
        reason = ("The text names GlyT1c without the source species; target metadata map to rat." if assay=="CHEMBL680371" else
                  "The description reports generic glycine transporter binding without establishing human GlyT1.")
        return "uncertain", "insufficient_subtype_or_species", reason, url
    if assay in ("CHEMBL4319728", "CHEMBL3530096"):
        return "excluded", "gene_expression", "Gene-expression change is the endpoint, not functional activity or binding of human GlyT1.", url
    if target == "CHEMBL3060" or target == "CHEMBL3195" or assay in ("CHEMBL844476","CHEMBL844477","CHEMBL844478"):
        return "excluded", "other_transporter", "The reported endpoint concerns GlyT2 or a comparator to GlyT2; no compound-specific human GlyT1 measurement is established.", url
    if r["assay_organism"] not in ("", "Homo sapiens") and "human" not in r["description"].lower():
        return "excluded", "nonhuman_context", "Nonhuman target/cells/tissues or animal exposure/occupancy; the description does not specify testing human GlyT1.", url
    if target in ("CHEMBL2073715","CHEMBL2073665","CHEMBL4680044","CHEMBL3769293","CHEMBL612558"):
        return "excluded", "different_readout_or_target", "Glycine is a substrate, competitor or component of an assay for a different transporter or cell-uptake endpoint.", url
    raise ValueError("Unreviewed noncanonical assay: " + assay + " " + r["description"])


def main():
    manifest=json.loads((DIR/"assay_search_manifest.json").read_text(encoding="utf-8"))
    frozen=DIR/"assay_search.csv.gz"
    if hashlib.sha256(frozen.read_bytes()).hexdigest()!=manifest["file_sha256"]:
        raise ValueError("Assay search snapshot changed")
    with gzip.open(frozen,"rt",encoding="utf-8",newline="") as h:
        records=[r for r in csv.DictReader(h) if r["target_chembl_id"]!=TARGET]
    rows=[]
    for r in records:
        v,kind,reason,source=verdict(r)
        rows.append(dict(assay_id=r["assay_chembl_id"],target_chembl_id=r["target_chembl_id"],
                         document_id=r["document_chembl_id"],assay_organism=r["assay_organism"],
                         verdict=v,measurement_kind=kind,reason=reason,source=source,description=r["description"]))
    if {r["assay_id"] for r in rows if r["verdict"]=="confirmed_human_GlyT1"} != set(CONFIRMED):
        raise ValueError("Confirmed assay absent from search")
    csv_file(DIR/"reviewed_assays.csv",list(rows[0]),rows)
    print(dict(Counter(r["verdict"] for r in rows)))


if __name__=="__main__":
    main()
