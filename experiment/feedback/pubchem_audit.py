"""Cross-check the three selected structures, their PubChem assays and registry identifiers."""
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen
from rdkit import Chem


HERE = Path(__file__).resolve().parent
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PATTERNS = {
    "glycine_transporter": r"\b(?:gly[ -]?t[ -]?[12][abc]?|slc6a[59]|glycine\s+(?:(?:re)?uptake|transport(?:er)?s?|symport(?:er)?)|glycinergic|glycine\s+re-?uptake)\b|\btransport\s+of\s+glycine\b",
    "porphyrin_or_erythroid": r"\b(?:(?:proto)?porphyri[an]\w*|pp[ -]?ix|epp|erythro(?:poietic|poiesis|blasts?|cytes?)|erythroid|ferrochelatase|fech|alas2|reticulocytes?)\b",
    "photosensitivity": r"\b(?:photo(?:sensitivity|sensitive|toxicity)|light[- ]induced\s+pain)\b",
    "broad_context": r"\b(?:glycine|red blood cells?|k-?562|heme biosynth\w*)\b",
}
# These assessments refer to the specific matching text, not to an inactive transporter result.
CONTEXT_REVIEW = {
    1159524: ("glycine", "Glycine appears in a description of a codon during translation."),
    1347131: ("glycine", "Glycine appears in a description of a codon during translation."),
    1745856: ("glycine", "Glycine appears in a description of a codon during translation."),
    1745857: ("glycine", "Glycine appears in a description of a codon during translation."),
    1347417: ("red blood cells", "Erythrocytes are host cells in a parasite growth assay. The endpoint is parasite growth."),
}


def accession_tokens(value):
    return {s.split(".")[0].split("-")[0] for s in re.findall(r"[A-Za-z0-9_]+(?:[.-]\d+)?", value.upper())}


def main():
    sources = []

    def fetch(url, params=None):
        if params:
            url += "?" + urlencode(params)
        for attempt in range(4):
            try:
                with urlopen(url, timeout=90) as response:
                    data = response.read()
                break
            except (HTTPError, URLError, TimeoutError) as exc:
                if attempt == 3 or (isinstance(exc, HTTPError) and exc.code not in {429, 500, 502, 503, 504}):
                    if isinstance(exc, HTTPError):
                        raise RuntimeError(f"{url}: {exc.code}, {exc.read()[:300]}") from exc
                    raise
                time.sleep(2**attempt)
        sources.append({"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                        "sha256": hashlib.sha256(data).hexdigest()})
        return data

    genes = {}
    proteins = {}
    for uniprot in ["P48067", "Q9Y345"]:
        record = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{uniprot}.json"))
        gene = record["genes"][0]["geneName"]["value"]
        if gene not in ("SLC6A9", "SLC6A5") or record["organism"]["taxonId"] != 9606:
            raise ValueError(f"Unexpected target for {uniprot}")
        ids = {uniprot, *record.get("secondaryAccessions", [])}
        for x in record["uniProtKBCrossReferences"]:
            if x["database"] == "RefSeq":
                ids.add(x["id"].split(".")[0])
            if x["database"] == "EMBL":
                ids.update(v["value"].split(".")[0] for v in x.get("properties", []) if v["key"] == "ProteinId")
            if x["database"] == "GeneID":
                genes[x["id"]] = gene
        proteins[gene] = ids - {"-"}
    if set(genes) != {"6536", "9152"}:
        raise ValueError(f"Unexpected tested human targets: {genes}")

    with (HERE.parent / "full_library/selection/representatives.csv").open(encoding="utf8") as file:
        representatives = list(csv.DictReader(file))
    summary_rows = []
    coverage = []
    for row in representatives:
        chid = row["molecule_id"]
        ch_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{chid}.json"
        ch = json.loads(fetch(ch_url))["molecule_structures"]
        key = ch["standard_inchi_key"]
        prop_url = f"{PUG}/compound/inchikey/{key}/property/InChIKey,InChI,SMILES,IUPACName/JSON"
        props, = json.loads(fetch(prop_url))["PropertyTable"]["Properties"]
        cid = props["CID"]
        if (Chem.MolToInchi(Chem.MolFromSmiles(row["smiles"])) != props["InChI"] or
            ch["standard_inchi"] != props["InChI"] or key != props["InChIKey"] or
            Chem.MolToInchiKey(Chem.MolFromSmiles(props["SMILES"])) != key):
            raise ValueError(f"Non-identical ChEMBL/PubChem structure {chid} {cid}")
        summaries_url = f"{PUG}/compound/cid/{cid}/assaysummary/CSV"
        raw = fetch(summaries_url)
        assays = list(csv.DictReader(io.StringIO(raw.decode("utf8"))))
        if not assays or any(int(r["CID"]) != cid for r in assays):
            raise ValueError(f"Bad assay summary for CID {cid}")
        summary_rows.extend(dict(molecule_id=chid, **r) for r in assays)
        synonyms_url = f"{PUG}/compound/cid/{cid}/synonyms/JSON"
        synonyms = json.loads(fetch(synonyms_url))["InformationList"]["Information"][0]["Synonym"]
        # The registry parser rejects long nested systematic names; use exact identifiers and simple aliases.
        terms = sorted({chid, key} | {s for s in synonyms if re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9-]{2,34}", s)})
        registry_url = "https://clinicaltrials.gov/api/v2/studies"
        trials, trial_queries = {}, []
        for start in range(0, len(terms), 4):
            query = " OR ".join(f'"{s}"' for s in terms[start:start+4])
            ct = json.loads(fetch(registry_url, {"query.term": query, "countTotal": "true", "pageSize": 100,
                                                 "fields": "NCTId,BriefTitle,InterventionName"}))
            if ct.get("nextPageToken") or len(ct["studies"]) != ct["totalCount"]:
                raise ValueError("Review all registry matches before interpreting the trial count")
            trial_queries.append(sources[-1]["url"])
            for item in ct["studies"]:
                trials[item["protocolSection"]["identificationModule"]["nctId"]] = item
        coverage.append({"molecule_id": chid, "pubchem_cid": cid, "standard_inchikey": key,
                         "standard_inchi": ch["standard_inchi"], "pubchem_smiles": props["SMILES"],
                         "chembl_smiles": ch["canonical_smiles"], "exact_standard_inchi_match": True,
                         "iupac_name": props["IUPACName"], "pubchem_synonyms": synonyms,
                         "chembl_molecule_url": ch_url, "pubchem_properties_url": prop_url,
                         "pubchem_assay_summary_url": summaries_url, "pubchem_synonyms_url": synonyms_url,
                         "clinicaltrials_query_terms": terms, "clinicaltrials_study_count": len(trials),
                         "clinicaltrials_matches": list(trials.values()), "clinicaltrials_query_urls": trial_queries,
                         "assay_summary_rows": len(assays), "unique_assays": len({a["AID"] for a in assays}),
                         "rows_with_target_gene_id": sum(bool(a["Target GeneID"]) for a in assays),
                         "rows_with_target_accession": sum(bool(a["Target Accession"]) for a in assays)})
    with gzip.open(HERE / "pubchem_assay_summaries.csv.gz", "wt", encoding="utf8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)

    aids = sorted({int(row["AID"]) for row in summary_rows})
    assay_text = {}
    for start in range(0, len(aids), 15):
        batch = aids[start:start+15]
        desc_url = f"{PUG}/assay/aid/{','.join(map(str, batch))}/description/JSON"
        for container in json.loads(fetch(desc_url))["PC_AssayContainer"]:
            d = container["assay"]["descr"]
            aid = d["aid"]["id"]
            if aid in assay_text:
                raise ValueError(f"Duplicate assay description {aid}")
            body = {"name": d["name"], "description": " ".join(d.get("description", [])),
                    "protocol": " ".join(d.get("protocol", [])),
                    "endpoint_names": " | ".join(r.get("name", "") for r in d.get("results", [])),
                    "targets": d.get("target", [])}
            assay_text[aid] = body
    if set(aids) != set(assay_text):
        raise ValueError("Incomplete PubChem AID description coverage")
    # Archive endpoint metadata rather than republishing unrelated experimental procedures.
    with gzip.open(HERE / "pubchem_assay_descriptions.json.gz", "wt", encoding="utf8") as file:
        json.dump({aid: {key: row[key] for key in ("name", "targets", "endpoint_names")}
                   for aid, row in assay_text.items()}, file, ensure_ascii=False)

    matches = []
    for study in coverage:
        chid = study["molecule_id"]
        compound_rows = [r for r in summary_rows if r["molecule_id"] == chid]
        for aid in sorted({int(r["AID"]) for r in compound_rows}):
            assay = assay_text[aid]
            rows = [r for r in compound_rows if int(r["AID"]) == aid]
            matches_for_aid = []
            for group, pattern in PATTERNS.items():
                for field, value in assay.items():
                    if field == "targets":
                        value = " | ".join(t.get("name", "") for t in value)
                    for term in sorted({hit.group().lower() for hit in re.finditer(pattern, value, re.I)}):
                        matches_for_aid.append((group, field, term))
            summary_genes = set().union(*(accession_tokens(r["Target GeneID"]) for r in rows))
            acc = set().union(*(accession_tokens(r["Target Accession"]) for r in rows))
            for target in assay["targets"]:
                acc.update(accession_tokens(target.get("mol_id", {}).get("protein_accession", "")))
            for geneid, gene in genes.items():
                if geneid in summary_genes or acc & proteins[gene]:
                    matches_for_aid.append((gene, "gene ID/protein accession", str(sorted(acc & proteins[gene]))))
            for group, field, term in matches_for_aid:
                review_term, note = CONTEXT_REVIEW.get(aid, (None, None))
                reviewed = group == "broad_context" and review_term == term and field in {"description", "protocol"}
                matches.append({"molecule_id": chid, "pubchem_cid": study["pubchem_cid"], "aid": aid,
                                "term_group": group, "field": field, "matched_term": term, "assay_name": assay["name"],
                                "review_status": "incidental_context" if reviewed else "review_required",
                                "review_note": note if reviewed else "",
                                "compound_outcomes": " | ".join(sorted({r["Activity Outcome"] for r in rows})),
                                "assay_url": f"https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}"})
        study["flagged_assays"] = len({r["aid"] for r in matches if r["molecule_id"] == chid})
    fields = ["molecule_id", "pubchem_cid", "aid", "term_group", "field", "matched_term", "assay_name",
              "review_status", "review_note",
              "compound_outcomes", "assay_url"]
    with (HERE / "pubchem_assay_flags.csv").open("w", encoding="utf8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(matches)
    result = {"scope": "Source-bound retrospective identifier and assay review of the three nominated compounds.",
              "searched_assay_fields": ["assay name, description, protocol, endpoint names and target names from PubChem AID description",
                                        "target GeneID and accession from CID assay summary and protein accession from AID description"],
              "assay_term_patterns": PATTERNS, "target_gene_ids": genes,
              "protein_accession_sets": {k: sorted(v) for k, v in proteins.items()},
              "unique_assays_all_compounds": len(aids), "total_compound_assay_summary_rows": len(summary_rows),
              "distinct_flagged_assays": len({r["aid"] for r in matches}),
              "unreviewed_flagged_assays": sorted({r["aid"] for r in matches if r["review_status"] == "review_required"}),
              "scope_limit": "Compound CID-linked public assay rows and the recorded registry query. Other synonyms, patents, unpublished measurements, adverse effects and clinical outcomes are outside these results.",
              "candidates": coverage, "sources": sources}
    (HERE / "pubchem_evidence.json").write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n", encoding="utf8")
    print([(c["molecule_id"], c["pubchem_cid"], c["unique_assays"], c["flagged_assays"],
            c["clinicaltrials_study_count"]) for c in coverage], "unique AIDs", len(aids), flush=True)


if __name__ == "__main__":
    main()
