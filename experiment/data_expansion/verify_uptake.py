"""Independently reconstruct the original exact-data cohort and replay both saved model pairs offline."""
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
import torch

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles
import model

ORIGINAL = EXP / "model_results"
EXPANDED = OUT / "fits" / str(model.SEED)


def read_json(path):
    return json.loads(path.read_text(encoding="utf8"))


def check_hashes():
    counts = Counter()

    def check(path, expected, group, compressed_payload=False):
        payload = path.read_bytes()
        if compressed_payload:
            payload = gzip.decompress(payload)
        if hashlib.sha256(payload).hexdigest() != expected:
            raise ValueError(f"Source or checkpoint hash mismatch: {path}")
        counts[group] += 1

    for manifest, suffix, group in [("patents", ".html.gz", "patent_web_pages"),
                                    ("pubchem", ".gz", "pubchem_source_responses")]:
        for key, record in read_json(OUT / manifest / "sources.json").items():
            check(OUT / manifest / "raw" / (key + suffix), record["sha256_uncompressed"], group, True)
    check(OUT / "uptake_activities.json.gz", read_json(OUT / "uptake_source.json")["sha256"], "supplement_snapshot")
    for name, rec in read_json(EXP / "data/raw/glyt1_manifest.json")["files"].items():
        check(EXP / "data/raw" / name, rec["sha256"], "chembl37_target_snapshot")
    review = EXP / "full_library/assay_review"
    check(review / "extra_glyt1_activities.csv.gz", read_json(review / "extra_activity_manifest.json")["file_sha256"],
          "chembl37_review_snapshot")
    for key, digest in read_json(ORIGINAL / "selection.json")["artifact_sha256"].items():
        check(ORIGINAL / key, digest, "original_weights")
    expanded_manifest = read_json(EXPANDED / "run.json")
    for key, digest in expanded_manifest["inputs"].items():
        check(EXP / key, digest, "expanded_fit_inputs")
    for key, digest in expanded_manifest["outputs"].items():
        check(EXPANDED / key, digest, "expanded_fit_outputs")
    return dict(counts)


@lru_cache(maxsize=None)
def parent_key(smiles):
    parent = standardize_smiles(smiles)
    return Chem.MolToSmiles(Chem.MolFromSmiles(parent), isomericSmiles=False)


def source_rows():
    records = []
    bios = pd.read_csv(OUT / "patents/bi_examples.csv")
    us = gzip.decompress((OUT / "patents/raw/US9233953B2.html.gz").read_bytes()).decode("utf8")
    paragraph = re.search(r'<div[^>]+id="p-0190"[^>]*>(.*?)</div>', us, flags=re.S)
    if not paragraph or "Example 74 is R and the absolute configuration of Example 75 is S" not in paragraph[1]:
        raise ValueError("Unresolved absolute configuration for the two patent enantiomers")
    table = {}
    xml = re.search(r'<tables\b[^>]*\bid="TABLE-US-00003".*?</tables>', us, flags=re.S)[0]
    for tr in ET.fromstring(xml).iter("tr"):
        cells = ["".join(td.itertext()).strip() for td in tr.findall("td")]
        if len(cells) == 3 and cells[1].isdigit():
            table[int(cells[1])] = (float(cells[2].rstrip("*")), cells[2].endswith("*"))
    if len(table) != len(bios) or set(bios.example) != set(table):
        raise ValueError("Incomplete US patent table")
    for r in bios.itertuples():
        nm, low_solubility = table[r.example]
        if nm != r.uptake_ic50_nM or low_solubility != r.low_solubility_flag:
            raise ValueError(f"US example {r.example} value or flag mismatch")
        reason = ""
        if low_solubility:
            reason = "patent_low_solubility"
        elif "|" in r.source_smiles and r.example not in (74, 75):
            reason = "unknown_absolute_configuration"
        smiles = standardize_smiles(r.source_smiles)
        if r.example in (74, 75):
            _, cip = Chem.FindMolChiralCenters(Chem.MolFromSmiles(smiles))[0]
            if {74: "R", 75: "S"}[r.example] != cip:
                raise ValueError(f"Source structure for example {r.example} does not match absolute configuration")
        records.append(("BI_patent", str(r.example), r.bindingdb_id, "US9233953B2", "US9233953B2_uptake", smiles, nm, reason))
    supplement = json.loads(gzip.decompress((OUT / "uptake_activities.json.gz").read_bytes()))["activities"]
    for r in supplement:
        reason = ""
        if (r["standard_type"], r["standard_relation"], r["standard_units"]) != ("IC50", "=", "nM"):
            reason = "no_exact_uptake_ic50_nm"
        elif (r["potential_duplicate"] or r["data_validity_comment"] not in (None, "Manually validated")
              or any(r[k] is not None for k in ("assay_variant_accession", "assay_variant_mutation", "standard_upper_value"))):
            reason = "quality_or_variant"
        value = float(r["standard_value"]) if r["standard_value"] is not None else np.nan
        records.append((r["assay_chembl_id"], str(r["activity_id"]), r["molecule_chembl_id"], r["document_chembl_id"],
                        r["assay_chembl_id"], standardize_smiles(r["canonical_smiles"]), value, reason))
    ssr, = pd.read_csv(OUT / "pubchem/training_additions.csv").itertuples()
    records.append(("PubChem_publication", ssr.molecule_id, ssr.molecule_id, ssr.document_id, ssr.assay_id,
                    standardize_smiles(ssr.smiles), ssr.IC50_nM, ""))
    return pd.DataFrame(records, columns=["source", "record", "molecule_id", "document_id", "assay_id", "smiles", "nM", "reason"])


def cohort():
    candidate = source_rows()
    candidate["parent_connectivity"] = candidate.smiles.map(parent_key)
    candidate["scaffold"] = candidate.smiles.map(scaffold_smiles)
    original = pd.read_csv(ORIGINAL / "splits.csv")
    external = pd.read_csv(EXP / "week2_validation/predictions.csv")
    target = pd.DataFrame(json.loads(gzip.decompress((EXP / "data/raw/glyt1_activities.json.gz").read_bytes())))
    patents = target[target.document_chembl_id.isin(external.document_id)].copy()
    patents["smiles"] = patents.canonical_smiles.map(standardize_smiles)
    if patents.smiles.isna().any():
        raise ValueError("Cannot check a protected patent structure")
    patents["parent"] = patents.smiles.map(parent_key)
    patents["scaffold"] = patents.smiles.map(scaffold_smiles)
    mirrors = pd.read_csv(OUT / "pubchem/measurement_audit.csv.gz")
    mirrors = mirrors[mirrors.patent.isin(set(external.patent_id))]
    groups = {
        "document_id": set(patents.document_chembl_id) | set(external.patent_id),
        "assay_id": set(patents.assay_chembl_id),
        "molecule_id": set(patents.molecule_chembl_id),
        "parent_connectivity": set(patents.parent) | set(mirrors.parent_connectivity),
        "scaffold": set(patents.scaffold) | set(mirrors.scaffold),
    }
    previous = pd.read_csv(EXP / "data/measurement_audit.csv", keep_default_na=False)
    mixed = previous[previous.all_exclusions.str.contains("same_structure_multiple_assay_contexts")]
    def exclude(mask, reason):
        candidate.loc[candidate.reason.eq("") & mask, "reason"] = reason
    available = candidate.loc[candidate.reason.eq(""), "smiles"]
    exclude(candidate.smiles.isin(available[available.duplicated(keep=False)]), "ambiguous_repeated_structure_or_context")
    exclude(candidate.parent_connectivity.isin(original.smiles.map(parent_key)), "existing_exact_parent")
    exclude(candidate.parent_connectivity.isin(mixed.smiles.map(parent_key)), "original_cross_context_parent")
    for field, values in groups.items():
        exclude(candidate[field].isin(values), "external_patent_protection")
    exclude(candidate.scaffold.isin(original.loc[original.split.ne("train"), "scaffold"]), "original_heldout_scaffold")
    candidate.loc[candidate.reason.eq(""), "reason"] = "eligible_before_split"

    audit = pd.read_csv(OUT / "uptake_audit.csv", dtype={"record":str})
    identity = ["source", "record"]
    joined = candidate.merge(audit, on=identity, how="outer", validate="one_to_one", indicator=True,
                             suffixes=("_source", "_audit"))
    if not joined._merge.eq("both").all() or not joined.reason.eq(joined.original_disposition).all():
        raise ValueError("Individual raw-source record or eligibility differs from original-split audit")
    for field in ["molecule_id", "smiles", "parent_connectivity", "scaffold", "document_id", "assay_id"]:
        if not joined[field + "_source"].eq(joined[field + "_audit"]).all():
            raise ValueError(f"Raw-source audit mismatch: {field}")
    np.testing.assert_allclose(joined.nM_source, joined.nM_audit, rtol=0, atol=1e-10)
    valid = candidate[candidate.reason.eq("eligible_before_split")].set_index("molecule_id").sort_index()
    expected_p = 9 - np.log10(valid.nM.to_numpy())
    for path in (OUT / "original_uptake_additions.csv", EXPANDED / "additions.csv"):
        saved = pd.read_csv(path).set_index("molecule_id").sort_index()
        pd.testing.assert_frame_equal(saved[["source","smiles","scaffold"]], valid[["source","smiles","scaffold"]])
        np.testing.assert_allclose(saved.pIC50.to_numpy(), expected_p, rtol=0, atol=1e-12)
    train = original[original.split.eq("train")]
    added_scaffolds = set(valid.scaffold)
    fit = read_json(EXPANDED / "run.json")
    if (len(train) + len(valid) != fit["train_n"] or len(added_scaffolds | set(train.scaffold)) != fit["scaffolds"]
            or any(valid.reset_index()[key].isin(values).any() for key, values in groups.items())
            or added_scaffolds & set(original.loc[original.split.ne("train"), "scaffold"])):
        raise ValueError("Expanded membership or protected overlaps differ")
    if set(train.scaffold) & (set(external.scaffold) | groups["scaffold"]):
        raise ValueError("Original baseline training scaffold overlaps an external patent")
    report = read_json(OUT / "uptake_summary.json")
    counts = valid.source.value_counts().to_dict()
    if (counts != report["added_by_source"] or len(candidate) != report["audited_rows"]
            or len(added_scaffolds - set(train.scaffold)) != report["new_scaffolds"]
            or int((expected_p >= 6.5).sum()) != report["original_additions_active"]):
        raise ValueError("Published aggregate differs from source-level reconstruction")
    return {"raw_observations":len(candidate), "source_rows":candidate.source.value_counts().to_dict(),
            "retained_by_source":counts, "new_scaffolds":report["new_scaffolds"], "new_achiral_parents":valid.parent_connectivity.nunique(),
            "external_evaluation_n":len(external), "external_patent_target_rows_checked":len(patents),
            "external_patent_pubchem_rows_checked":len(mirrors), "external_chembl_patent_ids":patents.molecule_chembl_id.nunique(),
            "external_chembl_patent_parents":patents.parent.nunique(), "external_chembl_patent_scaffolds":patents.scaffold.nunique(),
            "protected_overlap_count":{k:int(valid.reset_index()[k].isin(v).sum()) for k,v in groups.items()}}


def checkpoint_replay():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    pairs = pd.read_csv(EXPANDED / "predictions.csv")
    leads = pd.read_csv(EXPANDED / "leads.csv")
    external = pd.read_csv(EXPANDED / "external.csv")
    old_leads = pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv")
    leads = leads.merge(old_leads[["molecule_id","smiles","predicted_pIC50","chemprop_pIC50"]], on=["molecule_id","smiles"], validate="one_to_one")
    truth = pd.read_csv(EXP / "week2_validation/predictions.csv")
    external = external.merge(truth[["molecule_id","smiles","observed_active"]], on=["molecule_id","observed_active"], validate="one_to_one")
    orig = pd.read_csv(ORIGINAL / "splits.csv")
    identity = ["molecule_id","smiles","split","pIC50","scaffold"]
    pd.testing.assert_frame_equal(pairs[identity].sort_values("molecule_id").reset_index(drop=True),
                                  orig.loc[orig.split.ne("train"), identity].sort_values("molecule_id").reset_index(drop=True))
    if len(leads) != 3 or len(external) != 49 or len(pairs) != 92:
        raise ValueError("Unexpected matched prediction cohort")
    report = []
    for arm, directory in [("baseline", ORIGINAL), ("expanded", EXPANDED)]:
        rf = joblib.load(directory / "random_forest.joblib")
        bundle = torch.load(directory / "chemprop.pt", map_location="cpu", weights_only=True)
        net = model.graph_model()
        net.load_state_dict(bundle["state"], strict=True)
        for group, rows in [*pairs.groupby("split"), ("three_candidates", leads), ("external_patent", external)]:
            values = [rf.predict(model.fingerprint_matrix(rows.smiles)),
                      model.graph_predict(net, model.graphs(rows.smiles), bundle["mean"], bundle["scale"])]
            if group in {"test", "validation"}:
                cols = ["RandomForest_" + arm, "Chemprop_" + arm]
            elif arm == "expanded":
                cols = ["RandomForest", "Chemprop"]
            elif group == "three_candidates":
                cols = ["predicted_pIC50", "chemprop_pIC50"]
            else:
                cols = ["rf_pic50", "chemprop_pic50"]
            diffs = {}
            for mdl, score, col in zip(["RF","Chemprop"], values, cols, strict=True):
                diff = np.max(np.abs(np.asarray(score, dtype=float) - rows[col].to_numpy()))
                if not np.isfinite(diff) or diff > 1e-5:
                    raise ValueError(f"Checkpoint disagreement for {arm}/{group}/{mdl}: {diff}")
                diffs[mdl] = float(diff)
            report.append(dict(arm=arm, cohort=group, n=len(rows), max_abs_pIC50_difference=diffs))
    return report


def main():
    report = {"verified_sha256_counts":check_hashes(), "source_and_leakage_checks":cohort(),
              "checkpoint_replay":checkpoint_replay(), "checkpoint_absolute_tolerance_pIC50":1e-5}
    (OUT / "uptake_verification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print("Verified archived inputs, original expansion membership and all 144 original-split scores per model and arm.")


if __name__ == "__main__":
    main()
