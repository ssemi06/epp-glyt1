"""Audit the frozen ESOL cutoff using measured, pH 6.8 solubilities from Biogen."""

import argparse
import csv
import hashlib
import io
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
from chemistry import standardize_smiles
from screen import RULE, connectivity, descriptors

BIOGEN = HERE / "source/ADME_public_set_3521.csv"
REFIT = HERE / "source/delaney.csv"
AQSOL = HERE.parent / "source/aqsoldb_v1.csv"
LEADS = HERE.parent / "evidence.csv"
FIELD = "LOG SOLUBILITY PH 6.8 (ug/mL)"
HASHES = {
    BIOGEN: "2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b",
    REFIT: "c12da8daa5b6867794c925b7df64d4c883f3f9bc1799a5ae9113bc3f586b3899",
    AQSOL: "7c47e021d03a5720f53cfddb7aef90c8911ea276a36306c839798733d8630332",
}
CUTOFF = RULE["min_esol_logS_mol_L"]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def parent(smiles):
    canonical = standardize_smiles(smiles)
    return (canonical, connectivity(Chem.MolFromSmiles(canonical))) if canonical else ("", "")


def reference_set(path):
    records = read_csv(path)
    keys = set()
    for r in records:
        _, key = parent(r["SMILES"])
        if not key and r.get("InChI"):
            fallback = Chem.MolFromInchi(r["InChI"])
            if fallback:
                _, key = parent(Chem.MolToSmiles(fallback))
        if not key:
            raise ValueError(f"Unresolved exclusion structure in {path.name}: {r['SMILES']}")
        keys.add(key)
    return keys, len(records)


def csv_bytes(rows):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def evaluate():
    RDLogger.DisableLog("rdApp.warning")
    if CUTOFF != -5:
        raise ValueError("The recorded project cutoff must be logS = -5.")
    for path, expected in HASHES.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Input checksum differs for {path}")
    aqsol, n_aqsol = reference_set(AQSOL)
    refit, n_refit = reference_set(REFIT)
    leads = read_csv(LEADS)
    wanted = {r["parent_connectivity"]: r for r in leads}
    if len(wanted) != 8:
        raise ValueError("Expected 3 fixed finalists and 5 controls.")

    cohort = defaultdict(list)
    all_matches = defaultdict(list)
    row_audit = []
    for item in read_csv(BIOGEN):
        raw = item["SMILES"]
        smi, key = parent(raw)
        molecule = Chem.MolFromSmiles(raw)
        # The reported mass concentration corresponds to the source form.
        mw = Descriptors.MolWt(molecule) if molecule else None
        charge = Chem.GetFormalCharge(molecule) if molecule else None
        nfrags = len(Chem.GetMolFrags(molecule)) if molecule else None
        reported = item[FIELD].strip()
        measured = None
        if reported:
            # The pinned file has only numeric, unqualified populated values.
            # A future release with a bound must not silently become an exact value.
            logug = float(reported)
            if not math.isfinite(logug):
                raise ValueError(f"Invalid reading for {item['Internal ID']}")
            if mw:
                measured = logug - 3 - math.log10(mw)
        if not reported:
            disposition = "no_reported_solubility"
        elif not key or not mw:
            disposition = "unresolved_structure"
        elif nfrags != 1 or charge != 0:
            disposition = "multifragment_or_nonzero_net_charge"
        elif key in aqsol or key in refit:
            disposition = "shared_AqSolDB_or_refit_connectivity"
        else:
            disposition = "in_primary_parent_group"
        record = dict(source_id=item["Internal ID"], vendor_id=item["Vendor ID"], raw_smiles=raw,
                      model_smiles=smi, parent_connectivity=key,
                      reported_log10_ug_per_mL=reported, source_mw_g_mol=mw,
                      n_source_components=nfrags, source_net_charge=charge,
                      measured_logS_mol_L=measured, in_aqsoldb=int(key in aqsol),
                      in_walters_refit=int(key in refit), disposition=disposition)
        row_audit.append(record)
        if key in wanted:
            all_matches[key].append(record)
        if disposition == "in_primary_parent_group":
            cohort[key].append(record)

    scored = []
    for key, group in sorted(cohort.items()):
        # Preserve one existing stereoisomer as input to other project models.
        # Choose source order, never the measured value, to break ties.
        chosen = group[0]
        model_smiles = chosen["model_smiles"]
        esol = descriptors(Chem.MolFromSmiles(model_smiles))["esol_logS"]
        values = [r["measured_logS_mol_L"] for r in group]
        obs = statistics.median(values)
        scored.append(dict(parent_connectivity=key, model_smiles=model_smiles,
                           source_ids="|".join(r["source_id"] for r in group),
                           source_rows=len(group), source_isomeric_parents=len({r["model_smiles"] for r in group}),
                           measured_logS_mol_L=obs, measured_logS_min=min(values), measured_logS_max=max(values),
                           esol_logS=esol, measured_pass_10uM=int(obs >= CUTOFF),
                           esol_pass_10uM=int(esol >= CUTOFF)))

    matches = []
    for key, lead in wanted.items():
        found = all_matches[key]
        observed = [r for r in found if r["measured_logS_mol_L"] is not None]
        matches.append(dict(molecule_id=lead["molecule_id"], group=lead["group"], parent_connectivity=key,
                            n_biogen_all_rows=len(found), n_solubility_rows=len(observed),
                            source_ids="|".join(r["source_id"] for r in found),
                            reported_log10_ug_per_mL="|".join(r["reported_log10_ug_per_mL"] for r in observed)))

    counts = Counter((r["measured_pass_10uM"], r["esol_pass_10uM"]) for r in scored)
    tp, tn, fp, fn = counts[1, 1], counts[0, 0], counts[0, 1], counts[1, 0]
    dispositions = Counter(r["disposition"] for r in row_audit)
    measured_rows = [r for r in row_audit if r["reported_log10_ug_per_mL"]]
    assert len(row_audit) == len({r["source_id"] for r in row_audit})
    assert sum(r["source_rows"] for r in scored) == dispositions["in_primary_parent_group"]
    assert set(cohort).isdisjoint(refit) and set(cohort).isdisjoint(aqsol)
    summary = dict(
        assay="Biogen pH 6.8 kinetic solubility", cutoff_log10_mol_per_L=CUTOFF,
        conversion="log10(mol/L) = reported_log10(ug/mL) - 3 - log10(MW in g/mol of the provided structure)",
        source_rows=len(row_audit), measured_rows=len(measured_rows),
        source_dispositions=dict(sorted(dispositions.items())), parents=len(scored),
        parents_with_multiple_records=sum(r["source_rows"] > 1 for r in scored),
        parents_with_observations_straddling_cutoff=sum(r["measured_logS_min"] < CUTOFF <= r["measured_logS_max"] for r in scored),
        aqsol_rows=n_aqsol, aqsol_parent_keys=len(aqsol), refit_rows=n_refit, refit_parent_keys=len(refit),
        measured_rows_matching_aqsol=sum(r["in_aqsoldb"] for r in measured_rows),
        measured_rows_matching_refit=sum(r["in_walters_refit"] for r in measured_rows),
        measured_rows_matching_both=sum(r["in_aqsoldb"] and r["in_walters_refit"] for r in measured_rows),
        screened_structure_set_size=len(wanted), possible_matches_all_rows=sum(r["n_biogen_all_rows"] for r in matches),
        possible_matches_solubility_rows=sum(r["n_solubility_rows"] for r in matches),
        threshold_counts=dict(TP=tp, FP=fp, FN=fn, TN=tn),
        observed_pass_fraction=dict(n=tp+fn, of=len(scored), fraction=(tp+fn)/len(scored)),
        positive_predictive_value=dict(n=tp, of=tp+fp, fraction=tp/(tp+fp)),
        missed_observed_pass=dict(n=fn, of=tp+fn, fraction=fn/(tp+fn)),
        specificity=dict(n=tn, of=tn+fp, fraction=tn/(tn+fp)),
        observed_fail_in_predicted_fail=dict(n=tn, of=tn+fn, fraction=tn/(tn+fn)),
        input_sha256={path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in (*HASHES, LEADS, EXP/"screening/protocol.json", EXP/"screen.py", EXP/"chemistry.py")},
        original_urls={"ADME_public_set_3521.csv":"https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/685c9c828b23d8672572c21f82bb7e0780dfba2f/ADME_public_set_3521.csv",
                       "delaney.csv":"https://raw.githubusercontent.com/PatWalters/solubility/d1536c58afe5e0e7ac4c96e2ffef496d5b98664b/delaney.csv",
                       "aqsoldb_v1.csv":"https://dataverse.harvard.edu/api/access/datafile/3407241?format=original"},
        rdkit=rdBase.rdkitVersion)
    return {"row_audit.csv": csv_bytes(row_audit), "parents.csv": csv_bytes(scored),
            "candidate_matches.csv": csv_bytes(matches), "summary.json": (json.dumps(summary, indent=2)+"\n").encode()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Recompute and compare saved bytes")
    args = parser.parse_args()
    for name, content in evaluate().items():
        dest = HERE / name
        if args.check:
            if dest.read_bytes() != content:
                raise ValueError(f"Saved result differs: {name}")
        else:
            dest.write_bytes(content)
    print("Verified" if args.check else "Wrote", "row audit, parent scores, candidate matches and summary.")
