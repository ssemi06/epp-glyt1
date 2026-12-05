"""Replay the human GlyT1/GlyT2 paired uptake review using frozen assay records."""
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from statistics import median

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles

T1, T2 = "CHEMBL2337", "CHEMBL3060"
# A pair must use the same type of inhibitory endpoint in the same paper and
# documented cell background. Protocol-specific uptake ratios are apparent
# selectivity and can depend on glycine concentration and incubation.
ACCEPT = {
    ("680552", "680554"): ("10.1021/jm0011272", "Table 1 and notes 11-12 establish human T1b and T2 glycine uptake in CHO cells. The T1 units in the paper are micromolar."),
    ("924334", "923316"): ("10.1016/j.bmcl.2007.06.074", "Both use human BE(2)-C cells and [14C]glycine reuptake. Paper and Table 1 give the T2 limit; the full T2 buffer is not itemized."),
    ("4195521", "4195543"): ("10.1021/acs.jmedchem.8b00372", "Both use recombinant human transporters in HEK293 cells, [14C]glycine and 2 h. Main Tables 1-2 use IC50; supplementary CSV labels some T1 values EC50. Keep this source sensitivity visible."),
    ("4219902", "4219901"): ("10.1111/bph.12343", "The ChEMBL document is a Perspective (10.1021/acs.jmedchem.7b00956). Primary Fig 1 confirms ALX-1393 in recombinant human 293-F cells, 30 min preincubation and 30 min [3H]glycine uptake."),
    ("1007112", "1007113"): ("10.1016/j.bmcl.2008.07.086", "Both ChEMBL assays specify CHO, human transporters and [3H]glycine. Article Tables 1-5 and note 14 identify the two inhibitory uptake EC50 assays."),
    ("995040", "995041"): ("10.1016/j.bmcl.2008.09.005", "Both descriptions specify Flp-In CHO and [3H]glycine; article tables and note 19 report dose-dependent uptake inhibition at both human transporters."),
    ("1177033", "1177034"): ("10.1021/jm100210p", "Human Flp-In CHO [3H]glycine uptake inhibition. Target-specific substrate concentration, controls and incubation in Methods; the measured ratio is assay-dependent."),
    ("1639759", "1639760"): ("10.1016/j.bmcl.2010.09.124", "Matched descriptions specify human transporters, CHO, [3H]glycine uptake inhibition and liquid scintillation; inhibitory EC50 only."),
}
EXCLUSIONS = {
    "CHEMBL1138974":"Both records describe human [3H]glycine uptake; a common host cell line could not be confirmed.",
    "CHEMBL1138975":"ChEMBL assigns both [3H]glycine assays to human transporters; the cell host is unreported in the records.",
    "CHEMBL1145308":"Both [3H]glycine uptake descriptions lack the host cell line.",
    "CHEMBL1148567":"Both recombinant human cDNAs and [3H]glycine uptake are explicit; the host cell line is not named in the assay records.",
    "CHEMBL3259663":"Study specifies CHO for GlyT1; the common host for the reported human GlyT2 profile was not established.",
    "CHEMBL1139118":"GlyT1 measures NPTS displacement; GlyT2 measures glycine uptake.",
    "CHEMBL1147765":"Descriptions specify glycine displacement; parallel functional uptake not verified.",
    "CHEMBL1158414":"Binding/displacement endpoints.",
    "CHEMBL1154006":"GlyT1 measured in JAR cells; matched GlyT2 readout and cell system not documented.",
    "CHEMBL1833896":"Blunt et al. notes 12 and 14 confirm paired HEK293 uptake, but do not identify the transporter species; both ChEMBL mappings are homolog (score 8).",
    "CHEMBL2321762":"GlyT1 in JAR cells versus GlyT2 in recombinant HEK293 cells.",
    "CHEMBL3112556":"Transporter origin unresolved.",
    "CHEMBL3112567":"Unknown transporter source; matched GlyT2 uptake format unverified.",
    "CHEMBL4354829":"QT6 versus CHO, different tracer and timing; secondary source.",
    "CHEMBL4428077":"JAR versus HEK293 despite both endpoints involving transport.",
    "CHEMBL4433245":"Primary Table 1 (10.1021/acsmedchemlett.9b00003) specifies mouse GlyT1 against human GlyT2 despite ChEMBL human annotation.",
    "CHEMBL4480400":"Concentration-response records are channel currents; uptake at fixed concentration does not provide a comparable pair.",
    "CHEMBL4219104":"GlyT2 species and functional assay format unresolved.",
    "CHEMBL4219040":"Review-derived or comparison context not independently verified; duplicate Org-25543 already covered by the primary CHO experiment.",
    "CHEMBL1629713":"Generic inhibition assay lacks cell/uptake metadata; use the documented CHO uptake pair only.",
}
# Caulfield Table 1 compounds 1, 13, 15, 16; exact ChEMBL record IDs keep
# this correction local to four censored concentrations.
T1_UNIT_CORRECTIONS = {1167558: 214.0, 1145166: 84.0, 1149138: 77.0, 1164874: 16.0}


def compressed(path):
    with gzip.open(path, "rt", encoding="utf8") as reader:
        return json.load(reader)


def usable(r):
    return (r.standard_units == "nM" and r.standard_relation in {"=", ">", "<", ">=", "<="} and
            pd.notna(r.standard_value) and math.isfinite(float(r.standard_value)) and float(r.standard_value) > 0 and
            pd.isna(r.standard_upper_value) and (pd.isna(r.data_validity_comment) or r.data_validity_comment == "Manually validated") and
            r.potential_duplicate != 1 and pd.isna(r.assay_variant_accession) and pd.isna(r.assay_variant_mutation))


def summarize_side(rows, assay, conflicts):
    result = {}
    for smiles, group in rows[rows.assay_chembl_id.eq(assay)].groupby("smiles"):
        if group.standard_relation.nunique() != 1:
            conflicts[assay,smiles] = {"assay":assay,"smiles":smiles,
                "activity_ids":"|".join(str(k) for k in sorted(group.activity_id)),
                "reason":"Mixed exact and inequality records for one stereochemical representation; no single paired value assigned."}
            continue
        rel = group.standard_relation.iloc[0]
        values = group.standard_value.astype(float)
        # Use the strongest compatible bound; geometric median of exact replicates.
        value = (10**median(values.map(math.log10)) if rel == "=" and len(values) > 1 else
                 (values.min() if "<" in rel else values.max()))
        result[smiles] = (rel, float(value), sorted(group.activity_id.astype(int)),
                          sorted(set(group.molecule_chembl_id)))
    return result


def counts(frame):
    return {"rows":len(frame), "structures":frame.smiles.nunique(), "scaffolds":frame.scaffold.nunique(),
            "documents":frame.document_id.nunique()}


def main():
    manifest = json.loads((HERE/"glyt2_sources.json").read_text(encoding="utf8"))
    path = HERE/"glyt2_snapshot.json.gz"
    if manifest["release"] != "ChEMBL_37" or hashlib.sha256(path.read_bytes()).hexdigest() != manifest["snapshot_sha256"]:
        raise ValueError("ChEMBL snapshot release/checksum differs")
    snap = compressed(path)
    raw = EXP/"data/raw"
    t1_manifest = json.loads((raw/"glyt1_manifest.json").read_text(encoding="utf8"))
    for name in ("glyt1_activities.json.gz","glyt1_assays.json.gz"):
        if t1_manifest["chembl_db_version"] != manifest["release"] or hashlib.sha256((raw/name).read_bytes()).hexdigest() != t1_manifest["files"][name]["sha256"]:
            raise ValueError("GlyT1 release or snapshot checksum differs: "+name)
    records = pd.concat([pd.DataFrame(compressed(raw/"glyt1_activities.json.gz")),
                         pd.DataFrame(snap["activities"])]).drop_duplicates("activity_id")
    records = records[records.standard_type.isin(["IC50","EC50"])].copy()
    records["smiles"] = records.canonical_smiles.map(standardize_smiles)
    assays = {r["assay_chembl_id"]:r for r in [*snap["assays"], *compressed(raw/"glyt1_assays.json.gz")]}
    extra1 = {"CHEMBL1211224","CHEMBL1034791","CHEMBL5731542","CHEMBL5731543"}
    t1 = records[records.target_chembl_id.eq(T1) | records.assay_chembl_id.isin(extra1)]
    # CHEMBL4481227 is a GlyT2 assay deposited against GlyT1; review both sides from descriptions.
    t1 = t1[~t1.assay_chembl_id.eq("CHEMBL4481227")]
    t2 = records[records.target_chembl_id.eq(T2) | records.assay_chembl_id.eq("CHEMBL4481227")]
    approved = {("CHEMBL"+l, "CHEMBL"+r):v for (l,r),v in ACCEPT.items()}
    aud, pairs, conflicts = [], [], {}
    for (doc,endpoint,left), lr in t1.groupby(["document_chembl_id","standard_type","assay_chembl_id"]):
        same = t2[t2.document_chembl_id.eq(doc) & t2.standard_type.eq(endpoint)]
        for right, rr in same.groupby("assay_chembl_id"):
            common = set(lr.smiles.dropna()) & set(rr.smiles.dropna())
            if not common:
                continue
            accepted = (left,right) in approved
            doi, note = approved.get((left,right), ("",EXCLUSIONS.get(doc,
                "Insufficient documentation of matched cell background, human transporter species and functional uptake conditions.")))
            aud.append({"document_id":doc,"endpoint":endpoint,"glyt1_assay":left,"glyt2_assay":right,
                        "raw_shared_structures":len(common),"decision":"include" if accepted else "exclude",
                        "reason":note,"evidence_doi":doi,"glyt1_description":assays[left]["description"],
                        "glyt2_description":assays[right]["description"]})
            if not accepted:
                continue
            ls = summarize_side(lr[lr.apply(usable,axis=1)],left,conflicts)
            rs = summarize_side(rr[rr.apply(usable,axis=1)],right,conflicts)
            for smiles in sorted(set(ls) & set(rs)):
                rel1,val1,act1,ids1 = ls[smiles]
                rel2,val2,act2,ids2 = rs[smiles]
                raw1 = val1
                correction = ""
                if any(k in T1_UNIT_CORRECTIONS for k in act1):
                    if len(act1)!=1 or raw1!=100 or rel1!=">" or val2!=T1_UNIT_CORRECTIONS[act1[0]]:
                        raise ValueError("Review changed Caulfield source rows")
                    val1 = 100000.0
                    correction = "GlyT1 >100 micromolar per primary Table 1; ChEMBL deposited >100 nM"
                if rel1==rel2=="=":
                    ratio_rel = "="
                elif (rel2 in (">",">=") and rel1 in ("=","<","<=")) or (rel2=="=" and rel1 in ("<","<=")):
                    ratio_rel = ">" if rel2==">" or rel1=="<" else ">="
                elif (rel2 in ("<","<=") and rel1 in ("=",">",">=")) or (rel2=="=" and rel1 in (">",">=")):
                    ratio_rel = "<" if rel2=="<" or rel1==">" else "<="
                else:
                    ratio_rel = "undetermined"
                pairs.append({"document_id":doc,"endpoint":endpoint,"glyt1_assay":left,"glyt2_assay":right,
                              "smiles":smiles,"scaffold":scaffold_smiles(smiles),"glyt1_molecule_ids":"|".join(ids1),
                              "glyt2_molecule_ids":"|".join(ids2),"glyt1_activity_ids":"|".join(map(str,act1)),
                              "glyt2_activity_ids":"|".join(map(str,act2)),"glyt1_relation":rel1,"glyt1_nM":val1,
                              "glyt2_relation":rel2,"glyt2_nM":val2,"t2_over_t1_relation":ratio_rel,
                              "t2_over_t1_value":val2/val1 if ratio_rel!="undetermined" else None,
                              "glyt1_deposited_nM":raw1,"unit_correction":correction,"source_doi":doi})
    frame = pd.DataFrame(pairs)
    if set(zip(frame.glyt1_assay,frame.glyt2_assay)) != set(approved):
        raise ValueError("At least one reviewed assay pair yielded no observations")
    frame.to_csv(HERE/"glyt2_pairs.csv",index=False)
    pd.DataFrame(aud).to_csv(HERE/"glyt2_pair_audit.csv",index=False)
    rank_checks = []
    exact = frame[frame.t2_over_t1_relation.eq("=")]
    for (endpoint,doc,l,r), group in exact.groupby(["endpoint","document_id","glyt1_assay","glyt2_assay"]):
        potent = group[group.glyt1_nM.eq(group.glyt1_nM.min())]
        selective = group[group.t2_over_t1_value.eq(group.t2_over_t1_value.max())]
        rank_checks.append({"endpoint":endpoint, "document_id":doc,"glyt1_assay":l,"glyt2_assay":r,
                            "fully_quantified_structures":len(group),
                            "lowest_glyt1_concentration_ids":"|".join(sorted(potent.glyt1_molecule_ids)),
                            "highest_t2_over_t1_ratio_ids":"|".join(sorted(selective.glyt1_molecule_ids)),
                            "top_groups_overlap":bool(set(potent.smiles)&set(selective.smiles)),
                            "spearman_potency_vs_ratio":(-group.glyt1_nM).corr(group.t2_over_t1_value,method="spearman")
                                if len(group)>1 and group.glyt1_nM.nunique()>1 and group.t2_over_t1_value.nunique()>1 else None})
    pd.DataFrame(rank_checks).to_csv(HERE/"glyt2_potency_selectivity.csv",index=False)
    reps = pd.read_csv(EXP/"full_library/selection/representatives_all_models.csv")
    status = []
    for c in reps.itertuples():
        s = standardize_smiles(c.smiles)
        status.append({"molecule_id":c.molecule_id,"glyt1_ic50_ec50_rows_in_scope":int(t1.smiles.eq(s).sum()),
                       "glyt2_ic50_ec50_rows_in_scope":int(t2.smiles.eq(s).sum()),
                       "matched_measurement_pairs":int(frame.smiles.eq(s).sum())})
    pd.DataFrame(status).to_csv(HERE/"glyt2_candidate_status.csv",index=False)
    overview = {}
    for endpoint,g in frame.groupby("endpoint"):
        overview[endpoint] = {"all_pairs":counts(g),"exact_pairs":counts(g[g.t2_over_t1_relation.eq("=")]),
                              "one_sided":counts(g[g.t2_over_t1_relation.isin(["<",">",">=","<="])]),
                              "ratio_undetermined":counts(g[g.t2_over_t1_relation.eq("undetermined")])}
    primary = frame[frame.endpoint.eq("IC50")]
    meta = {"release":manifest["release"],"ratio_definition":"GlyT2 concentration / GlyT1 concentration; >1 favors GlyT1.",
            "coverage":overview,"candidate_count":len(status),"all_endpoints_unique_structures":frame.smiles.nunique(),
            "deduplication":"Exact standardized isomeric FragmentParent + Uncharger, median log concentration for within-assay exact replicates. Each distinct document and assay pair kept separate; scaffold = project achiral Bemis-Murcko (acyclic pooled).",
            "quality":"Finite positive standardized nM, no interval/validity/variant/duplicate flags. Like-for-like IC50 or inhibitory EC50; documented common host and glycine-uptake format. Unknown target isoform/species, generic inhibition, host/readout mismatches and fixed-concentration data excluded.",
            "santora_supplement_label_sensitivity":counts(primary[~primary.document_id.eq("CHEMBL4190397")]),
            "source_unit_corrections":int(frame.unit_correction.ne("").sum()),
            "unpooled_replicate_conflicts":list(conflicts.values()),
            "limits":"Release- and source-bound audit. Different substrate concentration or timing can influence apparent selectivity; exact scores are not transferable across assays. Source-confirmed protocol comparisons do not establish efficacy or selectivity in untested candidates."}
    (HERE/"glyt2_pair_summary.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")
    print(json.dumps(overview, indent=2))


if __name__ == "__main__":
    main()
