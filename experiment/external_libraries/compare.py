"""Compare six real scored cohorts at identical points in the frozen GlyT1 screen."""
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from chembl_reference import digest, quantiles

HERE = Path(__file__).resolve().parent
EXT = ("drugbank", "coconut", "enamine", "zinc")
STAGES = ("eligible", "qualified")


def load_supplements():
    generated = HERE.parent / "generative"
    gen = pd.read_csv(generated / "scores.csv").rename(columns={"predicted_pIC50": "rf_pic50", "chemprop_pIC50": "chemprop_pic50"})
    keys = ["molecule_id", "connectivity", "scaffold"]
    match = pd.read_csv(generated / "novelty.csv", usecols=keys + ["release_connectivity_id_count", "release_scaffold_id_count"])
    gen = gen.merge(match, on=keys, how="outer", validate="one_to_one", indicator=True)
    if not gen._merge.eq("both").all():
        raise ValueError("REINVENT coverage and score files disagree")
    gen["eligible"] = gen.chemical_scope.eq("in_scope") & ~gen.known_glyt1_parent & ~gen.is_reference
    gen["novel_parent"] = gen.release_connectivity_id_count.eq(0)
    gen["novel_scaffold"] = gen.release_scaffold_id_count.eq(0)
    data = {"reinvent": gen}
    for cohort in EXT:
        path = HERE / "scored" / cohort
        manifest = json.loads((path / "manifest.json").read_bytes())
        filename = "parents.csv.gz"
        if digest((path / filename).read_bytes()) != manifest["output_sha256"][filename]:
            raise ValueError(f"Scored data have changed: {cohort}")
        data[cohort] = pd.read_csv(path / filename, keep_default_na=False)
    for cohort, frame in data.items():
        if (not frame.connectivity.is_unique or frame.connectivity.eq("").any() or frame.scaffold.eq("").any()
                or (frame.qualified & ~frame.eligible).any() or (frame.novel_scaffold & ~frame.novel_parent).any()):
            raise ValueError(f"Inconsistent structure or gate annotations in {cohort}")
    return data


def expected_scaffolds(histogram, m):
    """Sum inclusion probabilities for uniform sampling of m parents without replacement."""
    n = sum(size * frequency for size, frequency in histogram)
    if not 0 < m <= n:
        raise ValueError(f"Invalid sample size {m} for {n} parents")
    denominators = n - np.arange(m)
    result = 0.0
    for size, frequency in histogram:
        observed = 1.0 if size > n - m else -np.expm1(np.log1p(-size / denominators).sum())
        result += frequency * observed
    return float(result)


def summarize(frame, cohort, stage):
    sizes = frame.scaffold.value_counts()
    histogram = sorted(Counter(map(int, sizes)).items())
    novel = frame[frame.novel_scaffold]
    row = dict(cohort=cohort, stage=stage, parents=len(frame), scaffolds=len(sizes),
               novel_parents=int(frame.novel_parent.sum()), novel_scaffolds=novel.scaffold.nunique(),
               parents_on_novel_scaffolds=len(novel), **quantiles(frame.rf_pic50, "rf"),
               **quantiles(frame.chemprop_pic50, "chemprop"))
    return row, histogram


def overlap_and_coverage(data):
    overlap, added = [], []
    prior = data["reinvent"].loc[data["reinvent"].eligible]
    prior_parents, prior_scaffolds = set(prior.connectivity), set(prior.scaffold)
    for stage in STAGES:
        subsets = {k: v[v[stage]] for k, v in data.items()}
        for a, b in itertools.combinations(subsets, 2):
            left, right = subsets[a], subsets[b]
            overlap.append(dict(stage=stage, cohort_a=a, cohort_b=b,
                                shared_parents=len(set(left.connectivity) & set(right.connectivity)),
                                shared_scaffolds=len(set(left.scaffold) & set(right.scaffold))))
        external = {k: subsets[k] for k in EXT}
        external["external_union"] = pd.concat(list(external.values()), ignore_index=True)
        for label, frame in external.items():
            new_parents = set(frame.loc[frame.novel_parent, "connectivity"])
            new_scaffolds = set(frame.loc[frame.novel_scaffold, "scaffold"])
            added.append(dict(cohort=label, stage=stage, unique_parents=frame.connectivity.nunique(),
                              unique_scaffolds=frame.scaffold.nunique(), new_parents_vs_chembl=len(new_parents),
                              new_scaffolds_vs_chembl=len(new_scaffolds),
                              new_parents_vs_chembl_and_reinvent=len(new_parents - prior_parents),
                              new_scaffolds_vs_chembl_and_reinvent=len(new_scaffolds - prior_scaffolds)))
    qualified = pd.concat([data[k].loc[data[k].qualified & data[k].novel_scaffold] for k in EXT],
                          ignore_index=True)
    extra = qualified.loc[~qualified.scaffold.isin(prior_scaffolds)]
    leaders = extra.sort_values(["rf_pic50", "nearest_train_similarity", "cohort", "qualified_rank"],
                                ascending=[False, False, True, True]).drop_duplicates("scaffold")
    columns = ["cohort", "source_id", "name", "smiles", "connectivity", "scaffold", "qualified_rank",
               "rf_pic50", "chemprop_pic50", "nearest_train_similarity", "known_a5"]
    added = pd.DataFrame(added)
    target = added.loc[added.cohort.eq("external_union") & added.stage.eq("qualified")].iloc[0]
    if len(leaders) != target.new_scaffolds_vs_chembl_and_reinvent:
        raise ValueError("New external scaffold identities do not reconcile with the reported coverage")
    return pd.DataFrame(overlap), added, leaders[columns]


def build():
    baseline = json.loads((HERE / "chembl_baseline.json").read_bytes())
    full = HERE.parent / "full_library"
    for field, path in [("rf_manifest_sha256", full / "results/score_manifest.json"),
                        ("chemprop_manifest_sha256", full / "chemprop_results/chemprop_manifest.json"),
                        ("gate_cache_sha256", HERE.parent / "filter_ablation/library/parent_gates.sqlite")]:
        if digest(path.read_bytes()) != baseline[field]:
            raise ValueError(f"Archived baseline input changed: {path.name}")
    data = load_supplements()
    rows, histograms = [], {}
    for item in baseline["stages"]:
        row = item.copy()
        histograms["chembl", row["stage"]] = row.pop("scaffold_size_frequencies")
        rows.append(dict(cohort="chembl", novel_parents=0, novel_scaffolds=0, parents_on_novel_scaffolds=0, **row))
    for label, frame in data.items():
        for stage in STAGES:
            row, histograms[label, stage] = summarize(frame[frame[stage]], label, stage)
            rows.append(row)
    comparison = pd.DataFrame(rows)
    comparison["novel_scaffold_fraction"] = comparison.novel_scaffolds / comparison.scaffolds.replace(0, np.nan)
    comparison["scaffolds_per_parent"] = comparison.scaffolds / comparison.parents.replace(0, np.nan)
    cols = ["cohort", "stage", "parents", "scaffolds", "novel_parents", "novel_scaffolds",
            "parents_on_novel_scaffolds", "novel_scaffold_fraction", "scaffolds_per_parent"]
    comparison = comparison[cols + [c for c in comparison if c not in cols]]
    known_scores = pd.read_csv(HERE.parent / "model_comparison/qualified_predictions.csv.gz", usecols=["RF", "Chemprop"])
    chembl_pass = comparison[comparison.cohort.eq("chembl") & comparison.stage.eq("qualified")].iloc[0]
    for model, col in (("rf", "RF"), ("chemprop", "Chemprop")):
        for field, expected in quantiles(known_scores[col], model).items():
            if not np.isclose(chembl_pass[field], expected, atol=1e-9, rtol=0):
                raise ValueError(f"ChEMBL reference distributions disagree for {field}")
    reference = pd.read_csv(HERE.parent / "generative/novelty_by_stage.csv").iloc[:2]
    counts = comparison[comparison.cohort.eq("reinvent")]
    if not np.array_equal(reference[["parents", "scaffolds", "parents_absent_from_release", "scaffolds_absent_from_release"]],
                          counts[["parents", "scaffolds", "novel_parents", "novel_scaffolds"]]):
        raise ValueError("REINVENT results differ from the archived E-1 check")
    eligible = comparison[comparison.stage.eq("eligible") & comparison.parents.gt(0)].set_index("cohort")
    max_m = min(1000, int(eligible.parents.min()))
    sample_sizes = sorted({1, max_m} | {k for k in (10, 50, 100, 250, 500, 1000) if k <= max_m})
    rare = []
    for label, row in eligible.iterrows():
        hist = histograms[label, "eligible"]
        if sum(size * count for size, count in hist) != row.parents or sum(count for _, count in hist) != row.scaffolds:
            raise ValueError(f"Invalid scaffold frequencies: {label}")
        for m in sample_sizes:
            rare.append(dict(cohort=label, stage="eligible", sample_parents=m, expected_scaffolds=expected_scaffolds(hist, m)))
    overlap, added, leaders = overlap_and_coverage(data)
    outputs = {"comparison.csv": comparison, "rarefaction.csv": pd.DataFrame(rare), "overlap.csv": overlap,
               "added_coverage.csv": added, "new_scaffold_leaders.csv": leaders}
    for filename, frame in outputs.items():
        frame.to_csv(HERE / filename, index=False, lineterminator="\n")
    from comparison_figure import draw
    draw(comparison, outputs["rarefaction.csv"])
    in_files = [HERE / "comparison_protocol.json", HERE / "chembl_baseline.json", HERE.parent / "generative/scores.csv",
                HERE.parent / "generative/novelty.csv", *[HERE / "scored" / k / "manifest.json" for k in EXT]]
    archive = dict(input_sha256={p.relative_to(HERE.parent).as_posix(): digest(p.read_bytes()) for p in in_files},
                   output_sha256={f: digest((HERE / f).read_bytes()) for f in [*outputs, "library_comparison.png"]},
                   rarefaction_stage="eligible", main_sample_size=max_m,
                   extra_coverage_reference="Every comparable ChEMBL37 structure plus every eligible E-1 REINVENT parent.")
    (HERE / "comparison_manifest.json").write_text(json.dumps(archive, indent=2) + "\n", encoding="utf-8")
    print(comparison[cols[:6]].to_string(index=False))
    print(added[added.cohort.eq("external_union")].to_string(index=False))


if __name__ == "__main__":
    build()
