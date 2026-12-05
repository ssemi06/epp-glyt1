"""Compare RF and Chemprop as both the initial activity gate and the final ranker."""

import argparse
from collections import Counter
import gzip
import hashlib
import io
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import zlib

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
EXP = AUDIT.parent
FULL = EXP / "full_library"
GATES = EXP / "filter_ablation/library"
LEAD = "CHEMBL4575765"
MODELS = ("RF", "Chemprop")
ARCHIVED = EXP / "admet_full/predictions.csv.gz"
EXTRA = "added_parent_admet.csv"
SCAFFOLD_CAP = 3


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def index_by_id(frame):
    indexed = frame.set_index("molecule_id")
    if indexed.index.hasnans or not indexed.index.is_unique:
        raise ValueError("Missing or repeated ChEMBL ID")
    return indexed


def shard(path, expected, columns):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"Unexpected shard contents: {path.name}")
    return pd.read_csv(io.BytesIO(raw), compression="gzip", usecols=columns)


def collect(rule):
    rdir, cdir = FULL / "results", FULL / "chemprop_results"
    rf = load(rdir / "score_manifest.json")
    cp = load(cdir / "chemprop_manifest.json")
    audit = load(GATES / "manifest.json")
    coverage = load(FULL / "selection/model_coverage.json")
    cache = GATES / "parent_gates.sqlite"
    if (
        audit["gate_descriptor_errors"] != 0
        or digest(cache) != audit["gate_cache_sha256"]
        or digest(rdir / "score_manifest.json") != cp["source_manifest_sha256"]
        or cp["source_manifest_sha256"]
        != audit["sources"]["sha256"]["full_library/results/score_manifest.json"]
        or digest(EXP / "screening/protocol.json") != audit["sources"]["sha256"]["screening/protocol.json"]
    ):
        raise ValueError("The frozen gate cache, selection protocol and score archives must agree")
    counts = {name: Counter() for name in MODELS}
    n_structured = n_both = n_external = n_common = 0
    pieces = []
    with sqlite3.connect(cache.as_uri() + "?mode=ro", uri=True) as db:
        for r, c in zip(rf["shards"], cp["shards"], strict=True):
            if c["signature"]["source_sha256"] != r["sha256"] or r["rows"] != c["rows"]:
                raise ValueError("RF and Chemprop source shards differ")
            saved_sha, gate_sha, blob = db.execute(
                "SELECT score_sha,gate_sha,flags FROM shards WHERE name=?", (r["file"],)
            ).fetchone()
            raw = zlib.decompress(blob)
            if (
                saved_sha != r["sha256"]
                or hashlib.sha256(raw).hexdigest() != gate_sha
                or len(raw) != r["rows"]
            ):
                raise ValueError(f"Invalid gate flags for {r['file']}")
            flags = np.frombuffer(raw, dtype=np.uint8)
            frame = shard(
                rdir / r["file"],
                r["sha256"],
                [
                    "molecule_id",
                    "smiles",
                    "scaffold",
                    "score_status",
                    "nearest_train_similarity",
                    "predicted_pIC50",
                ],
            ).rename(columns={"predicted_pIC50": "RF"})
            deep = shard(cdir / c["file"], c["sha256"], ["molecule_id", "chemprop_pIC50", "chemprop_status"])
            if len(frame) != len(flags) or not frame.molecule_id.equals(deep.molecule_id):
                raise ValueError(f"Molecule or row mismatch in {r['file']}")
            frame["Chemprop"] = deep.chemprop_pIC50
            scored = frame.score_status.eq("scored") & deep.chemprop_status.eq("scored")
            external = flags != 255  # Eligibility and lowest-ID connectivity deduplication precede activity.
            if (external & ~scored.to_numpy()).any() or not np.isfinite(
                frame.loc[external, list(MODELS)]
            ).all().all():
                raise ValueError("An external parent lacks a score")
            n_structured += len(flags)
            n_both += int(scored.sum())
            n_external += int(external.sum())
            common = external & ((flags & 14) == 14)
            n_common += int(common.sum())
            for name in MODELS:
                passed = frame[name].ge(rule["min_predicted_pIC50"]).to_numpy() & external
                if name == "RF" and not np.array_equal(passed, external & ((flags & 1) != 0)):
                    raise ValueError("Archived RF activity flags disagree with the threshold")
                counts[name]["activity"] += int(passed.sum())
                for stage, bit in (
                    ("reference_dissimilarity", 2),
                    ("nearest_train_support", 4),
                    ("physicochemical", 8),
                ):
                    passed &= (flags & bit) != 0
                    counts[name][stage] += int(passed.sum())
            either = frame[list(MODELS)].ge(rule["min_predicted_pIC50"]).any(axis=1)
            pieces.append(frame.loc[common & either].drop(columns="score_status"))
    if (n_structured, n_both, n_external) != (
        coverage["represented_in_structure_archive"],
        coverage["both_scored_ids"],
        audit["external_parents"],
    ):
        raise ValueError("Release, score and external parent coverage differ")
    pool = index_by_id(pd.concat(pieces, ignore_index=True))
    ro5_path = EXP / "ro5_audit/id_ro5.csv.gz"
    if digest(ro5_path) != load(EXP / "ro5_audit/audit.json")["id_ro5_sha256"]:
        raise ValueError("Unexpected per-ID Lipinski archive")
    decisions = [
        chunk.loc[chunk.molecule_id.isin(pool.index)]
        for chunk in pd.read_csv(ro5_path, usecols=["molecule_id", "ro5_status"], chunksize=200000)
    ]
    ro5 = index_by_id(pd.concat(decisions))
    if not pool.index.difference(ro5.index).empty or not ro5.ro5_status.isin(["pass", "exclude"]).all():
        raise ValueError("Incomplete Lipinski decisions for model-qualified parents")
    pool = pool.loc[ro5.ro5_status.reindex(pool.index).eq("pass")].copy()
    for name in MODELS:
        pool[name + "_eligible"] = pool[name].ge(rule["min_predicted_pIC50"])
        counts[name]["ro5"] = int(pool[name + "_eligible"].sum())
    inventory = {
        "release_ids": coverage["release_ids"],
        "missing_structure_ids": coverage["release_no_canonical_smiles"],
        "structure_rows": n_structured,
        "both_scored": n_both,
        "external_parents": n_external,
        "external_passing_reference_support_and_properties_before_activity": n_common,
        "shard_pairs": len(pieces),
    }
    return pool, counts, inventory


def scenarios(pool, gate):
    conditions = gate["thresholds"]
    endpoints = [q["endpoint"] for q in conditions]
    fixed = {q["endpoint"]: q["value"] for q in conditions}
    medians = {m: pool.loc[pool[m + "_eligible"], endpoints].median().to_dict() for m in MODELS}
    cutoffs = {"fixed": fixed, "RF_median": medians["RF"], "Chemprop_median": medians["Chemprop"]}
    np.testing.assert_allclose(
        [medians["RF"][f] for f in endpoints],
        [gate["relative_gate"]["thresholds"][f] for f in endpoints],
        rtol=0,
        atol=5.1e-7,
    )
    records, finalists = [], []
    pool["numeric_id"] = pool.index.str.removeprefix("CHEMBL").astype(int)
    for g, ranker in (("RF", "RF"), ("Chemprop", "RF"), ("RF", "Chemprop"), ("Chemprop", "Chemprop")):
        eligible = pool.loc[pool[g + "_eligible"]]
        for label in ["fixed", "RF_median"] if g == "RF" else ["fixed", "RF_median", "Chemprop_median"]:
            passed = pd.Series(True, index=eligible.index)
            for q in conditions:
                k = q["endpoint"]
                if q["operator"] == "lt":
                    passed &= eligible[k].lt(cutoffs[label][k])
                elif q["operator"] == "ge":
                    passed &= eligible[k].ge(cutoffs[label][k])
                else:
                    raise ValueError(f"Unknown ADMET operator for {k}")
            ordered = eligible.loc[passed].sort_values(
                [ranker, "nearest_train_similarity", "numeric_id"], ascending=[False, False, True]
            )
            retained = ordered.groupby("scaffold", sort=False).head(SCAFFOLD_CAP)
            positions = pd.Series(np.arange(1, len(retained) + 1), index=retained.index)
            pool[f"rank_{g}_{ranker}_{label}"] = positions.reindex(pool.index).astype("Int64")
            fresh_positions = positions.loc[~retained.RF_eligible]
            rec = {
                "activity_gate": g,
                "rank_model": ranker,
                "admet_rule": label,
                "before_admet": len(eligible),
                "admet_pass": len(ordered),
                "after_scaffold_cap": len(retained),
                "retained_scaffolds": retained.scaffold.nunique(),
                "priority_id": LEAD,
                "priority_rank": positions.get(LEAD, pd.NA),
                "chemprop_only_retained": len(fresh_positions),
                "chemprop_only_ahead_of_priority": int(fresh_positions.lt(positions[LEAD]).sum())
                if LEAD in positions
                else pd.NA,
            }
            top = retained.head(3)
            records.append({**rec, **{f"top{i}": name for i, name in enumerate(top.index, 1)}})
            table = top[["RF", "Chemprop", "nearest_train_similarity", "scaffold", *endpoints]].reset_index()
            table.insert(0, "rank", range(1, len(table) + 1))
            finalists.append(table.assign(activity_gate=g, rank_model=ranker, admet_rule=label))
    summary = pd.DataFrame(records)
    summary["priority_rank"] = summary.priority_rank.astype("Int64")
    return (
        summary,
        pd.concat(finalists, ignore_index=True),
        pd.DataFrame(cutoffs).rename_axis("endpoint").reset_index(),
    )


def write_table(frame, path):
    if path.suffix == ".gz":
        with (
            path.open("wb") as handle,
            gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as zipped,
        ):
            frame.to_csv(zipped, index=False, lineterminator="\n")
    else:
        frame.to_csv(path, index=False, lineterminator="\n")


def run(output, rerun_admet):
    from added_admet import extension

    rule = load(EXP / "screening/protocol.json")
    gate = load(AUDIT / "admet_gate.json")
    pool, flow, inventory = collect(rule)
    rf_ids = pool.index[pool.RF_eligible]
    original = index_by_id(pd.read_csv(FULL / "selection/qualified.csv.gz"))
    if not original.index.sort_values().equals(rf_ids.sort_values()) or not np.array_equal(
        pool.loc[original.index, "smiles"].to_numpy(), original.smiles.to_numpy()
    ):
        raise ValueError("The RF arm does not replay the original qualified parents")
    old = index_by_id(pd.read_csv(ARCHIVED).query("role=='qualified'"))
    if digest(ARCHIVED) != gate["predictions_sha256"] or not old.index.sort_values().equals(
        rf_ids.sort_values()
    ):
        raise ValueError("Incomplete historical ADMET coverage")
    cols = [q["endpoint"] for q in gate["thresholds"]]
    added_ids = pool.index.difference(old.index)
    extra_path = output / EXTRA if rerun_admet or not (HERE / EXTRA).exists() else HERE / EXTRA
    print(
        f"RF {len(rf_ids):,}; Chemprop {int(pool.Chemprop_eligible.sum()):,}; new ADMET {len(added_ids):,}",
        flush=True,
    )
    if extra_path.parent == output:
        extension(pool.loc[added_ids, ["smiles"]], old, cols, extra_path, LEAD)
    extra_run_path = extra_path.with_name("added_admet_run.json")
    extra_run = load(extra_run_path)
    if (
        extra_run["fresh_parents"] != len(added_ids)
        or extra_run["prediction_sha256"] != digest(extra_path)
        or extra_run["model_manifest_sha256"] != digest(EXP / "admet_full/predict_manifest.json")
        or extra_run["endpoints_exported"] != cols
    ):
        raise ValueError("The additional ADMET predictions disagree with their run record")
    new = index_by_id(pd.read_csv(extra_path))
    if not new.index.sort_values().equals(added_ids.sort_values()):
        raise ValueError("The extension does not cover exactly the additional Chemprop parents")
    combined = pd.concat([old[["smiles", *cols]], new[["smiles", *cols]]], verify_integrity=True).reindex(
        pool.index
    )
    if not pool.smiles.equals(combined.smiles) or not np.isfinite(combined[cols]).all().all():
        raise ValueError("ADMET estimates and released structures disagree")
    pool = pool.join(combined[cols], validate="one_to_one")
    summary, finalists, thresholds = scenarios(pool, gate)
    previous = pd.read_csv(AUDIT / "priority_sensitivity.csv")
    controls = previous.loc[previous.min_nearest_train_similarity.eq(rule["min_nearest_train_similarity"])]
    if set(zip(controls.ranking_model, controls.admet_rule)) != {
        (m, rule_name) for m in MODELS for rule_name in ("fixed", "median")
    }:
        raise ValueError("Original ranking controls must cover both models under both ADMET rules")
    for r in controls.itertuples():
        label = "RF_median" if r.admet_rule == "median" else "fixed"
        match = summary.loc[
            summary.activity_gate.eq("RF")
            & summary.rank_model.eq(r.ranking_model)
            & summary.admet_rule.eq(label)
        ].iloc[0]
        if (
            match.priority_rank,
            match.admet_pass,
            match.after_scaffold_cap,
            match.top1,
            match.top2,
            match.top3,
        ) != (r.priority_rank, r.eligible_parents, r.retained_parents, r.top1, r.top2, r.top3):
            raise ValueError(f"The RF-pool control differs for {r.ranking_model}, {label}: {match.to_dict()}")
    frozen_flow_path = EXP / "scaffold_quota/screening_funnel.csv"
    frozen_flow = pd.read_csv(frozen_flow_path).set_index("stage")["count"]
    for new_stage, old_stage in (
        ("activity", "predicted_activity"),
        ("reference_dissimilarity", "bitopertin_dissimilarity"),
        ("nearest_train_support", "nearest_train_support"),
        ("physicochemical", "physicochemical"),
        ("ro5", "ro5_pass"),
    ):
        if flow["RF"][new_stage] != frozen_flow.loc[old_stage]:
            raise ValueError(f"The RF count differs at stage {new_stage}")
    counts = {
        "rf_only": int((pool.RF_eligible & ~pool.Chemprop_eligible).sum()),
        "both": int((pool.RF_eligible & pool.Chemprop_eligible).sum()),
        "chemprop_only": len(added_ids),
    }
    retained_overlap = []
    for (activity_gate, admet_rule), group in summary.groupby(["activity_gate", "admet_rule"], sort=False):
        rf_kept = pool[f"rank_{activity_gate}_RF_{admet_rule}"].notna()
        deep_kept = pool[f"rank_{activity_gate}_Chemprop_{admet_rule}"].notna()
        if group.admet_pass.nunique() != 1:
            raise ValueError("Both rankers must start from the same ADMET-qualified population")
        retained_overlap.append(
            {
                "activity_gate": activity_gate,
                "admet_rule": admet_rule,
                "shared_before_cap": int(group.admet_pass.iloc[0]),
                "shared_after_cap": int((rf_kept & deep_kept).sum()),
                "rf_only_after_cap": int((rf_kept & ~deep_kept).sum()),
                "chemprop_only_after_cap": int((deep_kept & ~rf_kept).sum()),
            }
        )
    paths = [
        FULL / "results/score_manifest.json",
        FULL / "chemprop_results/chemprop_manifest.json",
        FULL / "selection/model_coverage.json",
        GATES / "manifest.json",
        GATES / "parent_gates.sqlite",
        EXP / "ro5_audit/audit.json",
        EXP / "screening/protocol.json",
        AUDIT / "admet_gate.json",
        AUDIT / "priority_sensitivity.csv",
        ARCHIVED,
        EXP / "admet_full/predict_manifest.json",
        EXP / "ro5_audit/id_ro5.csv.gz",
        FULL / "selection/qualified.csv.gz",
        frozen_flow_path,
        AUDIT / "admet_finalists.csv",
    ]
    manifest = {
        "inventory": inventory,
        "pool_overlap_after_ro5": counts,
        "retained_overlap_by_ranker": retained_overlap,
        "compared_within_original_rf_pool": True,
        "priority_id": LEAD,
        "input_sha256": {p.relative_to(EXP).as_posix(): digest(p) for p in paths},
        "added_parent_admet_sha256": digest(extra_path),
        "admet_run_sha256": digest(extra_run_path),
    }
    (output / "audit.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")
    write_table(pd.DataFrame(flow).rename_axis("stage").reset_index(), output / "flow.csv")
    write_table(summary, output / "comparison.csv")
    write_table(finalists, output / "top_three.csv")
    write_table(thresholds, output / "admet_thresholds.csv")
    write_table(
        pool.sort_values("numeric_id").drop(columns="numeric_id").reset_index(), output / "parents.csv.gz"
    )
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Compare recomputed output with the archived files"
    )
    parser.add_argument(
        "--rerun-admet",
        action="store_true",
        help="Recalculate the additional parents with the original ensembles",
    )
    args = parser.parse_args()
    with TemporaryDirectory(dir=HERE) as dirname:
        output = Path(dirname)
        run(output, args.rerun_admet)
        generated = list(output.iterdir())
        for path in generated:
            target = HERE / path.name
            if args.check:
                if not target.is_file() or digest(path) != digest(target):
                    raise ValueError(f"Changed calculation: {path.name}")
            else:
                path.replace(target)
        if args.check:
            print(f"Verified {len(generated)} recomputed files byte-for-byte.")
