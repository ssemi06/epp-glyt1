"""Check the saved study independently from the training routines."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXP = OUT.parent


def check_manifest(prefix):
    record = json.loads((OUT / f"{prefix}_manifest.json").read_text(encoding="utf-8"))
    for root, group in [(EXP, "input_sha256"), (OUT, "output_sha256")]:
        for name, digest in record[group].items():
            if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"Checksum mismatch: {name}")


def check_scores(pred, metric):
    if len(pred) != metric.n or pred.molecule_id.nunique() != len(pred):
        raise ValueError("Evaluation panel contains duplicate or missing observations")
    score = pred[metric.model].to_numpy()
    active = pred.active.eq(1).to_numpy()
    called = score >= 0.5
    matrix = [sum(called & active), sum(~called & active), sum(~called & ~active), sum(called & ~active)]
    np.testing.assert_array_equal(matrix, [metric.tp, metric.fn, metric.tn, metric.fp])
    if active.any() and (~active).any():
        pos = score[active][:, None]
        neg = score[~active][None, :]
        auc = ((pos > neg).sum() + (pos == neg).sum() * 0.5) / (pos.size * neg.size)
        bal = 0.5 * (called[active].mean() + (~called[~active]).mean())
        np.testing.assert_allclose([auc, bal], [metric.AUROC, metric.balanced_accuracy], atol=1e-12)
    else:
        assert pd.isna(metric.AUROC) and pd.isna(metric.balanced_accuracy)
    if active.any():
        # Average precision equals positive-observation mean precision at its own tied score.
        precision = [active[score >= cutoff].mean() for cutoff in score[active]]
        np.testing.assert_allclose(np.mean(precision), metric.AP, atol=1e-12)


def validate(prefix):
    check_manifest(prefix)
    fits = pd.read_csv(OUT / f"{prefix}_fits.csv")
    preds = pd.read_csv(OUT / f"{prefix}_predictions.csv", float_precision="round_trip")
    metrics = pd.read_csv(OUT / f"{prefix}_metrics.csv")
    eligible = pd.read_csv(OUT / f"{prefix}_eligibility.csv")
    audit = pd.read_csv(OUT / "bounds_audit.csv")
    source = audit[audit.source_disposition.eq("candidate")]
    external = pd.read_csv(EXP / "week2_validation/predictions.csv")
    exact = pd.read_csv(EXP / "data/curated.csv")
    frozen = pd.read_csv(EXP / ("model_results/splits.csv" if prefix == "original" else "repeated_cv/splits.csv"))
    if prefix == "original":
        frozen["split_seed"] = fits.split_seed.iloc[0]
    for fit in fits.itertuples(index=False):
        partition = frozen[frozen.split_seed.eq(fit.split_seed)]
        added = eligible[eligible.split_seed.eq(fit.split_seed) & eligible.training_disposition.eq("added")]
        held = partition.loc[partition.split.isin(["validation", "test"]), "scaffold"]
        allowed = source[~source.scaffold.isin(held) & ~source.scaffold.isin(external.scaffold)]
        assert set(allowed.molecule_id) == set(added.molecule_id)
        train = partition[partition.split.eq("train")]
        active = int(train.pIC50.ge(6.5).sum())
        plus = fit.arm == "exact_plus_bounds"
        assert fit.train == len(train) + (len(allowed) if plus else 0)
        assert fit.active == active + (int(allowed.class_from_bound.eq("active_side").sum()) if plus else 0)
        assert fit.train_scaffolds == len(set(train.scaffold) | (set(allowed.scaffold) if plus else set()))
        rows = preds[preds.arm.eq(fit.arm) & preds.split_seed.eq(fit.split_seed)]
        for split, group in rows.groupby("split"):
            expected = (external.set_index("molecule_id").observed_active if split == "external" else
                        exact[exact.molecule_id.isin(partition.loc[partition.split.eq(split), "molecule_id"])]
                        .set_index("molecule_id").pIC50.ge(6.5))
            pd.testing.assert_series_equal(group.set_index("molecule_id").active.sort_index().astype(bool),
                                           expected.sort_index(), check_names=False)
        stats = metrics[metrics.arm.eq(fit.arm) & metrics.split_seed.eq(fit.split_seed)]
        for metric in stats.itertuples(index=False):
            group = rows[rows.split.eq(metric.split)]
            if metric.scope != "all":
                group = group[group.document_id.eq(metric.scope)]
            check_scores(group, metric)
    print(f"{prefix}: {len(fits) * 2} classifier fits, {len(metrics)} metric rows verified")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partitions", choices=["original", "repeated", "both"], default="both")
    choice = parser.parse_args().partitions
    for analysis in (["original", "repeated"] if choice == "both" else [choice]):
        validate(analysis)
