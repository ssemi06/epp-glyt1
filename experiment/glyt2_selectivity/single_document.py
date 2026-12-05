"""Challenge the single-target GlyT2 regressors on entirely held-out development documents."""
import json

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from single_task import OUT, SPLITS, METHODS, error_metrics, evaluate, fit_models, model, parent_key


def main():
    splits = pd.read_csv(SPLITS)
    dev = splits[splits.split.isin(["train", "validation"])].copy()
    audit_path = OUT / "curat_measurements.csv"
    audit = pd.read_csv(audit_path, usecols=["smiles", "document_id"]).dropna().drop_duplicates()
    audit["parent"] = audit.smiles.map(parent_key)
    if not set(zip(dev.document_id, dev.parent)) <= set(zip(audit.document_id, audit.parent)):
        raise ValueError("GlyT2 measurements lack document provenance")
    raw_parents = audit.groupby("document_id").parent.agg(set).to_dict()
    rows, allocations = [], []
    for i, doc in enumerate(sorted(dev.document_id.unique())):
        held = dev[dev.document_id.eq(doc)]
        others = dev[dev.document_id.ne(doc)]
        remaining = others[~others.parent.isin(raw_parents[doc])]
        details = {"document_id": doc, "held_structures": len(held), "held_assays": held.assay_id.nunique(),
                   "outer_parent_purges": len(others) - len(remaining)}
        documents = remaining.document_id.nunique()
        if documents < 2:
            allocations.append({**details, "status": "fewer_than_two_remaining_documents"})
            continue
        groups = GroupKFold(n_splits=min(6, documents))
        folds = list(groups.split(remaining, groups=remaining.document_id))
        fit_idx, val_idx = folds[i % len(folds)]
        val = remaining.iloc[val_idx]
        fit_rows = remaining.iloc[fit_idx]
        val_parents = set().union(*(raw_parents[d] for d in val.document_id.unique()))
        fit = fit_rows[~fit_rows.parent.isin(val_parents)]
        for field in ("parent", "molecule_id", "smiles", "document_id", "assay_id"):
            sets = [set(x[field]) for x in (fit, val, held)]
            if sets[0] & sets[1] or sets[0] & sets[2] or sets[1] & sets[2]:
                raise ValueError(f"Leakage in {field} for held document {doc}")
        details.update({"fit_documents": "|".join(sorted(fit.document_id.unique())),
                        "validation_documents": "|".join(sorted(val.document_id.unique())),
                        "fit_structures": len(fit), "val_structures": len(val),
                        "inner_parent_purges": len(fit_rows) - len(fit)})
        if len(fit) < 2 or fit.pIC50.nunique() < 2:
            allocations.append({**details, "status": "insufficient_distinct_fit_labels"})
            continue
        forest, net, checkpoint, _ = fit_models(fit, val)
        predictions = evaluate(forest, net, checkpoint, fit, held)
        predictions["scaffold_seen_in_document_fit"] = predictions.scaffold.isin(fit.scaffold)
        details.update({"status": "evaluated", "chemprop_best_epoch": checkpoint["epoch"]})
        rows.append(predictions)
        allocations.append(details)
        print(f"Held paper {doc}: {len(held)} structures evaluated.", flush=True)
    pd.DataFrame(allocations).to_csv(OUT / "single_document_folds.csv", index=False)
    summary = {
        "design": "Post-hoc sensitivity: once per development document, hold it out and purge fit/early-stop structures sharing any audited parent from that paper. Reserve a group of other complete documents for early stopping; purge their parents from fit. All models have identical fit rows. Original GlyT2 scaffold test molecules are excluded.",
        "inner_validation": "Up to six GroupKFold partitions of remaining publication IDs; choose outer-index modulo fold count, sorted outer document IDs. Folds without two remaining documents or two distinct fit labels are reported as unevaluable.",
        "development_documents": dev.document_id.nunique(), "development_structures": len(dev),
        "original_test_structures_excluded": int(splits.split.eq("test").sum()),
        "evaluated_documents": len(rows), "evaluated_structures": sum(map(len, rows)),
        "input_sha256": {p.name: model.sha256(p) for p in (SPLITS, audit_path, model.PROTOCOL_PATH)},
    }
    if rows:
        predictions = pd.concat(rows, ignore_index=True)
        if predictions.smiles.duplicated().any() or not set(predictions.smiles) <= set(dev.smiles):
            raise ValueError("Invalid out-of-publication predictions")
        predictions.to_csv(OUT / "single_document_predictions.csv", index=False)
        by_doc = pd.DataFrame([r for name, part in predictions.groupby("document_id")
                               for r in error_metrics(part, "document_id", name)])
        by_doc.to_csv(OUT / "single_document_metrics.csv", index=False)
        summary["pooled_MAE"] = {m: float(np.abs(predictions.pIC50 - predictions[m]).mean()) for m in METHODS}
        summary["unweighted_document_MAE"] = by_doc.groupby("model").MAE.mean().to_dict()
    (OUT / "single_document_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
