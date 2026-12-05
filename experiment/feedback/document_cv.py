"""Evaluate the original GlyT1 model specifications on entirely held-out documents."""
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold

OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
sys.path.insert(0, str(EXPERIMENT))
import model

MODELS = ("TrainMedian", "RandomForest", "Chemprop")


@lru_cache(maxsize=None)
def parent_key(standardized_smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(standardized_smiles), isomericSmiles=False)


def document_data():
    membership = pd.read_csv(model.RESULTS / "splits.csv", usecols=["molecule_id", "split"])
    dev = membership[membership.split.isin(["train", "validation"])]
    frame = dev.merge(pd.read_csv(model.CURATED), on="molecule_id", validate="one_to_one")
    if len(frame) != len(dev) or frame.smiles.duplicated().any() or frame.document_id.isna().any():
        raise ValueError("Incomplete development data, duplicate structures or missing documents")
    frame = frame.sort_values("smiles").reset_index(drop=True)
    frame["parent"] = frame.smiles.map(parent_key)

    # An unused activity can still document a compound in a held-out paper.
    # Restrict to development structures/parents and never load their assay values here.
    audit = pd.read_csv(EXPERIMENT / "data/measurement_audit.csv",
                        usecols=["document_id", "smiles", "first_exclusion"])
    audit = audit.dropna(subset=["smiles", "document_id"]).copy()
    audit["parent"] = audit.smiles.map(parent_key)
    audit = audit[audit.parent.isin(frame.parent)]
    included_docs = audit[audit.first_exclusion.eq("included")].groupby("smiles").document_id.agg(set)
    if any(included_docs[s] != {d} for s, d in zip(frame.smiles, frame.document_id)):
        raise ValueError("A curated label draws on a different document")
    return frame, audit, int(membership.split.eq("test").sum())


def partition(frame, audit, held_document, fold_index):
    held = frame[frame.document_id == held_document]
    available = frame[frame.document_id != held_document]
    outer_keys = set(audit.loc[audit.document_id == held_document, "parent"])
    remaining = available[~available.parent.isin(outer_keys)]
    # Six size-balanced groups of documents. Rotate the early-stopping group across folds.
    inner_folds = list(GroupKFold(n_splits=6).split(remaining, groups=remaining.document_id))
    fit_index, val_index = inner_folds[fold_index % len(inner_folds)]
    fit, validation = remaining.iloc[fit_index], remaining.iloc[val_index]
    inner_keys = set(audit.loc[audit.document_id.isin(validation.document_id), "parent"])
    fit = fit[~fit.parent.isin(inner_keys)]
    groups = (fit, validation, held)
    for i, left in enumerate(groups):
        for right in groups[i + 1:]:
            for key in ("molecule_id", "smiles", "parent", "document_id", "assay_id"):
                if set(left[key]) & set(right[key]):
                    raise ValueError(f"Leakage in {key} for {held_document}")
    return fit, validation, held, len(available) - len(remaining), len(fit_index) - len(fit)


def evaluate(frame, audit):
    features = model.fingerprint_matrix(frame.smiles)
    config = model.PROTOCOL["random_forest"]
    rows, summaries = [], []
    for i, document in enumerate(sorted(frame.document_id.unique())):
        fit, validation, held, outer_purge, inner_purge = partition(frame, audit, document, i)
        forest = RandomForestRegressor(n_estimators=config["trees"], min_samples_leaf=config["min_samples_leaf"],
                                       random_state=model.SEED, n_jobs=1)
        forest.fit(features[fit.index], fit.pIC50)
        net, bundle, history = model.fit_chemprop(fit, validation)
        predictions = held[["document_id", "assay_id", "molecule_id", "split", "scaffold", "pIC50"]].copy()
        predictions["TrainMedian"] = fit.pIC50.median()
        predictions["RandomForest"] = forest.predict(features[held.index])
        predictions["Chemprop"] = model.graph_predict(net, model.graphs(held.smiles), bundle["mean"], bundle["scale"])
        predictions["scaffold_seen_in_fit"] = held.scaffold.isin(fit.scaffold)
        stats = {
            "document_id": document, "molecules": len(held), "scaffolds": held.scaffold.nunique(),
            "assays": held.assay_id.nunique(), "molecules_on_fit_scaffolds": int(predictions.scaffold_seen_in_fit.sum()),
            "fit_molecules": len(fit), "fit_documents": fit.document_id.nunique(),
            "early_stopping_molecules": len(validation), "early_stopping_documents": "|".join(sorted(validation.document_id.unique())),
            "outer_parent_purges": outer_purge, "inner_parent_purges": inner_purge,
            "chemprop_best_epoch": bundle["epoch"], "chemprop_epochs_run": len(history),
        }
        for name in MODELS:
            predictions[name + "_absolute_error"] = (predictions[name] - predictions.pIC50).abs()
            stats[name + "_MAE"] = predictions[name + "_absolute_error"].mean()
        summaries.append(stats)
        rows.append(predictions)
        print(f"{i + 1:2d}  {document}  {len(held):2d} molecules  "
              f"RF MAE {stats['RandomForest_MAE']:.3f}  Chemprop MAE {stats['Chemprop_MAE']:.3f}", flush=True)
    return pd.concat(rows, ignore_index=True), pd.DataFrame(summaries)


def main():
    frame, audit, excluded_test = document_data()
    predictions, documents = evaluate(frame, audit)
    if set(predictions.molecule_id) != set(frame.molecule_id) or predictions.molecule_id.duplicated().any():
        raise ValueError("Incomplete out-of-document coverage")
    if not np.isfinite(predictions[list(MODELS)].to_numpy()).all():
        raise ValueError("Nonfinite out-of-document prediction")
    scores = {
        name: {"molecule_weighted_MAE": predictions[name + "_absolute_error"].mean(),
               "equal_document_weighted_MAE": documents[name + "_MAE"].mean(),
               "min_document_MAE": documents[name + "_MAE"].min(),
               "max_document_MAE": documents[name + "_MAE"].max()}
        for name in MODELS
    }
    summary = {
        "evaluation": "Leave one development document out in turn. Molecule-weighted MAE scores each unique structure once; macro MAE weights the documents equally.",
        "development_membership": frame.split.value_counts().to_dict(),
        "evaluated_documents": len(documents), "evaluated_molecules": len(predictions),
        "evaluated_scaffolds": int(frame.scaffold.nunique()), "excluded_original_test_molecules": excluded_test,
        "fit": "Each fold reserves one of six size-balanced groups of remaining documents for Chemprop early stopping. In lexicographic outer document order, inner fold i modulo 6 is reserved, without labels. RF, Chemprop and median share the remaining fit data. Scaffold overlap between publications is permitted and reported.",
        "molecules_on_scaffolds_seen_in_corresponding_fit": int(predictions.scaffold_seen_in_fit.sum()),
        "leakage": "Disjoint documents, assays, IDs, standardized isomeric SMILES and achiral parent connectivity between fit, early stopping and held-out sets. Purge outer/inner held-out parents using all audited activities for the corresponding documents, including excluded records.",
        "outer_parent_purges": int(documents.outer_parent_purges.sum()),
        "inner_parent_purges": int(documents.inner_parent_purges.sum()),
        "seed": model.SEED, "model_protocol_sha256": model.sha256(model.PROTOCOL_PATH),
        "source_sha256": {path.name: model.sha256(path) for path in
                          [model.CURATED, model.RESULTS / "splits.csv", EXPERIMENT / "data/measurement_audit.csv"]},
        "models": scores,
    }
    predictions.to_csv(OUT / "document_predictions.csv", index=False)
    documents.to_csv(OUT / "document_metrics.csv", index=False)
    (OUT / "document_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(scores, indent=2), flush=True)


if __name__ == "__main__":
    main()
