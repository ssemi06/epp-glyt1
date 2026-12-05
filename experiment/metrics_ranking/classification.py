"""Train and evaluate activity classifiers on the original document-held-out folds."""
import copy
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import torch
from chemprop import models, nn
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    average_precision_score, balanced_accuracy_score, log_loss, roc_auc_score,
)

OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
sys.path.insert(0, str(EXPERIMENT))
import model
from feedback import document_cv

MODELS = ("TrainPrevalence", "RandomForest", "Chemprop")
METRICS = ("AUROC", "AUPRC", "balanced_accuracy")
ACTIVE_THRESHOLD = 6.5
DECISION_THRESHOLD = 0.5
BOOTSTRAP_RESAMPLES = 20000
INTERVAL_METHOD = ("Paired percentile bootstrap on per-document metric differences versus the fit "
                   "prevalence baseline. Resample the eligible documents with replacement, keeping "
                   "the saved out-of-fold predictions fixed.")


def fit_graph_classifier(items, labels, fit, validation):
    cfg = model.PROTOCOL["chemprop"]
    torch.manual_seed(model.SEED)
    rng = np.random.default_rng(model.SEED)
    hidden = cfg["hidden_size"]
    mp = nn.BondMessagePassing(d_h=hidden, depth=cfg["depth"], dropout=cfg["dropout"])
    head = nn.BinaryClassificationFFN(
        input_dim=hidden, hidden_dim=hidden, n_layers=cfg["ffn_hidden_layers"],
        dropout=cfg["dropout"],
    )
    net = models.MPNN(mp, nn.MeanAggregation(), head)
    optimizer = torch.optim.Adam(net.parameters(), lr=cfg["learning_rate"])
    targets = torch.tensor(labels, dtype=torch.float32)
    val_graphs = [items[i] for i in validation.index]
    best_epoch, best_loss, best_state = 0, np.inf, None
    for epoch in range(1, cfg["max_epochs"] + 1):
        net.train()
        for indices, batch in model.graph_batches(items, rng.permutation(fit.index)):
            optimizer.zero_grad()
            logits = net.predictor.train_step(net.fingerprint(batch)).flatten()
            loss = torch.nn.functional.binary_cross_entropy_with_logits(logits, targets[indices])
            loss.backward()
            optimizer.step()
        val_prob = model.graph_predict(net, val_graphs, mean=0.0, scale=1.0)
        val_loss = log_loss(labels[validation.index], val_prob, labels=[0, 1])
        if val_loss < best_loss:
            best_epoch, best_loss = epoch, val_loss
            best_state = copy.deepcopy(net.state_dict())
        elif epoch - best_epoch >= cfg["patience"]:
            break
    net.load_state_dict(best_state)
    return net, best_epoch, epoch


def predict_all():
    frame, audit, original_test = document_cv.document_data()
    labels = frame.pIC50.ge(ACTIVE_THRESHOLD).to_numpy(dtype=int)
    features = model.fingerprint_matrix(frame.smiles)
    items = model.graphs(frame.smiles)
    cfg = model.PROTOCOL["random_forest"]
    folds, predictions = [], []
    for i, document in enumerate(sorted(frame.document_id.unique())):
        fit, validation, held, outer_purge, inner_purge = document_cv.partition(frame, audit, document, i)
        y_fit = labels[fit.index]
        if np.unique(y_fit).size != 2:
            raise ValueError(f"Training fold {document} lacks a class.")
        forest = RandomForestClassifier(
            n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
            max_features=1.0, random_state=model.SEED, n_jobs=1,
        ).fit(features[fit.index], y_fit)
        net, best, epochs = fit_graph_classifier(items, labels, fit, validation)
        scores = held[["document_id", "assay_id", "molecule_id", "split", "pIC50"]].copy()
        scores["active"] = labels[held.index]
        scores["TrainPrevalence"] = float(y_fit.mean())
        scores["RandomForest"] = forest.predict_proba(features[held.index])[:, 1]
        scores["Chemprop"] = model.graph_predict(net, [items[j] for j in held.index], 0.0, 1.0)
        predictions.append(scores)
        folds.append({
            "document_id": document, "fit_molecules": len(fit), "fit_active": int(y_fit.sum()),
            "fit_documents": fit.document_id.nunique(), "validation_molecules": len(validation),
            "validation_active": int(labels[validation.index].sum()),
            "validation_documents": "|".join(sorted(validation.document_id.unique())),
            "held_molecules": len(held), "held_active": int(scores.active.sum()),
            "outer_parent_purges": outer_purge, "inner_parent_purges": inner_purge,
            "chemprop_best_epoch": best, "chemprop_epochs_run": epochs,
        })
        print(f"{i + 1:2d}  {document}  held={len(held)}  best_epoch={best}", flush=True)
    predictions = pd.concat(predictions, ignore_index=True)
    if predictions.molecule_id.duplicated().any() or set(predictions.molecule_id) != set(frame.molecule_id):
        raise ValueError("Document predictions do not cover every development molecule once.")
    probs = predictions[list(MODELS)].to_numpy()
    if not (np.isfinite(probs).all() and np.all((0 <= probs) & (probs <= 1))):
        raise ValueError("Invalid probabilities.")
    return predictions, pd.DataFrame(folds), original_test


def metrics(rows, name):
    if rows.active.nunique() < 2:
        return {key: np.nan for key in METRICS}
    return {
        "AUROC": roc_auc_score(rows.active, rows[name]),
        "AUPRC": average_precision_score(rows.active, rows[name]),
        "balanced_accuracy": balanced_accuracy_score(rows.active, rows[name] >= DECISION_THRESHOLD),
    }


def evaluate(rows):
    doc_scores = []
    for doc, group in rows.groupby("document_id", sort=True):
        for name in MODELS:
            doc_scores.append({
                "document_id": doc, "model": name, "molecules": len(group),
                "active": int(group.active.sum()), "both_classes": group.active.nunique() == 2,
                **metrics(group, name),
            })
    documents = pd.DataFrame(doc_scores)
    scores = []
    for name in MODELS:
        eligible = documents[documents.both_classes & documents.model.eq(name)]
        scores.extend([
            {"scope": "two_class_document_macro", "model": name, "documents": len(eligible),
             "molecules": eligible.molecules.sum(), "active": eligible.active.sum(),
             **eligible[list(METRICS)].mean().to_dict()},
            {"scope": "pooled_oof", "model": name, "documents": rows.document_id.nunique(),
             "molecules": len(rows), "active": rows.active.sum(), **metrics(rows, name)},
        ])
    return documents, pd.DataFrame(scores)


def paired_delta(differences):
    draws = np.random.default_rng(model.SEED).integers(
        len(differences), size=(BOOTSTRAP_RESAMPLES, len(differences))
    )
    lower, upper = np.quantile(differences[draws].mean(axis=1), [0.025, 0.975])
    return {"delta": float(differences.mean()), "ci95_low": float(lower), "ci95_high": float(upper)}


def paired_intervals(documents):
    eligible = documents[documents.both_classes]
    baseline = eligible[eligible.model.eq("TrainPrevalence")].set_index("document_id")
    intervals = []
    for name in ("RandomForest", "Chemprop"):
        scores = eligible[eligible.model.eq(name)].set_index("document_id").loc[baseline.index]
        for metric in METRICS:
            differences = (scores[metric] - baseline[metric]).to_numpy()
            intervals.append({"model": name, "metric": metric, **paired_delta(differences),
                              "documents": len(baseline), "resamples": BOOTSTRAP_RESAMPLES, "seed": model.SEED})
    return pd.DataFrame(intervals)


def random_average_precision(documents):
    eligible = documents[documents.both_classes & documents.model.eq("TrainPrevalence")].set_index("document_id")
    expected = []
    for fold in eligible.itertuples():
        n, k = fold.molecules, fold.active
        harmonic_number = np.sum(1 / np.arange(1, n + 1))
        expected.append((k - 1) / (n - 1) + (n - k) / (n - 1) * harmonic_number / n)
    deltas = {}
    for name in ("RandomForest", "Chemprop"):
        scores = documents[documents.model.eq(name)].set_index("document_id").loc[eligible.index, "AUPRC"]
        deltas[name] = paired_delta(scores.to_numpy() - expected)
    return {
        "expected_macro_AP": float(np.mean(expected)),
        "definition": "Uniform random strict order within each eligible two-class document. For K active of N, expected AP is (K-1)/(N-1) + (N-K)/(N-1)*H_N/N, where H_N is the Nth harmonic number. Average documents equally. A completely tied probability score instead has AP=K/N.",
        "model_minus_random_expectation_paired_document_intervals": deltas,
    }


def main():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    rows, folds, original_test = predict_all()
    documents, summary = evaluate(rows)
    rows.to_csv(OUT / "classification_predictions.csv", index=False)
    folds.to_csv(OUT / "classification_folds.csv", index=False)
    documents.to_csv(OUT / "classification_document_metrics.csv", index=False)
    summary.to_csv(OUT / "classification_metrics.csv", index=False)
    paired_intervals(documents).to_csv(OUT / "classification_intervals.csv", index=False)
    sources = [model.CURATED, model.RESULTS / "splits.csv", EXPERIMENT / "data/measurement_audit.csv",
               model.PROTOCOL_PATH, EXPERIMENT / "model.py", EXPERIMENT / "feedback/document_cv.py"]
    metadata = {
        "active_pIC50_at_or_above": ACTIVE_THRESHOLD, "decision_probability_at_or_above": DECISION_THRESHOLD,
        "molecules": len(rows), "active": int(rows.active.sum()), "held_documents": len(folds),
        "original_test_molecules_excluded": original_test,
        "fit": "Same development-only document and parent-purged fit, early-stop and holdout partitions as feedback/document_cv.py. No censored or external records are used as labels.",
        "reference": "A constant probability in each fold equal to the proportion active in that fold's fit set.",
        "RF": "RandomForestClassifier with Gini criterion, no class weights, and max_features=1.0 to match the reference regressor's feature coverage. Fingerprints, tree count and leaf size follow model_protocol.json.",
        "Chemprop": "Original CPU bond-message-passing architecture with binary classification FFN. Unweighted BCE on logits, Adam, and the first minimum validation log loss under the original patience and epoch limit.",
        "aggregation": "Primary: arithmetic mean of document scores for documents containing both classes only. Secondary pooled out-of-fold includes single-class documents and compares scores across folds with different prevalences.",
        "AUPRC": "Noninterpolated average precision (recall-increment-weighted precision).",
        "random_order_average_precision": random_average_precision(documents),
        "balanced_accuracy": "Mean of sensitivity and specificity, fixed probability threshold of 0.5.",
        "intervals": INTERVAL_METHOD,
        "seed": model.SEED, "torch_CPU_threads": torch.get_num_threads(),
        "versions": {name: version(name) for name in ("chemprop", "torch", "scikit-learn", "rdkit", "pandas", "numpy")},
        "input_sha256": {str(path.relative_to(EXPERIMENT)): model.sha256(path) for path in sources},
    }
    (OUT / "classification_summary.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
