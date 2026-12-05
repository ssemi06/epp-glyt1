"""Replay archived AiZynthFinder labels using frozen scores on the complete published test splits."""
import ast
import gzip
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Contrib.SA_Score import sascorer
from sklearn.metrics import average_precision_score, confusion_matrix, roc_auc_score

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
from rascore.rascore_model import score_smiles as ra_predict
from scscore.scscore_model import score_smiles as sc_predict

ARCHIVE = HERE / "author_data.zip"
COMMIT = "cb77db503ee5cbf0e8bb8963df6e5b76b3a94f06"
ROOT_URL = f"https://github.com/reymond-group/RAscore/blob/{COMMIT}"
DATA_SHA = "f73b3028592ff95feeeb2f4e0285005d956976c810a3818fc399c20480979ef3"
METRIC_SHA = "e51920c71580aeec49b0bc46fd4a1d508de5466a216f0acde3db23502489cb2f"
PANELS = {"ChEMBL": ("chembl", 19935), "GDB ChEMBL": ("gdbchembl", 10001), "GDB MedChem": ("gdbmedchem", 9978)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(archive, token, split):
    table = pd.read_csv(archive.open(f"data/uspto_{token}_classification_{split}.csv"))
    table.columns = ["source_row", "smiles", "solved", "panel"]
    if (not table.source_row.is_unique or table.isna().any().any()
            or not table.solved.isin([0, 1]).all()):
        raise ValueError(f"Invalid record in {token}/{split}")
    return table


def save_compressed(table, path):
    with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
        table.to_csv(out, index=False, lineterminator="\n")


def keras_auc_200(labels, scores):
    """Reproduce the uniform-threshold interpolation used by the authors' tf.keras.metrics.AUC()."""
    thresholds = np.r_[-1e-7, np.arange(1, 199, dtype=float) / 199, 1 + 1e-7]
    rates = []
    for label in [0, 1]:
        values = np.sort(scores[labels == label])
        rates.append((1 - np.searchsorted(values, thresholds, side="right") / len(values))[::-1])
    fpr, tpr = rates
    return float(np.trapezoid(tpr, fpr))


def run():
    if digest(ARCHIVE) != DATA_SHA or digest(HERE / "author_metrics.json") != METRIC_SHA:
        raise ValueError("Published test data or reference metrics changed")
    published = ast.literal_eval(json.loads((HERE / "author_metrics.json").read_text(encoding="utf-8")))
    tests, summaries = [], []
    with ZipFile(ARCHIVE) as archive:
        train = source(archive, "chembl", "train")
        train_smiles, train_ids = set(train.smiles), set(train.source_row)
        for name, (token, size) in PANELS.items():
            data = source(archive, token, "test")
            if len(data) != size or not data.panel.eq(name).all():
                raise ValueError(f"Unexpected author panel: {name}")
            overlaps = data.smiles.isin(train_smiles)
            if name == "ChEMBL" and (overlaps.any() or data.source_row.isin(train_ids).any()):
                raise ValueError("The official ChEMBL split overlaps the training records")
            data["exact_smiles_in_chembl_train"] = overlaps
            valid = np.ones(size, dtype=bool)
            sa = np.full(size, np.nan)
            for i, smiles in enumerate(data.smiles):
                mol = Chem.MolFromSmiles(smiles)
                if mol is None or mol.GetNumAtoms() == 0:
                    valid[i] = False
                else:
                    sa[i] = sascorer.calculateScore(mol)
            data["sa_score"] = sa
            data["scscore"] = np.nan
            data["rascore"] = np.nan
            data.loc[valid, "scscore"] = sc_predict(data.loc[valid, "smiles"])
            data.loc[valid, "rascore"] = ra_predict(data.loc[valid, "smiles"])
            labels = data.loc[valid, "solved"]
            scores = data.loc[valid, ["rascore", "scscore", "sa_score"]]
            if not np.isfinite(scores.to_numpy()).all():
                raise ValueError(f"Nonfinite scores in {name}")
            tn, fp, fn, tp = confusion_matrix(labels, scores.rascore.gt(0.5), labels=[0, 1]).ravel()
            summaries.append(dict(panel=name, rows=len(data), scored=int(valid.sum()), solved=int(labels.sum()),
                                  unsolved=int((labels == 0).sum()), exact_smiles_in_chembl_train=int(overlaps.sum()),
                                  threshold=0.5, scores_equal_threshold=int((scores.rascore == 0.5).sum()),
                                  tp=int(tp), fp=int(fp), tn=int(tn), fn=int(fn),
                                  accuracy=(tp + tn) / len(labels), sensitivity=tp / (tp + fn),
                                  specificity=tn / (tn + fp), balanced_accuracy=(tp/(tp+fn) + tn/(tn+fp))/2,
                                  auroc_ra=roc_auc_score(labels, scores.rascore),
                                  auroc_ra_keras_200=keras_auc_200(labels, scores.rascore),
                                  auroc_sc=roc_auc_score(labels, -scores.scscore),
                                  auroc_sa=roc_auc_score(labels, -scores.sa_score),
                                  average_precision_ra=average_precision_score(labels, scores.rascore)))
            tests.append(data)
            print(name, summaries[-1], flush=True)
    predictions = pd.concat(tests, ignore_index=True)
    metrics = pd.DataFrame(summaries)
    save_compressed(predictions, HERE / "test_predictions.csv.gz")
    metrics.to_csv(HERE / "metrics.csv", index=False, lineterminator="\n")
    observed = metrics.iloc[0]
    difference = {k: int(observed[k]) - int(published[v]) for k, v in
                  [("tp", "true_positives"), ("fp", "false_positives"), ("tn", "true_negatives"), ("fn", "false_negatives")]}
    metadata = dict(
        source_zip=f"{ROOT_URL}/data/data.zip", source_sha256=DATA_SHA,
        author_reference_metrics_url=f"{ROOT_URL}/RAscore/models/DNN_chembl_fcfp_counts/metrics.json",
        author_reference_metrics_sha256=METRIC_SHA, paper="https://doi.org/10.1039/D0SC05401A",
        local_rdkit=rdBase.rdkitVersion, trained_model="Published ChEMBL USPTO FCFP6-count DNN in all three panels",
        label="A route was found by the authors' AiZynthFinder setup for this target (binary activity in source CSV).",
        evaluation="Entire author-designated test file per panel. No tuning or standardization. Compare the fixed ChEMBL network on GDB as domain transfer. Raw stored SMILES overlap is counted exactly as written. Source IDs are original file indices.",
        threshold="RAscore > 0.5 for comparison with the authors' TensorFlow binary metrics. Equal-score counts documented separately.",
        ranking="Higher RAscore, lower SCScore and lower Ertl SA are treated as evidence for a solved label. AUROC uses the unrounded continuous scores.",
        chembl_train_count=len(train), author_chembl_rounded_auc=published["auc"],
        author_chembl_rounded_binary_accuracy=published["binary_accuracy"],
        observed_minus_published_confusion=difference,
        reproduced_binned_auc_to_published_precision=bool(round(float(observed.auroc_ra_keras_200), 2) == published["auc"]),
        published_auc_method=f"{ROOT_URL}/model_building/builder_dnn.py invokes tf.keras.metrics.AUC() with 200 uniformly distributed thresholds. The comparison uses the 200-threshold result (auroc_ra_keras_200). auroc_ra uses the ranking of all continuous scores.",
        external_weights_sha256={"ra": digest(PARENT / "rascore/chembl_fcfp6.npz"),
                                 "sc": digest(PARENT / "scscore/model.ckpt-10654.as_numpy.json.gz"),
                                 "sa": digest(Path(sascorer.__file__).with_name("fpscores.pkl.gz"))},
        source_digests={f: digest(HERE / f) for f in ["benchmark.py", "upstream_license.txt"]},
        scorer_code_sha256={str(f.relative_to(PARENT)): digest(f) for f in
                            (PARENT / "rascore/rascore_model.py", PARENT / "scscore/scscore_model.py")},
        output_sha256={f: digest(HERE / f) for f in ["test_predictions.csv.gz", "metrics.csv"]},
    )
    (HERE / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run()

