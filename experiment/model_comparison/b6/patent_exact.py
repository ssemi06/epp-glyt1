"""Evaluate the frozen original models on the A-5 BI family's 137 exact human uptake IC50s.

Supplementary external regression evaluation. The two original bounds-only patent panels
remain separate. Use all BI examples accepted by the existing A-5 source audit and no
model fitted to those A-5 additions. The measured labels were already available.
"""
import json
import sys

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy.stats import spearmanr

from fit import HERE, EXP, calculate_descriptors, read_table, score, sha256, transform

sys.path.insert(0, str(EXP))
from screen import connectivity
from week2_validation.predict import frozen_predictions

SOURCE = EXP / "data_expansion/original_uptake_additions.csv"
SOURCE_SHA = "c3a73b719031b7864f1d11a5e72d67f3c44fc988c9e38555e1dd37959d92bc5e"


def main():
    if sha256(SOURCE) != SOURCE_SHA:
        raise ValueError("BI data differ from the source-audited A-5 archive")
    panel = read_table(SOURCE).query("source == 'BI_patent'").copy()
    splits = read_table(EXP / "model_results/splits.csv")
    controls = read_table(EXP / "full_library/selection/representatives_all_models.csv")
    originals = splits.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)))
    other_patents = read_table(EXP / "week2_validation/predictions.csv")
    panel_keys = set(panel.parent_connectivity)
    if (len(panel) != 137 or not panel.molecule_id.is_unique or not panel.smiles.is_unique
            or not panel.document_id.eq("US9233953B2").all() or not panel.nM.gt(0).all()
            or panel_keys.intersection(originals) or panel_keys.intersection(other_patents.parent_connectivity)
            or panel.document_id.isin(other_patents.patent_id).any()):
        raise ValueError("Unexpected overlap, labels or size in the supplementary patent")
    np.testing.assert_allclose(panel.pIC50, 9 - np.log10(panel.nM), rtol=0, atol=1e-9)
    panel = panel.set_index("molecule_id", verify_integrity=True)
    plan = json.loads((HERE / "protocol.json").read_bytes())
    manifest = json.loads((HERE / "model_manifest.json").read_bytes())
    for file in ["booster.txt", "features.csv"]:
        if sha256(HERE / file) != manifest["outputs_sha256"][file]:
            raise ValueError(f"Changed B-6 checkpoint component: {file}")
    features = read_table(HERE / "features.csv").set_index("descriptor", verify_integrity=True)
    booster = lgb.Booster(model_str=(HERE / "booster.txt").read_text(encoding="utf-8"))
    matrix = transform(calculate_descriptors(panel.smiles, plan["descriptors"]), features)
    panel["LightGBM"] = score(booster, matrix)
    all_inputs = pd.concat([controls[["molecule_id", "smiles"]], panel.reset_index()[["molecule_id", "smiles"]]])
    baseline, audit = frozen_predictions(all_inputs)
    baseline = baseline.set_index("molecule_id", verify_integrity=True)
    np.testing.assert_allclose(baseline.loc[controls.molecule_id, ["rf_pic50", "chemprop_pic50"]],
                               controls[["predicted_pIC50", "chemprop_pIC50"]], atol=1e-4, rtol=0)
    panel = panel.join(baseline[["rf_pic50", "chemprop_pic50"]]).rename(
        columns={"rf_pic50": "RandomForest", "chemprop_pic50": "Chemprop"})
    panel["TrainMedian"] = splits.loc[splits.split.eq("train"), "pIC50"].median()
    models = ["TrainMedian", "RandomForest", "Chemprop", "LightGBM"]
    if not np.isfinite(panel[models].to_numpy()).all():
        raise ValueError("Missing external prediction")
    metrics = []
    for model in models:
        diff = panel[model] - panel.pIC50
        rho = spearmanr(panel[model], panel.pIC50).statistic if panel[model].nunique() > 1 else np.nan
        metrics.append(dict(model=model, n=len(panel), scaffolds=panel.scaffold.nunique(), MAE=diff.abs().mean(),
                            RMSE=np.sqrt((diff**2).mean()), spearman_rho=rho, mean_signed_error=diff.mean()))
    fields = ["document_id", "assay_id", "record", "smiles", "scaffold", "nM", "pIC50", *models]
    panel[fields].to_csv(HERE / "patent_exact_predictions.csv", lineterminator="\n")
    pd.DataFrame(metrics).to_csv(HERE / "patent_exact_metrics.csv", index=False, lineterminator="\n")
    note = dict(document="US9233953B2", source_sha256=SOURCE_SHA, counts=len(panel), scaffolds=panel.scaffold.nunique(),
                original_305_shared_parent_keys=len(panel_keys.intersection(originals)),
                original_213_shared_scaffolds=len(set(panel.scaffold) & set(splits.loc[splits.split.eq("train"), "scaffold"])),
                published_a5_exclusions="See data_expansion/uptake_audit.csv. Only the source-audited BI exact panel was used.",
                frozen_controls=audit, original_fit_rows=213, b6_checkpoint_sha256=sha256(HERE / "booster.txt"),
                script_sha256=sha256(HERE / "patent_exact.py"),
                outputs_sha256={f: sha256(HERE / f) for f in ["patent_exact_predictions.csv", "patent_exact_metrics.csv"]})
    (HERE / "patent_exact_manifest.json").write_text(json.dumps(note, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
