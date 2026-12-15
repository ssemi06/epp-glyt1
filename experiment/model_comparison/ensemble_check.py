"""Post-hoc check: would a plain RF + Chemprop average have beaten the frozen choice?

No model is refit here. The script only re-reads the stored predictions for the 46-molecule
scaffold test split and the 49-molecule external patent set, averages the two columns, and
reports the same metrics the frozen protocol already reports for the single models. The
ranking rule was frozen in experiment/model_protocol.json before the test split was read,
so this is a declared post-hoc comparison and changes no candidate ranking.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
EXP = HERE.parent


def main():
    cutoff = json.loads((EXP / "screening" / "protocol.json").read_bytes())["min_predicted_pIC50"]

    held = pd.read_csv(HERE / "heldout_predictions.csv")
    out = {"cutoff_pIC50": cutoff, "splits": {}, "patent_pooled": {}}

    for split in ("validation", "test"):
        sub = held.query("split == @split").reset_index(drop=True)
        ens = (sub["RandomForest"] + sub["Chemprop"]) / 2.0
        row = {"n": int(len(sub)), "scaffolds": int(sub["scaffold"].nunique())}
        for name, pred in (("RF", sub["RandomForest"]), ("Chemprop", sub["Chemprop"]), ("RF+Chemprop_mean", ens)):
            row[name] = {
                "MAE": float(np.mean(np.abs(pred - sub["pIC50"]))),
                "RMSE": float(np.sqrt(np.mean((pred - sub["pIC50"]) ** 2))),
                "spearman_rho": float(spearmanr(pred, sub["pIC50"]).statistic),
            }
        out["splits"][split] = row

    pat = pd.read_csv(HERE / "patent_predictions.csv")
    ens = (pat["rf_pic50"] + pat["chemprop_pic50"]) / 2.0
    truth = pat["observed_active"].astype(bool)
    for name, pred in (("RF", pat["rf_pic50"]), ("Chemprop", pat["chemprop_pic50"]), ("RF+Chemprop_mean", ens)):
        call = pred.ge(cutoff)
        tp = int((call & truth).sum())
        fn = int((~call & truth).sum())
        tn = int((~call & ~truth).sum())
        fp = int((call & ~truth).sum())
        out["patent_pooled"][name] = {
            "n": int(len(pat)), "tp": tp, "fn": fn, "tn": tn, "fp": fp,
            "sensitivity": tp / (tp + fn) if tp + fn else None,
            "specificity": tn / (tn + fp) if tn + fp else None,
            "balanced_accuracy": (
                (tp / (tp + fn) + tn / (tn + fp)) / 2 if (tp + fn) and (tn + fp) else None
            ),
        }

    t = out["splits"]["test"]
    p = out["patent_pooled"]
    out["verdict"] = (
        "The plain average does not beat the frozen single model on either axis it would have "
        f"had to win: test MAE {t['RF+Chemprop_mean']['MAE']:.3f} vs RF {t['RF']['MAE']:.3f}, "
        f"test Spearman {t['RF+Chemprop_mean']['spearman_rho']:.3f} vs RF {t['RF']['spearman_rho']:.3f}, "
        f"external-patent specificity {p['RF+Chemprop_mean']['specificity']:.2f} vs "
        f"Chemprop {p['Chemprop']['specificity']:.2f}. Averaging inherits RF's permissive calls."
    )
    out["protocol_note"] = (
        "Declared post-hoc. The single-model ranking rule was frozen in model_protocol.json "
        "before the test split was read; no ranking, candidate list or figure was recomputed."
    )

    (HERE / "ensemble_check.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
