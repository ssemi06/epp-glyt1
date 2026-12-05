"""Compare held-out scores within the same assay and against RF on identical scaffold splits."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
MODELS = ["RandomForest", "Chemprop", "ChemBERTa-2", "ChemBERTa-2 atom-aware"]
VARIANTS = {"official": MODELS[2], "atom_aware": MODELS[3]}


def same_assay_counts(group, model, cutoff):
    """Count all strong/weak orderings within each document/assay, giving half credit to ties."""
    correct, pairs, mixed_assays = 0.0, 0, 0
    for _, assay in group.groupby(["document_id", "assay_id"]):
        strong = assay.loc[assay.pIC50.ge(cutoff), model].to_numpy()
        weak = assay.loc[assay.pIC50.lt(cutoff), model].to_numpy()
        if len(strong) and len(weak):
            delta = strong[:, None] - weak
            correct += np.count_nonzero(delta > 0) + 0.5 * np.count_nonzero(delta == 0)
            pairs += delta.size
            mixed_assays += 1
    return correct, pairs, mixed_assays


def main():
    plan = json.loads((HERE / "protocol.json").read_bytes())
    seed = plan["reference_seed"]
    primary = pd.read_csv(HERE / "primary/predictions.csv")
    prior = pd.read_csv(EXP / "model_results/predictions.csv").assign(split_seed=seed)
    test = pd.concat([primary, prior], ignore_index=True).query("split == 'test'").copy()
    keys = ["split_seed", "molecule_id"]
    test = test.set_index(keys)
    if not test.index.is_unique:
        raise ValueError("Each molecule must occur once per test split")
    abi = pd.read_csv(HERE / "tokenizer/predictions.csv")
    for variant, model in VARIANTS.items():
        sub = abi.loc[abi.variant.eq(variant)]
        folder = EXP / "model_comparison/b2"
        archived = pd.read_csv((folder if variant == "official" else folder / variant) / "predictions.csv")
        combined = pd.concat([sub, archived.assign(split_seed=seed)]).query("split == 'test'")
        combined = combined.set_index(keys)
        pd.testing.assert_index_equal(combined.index.sort_values(), test.index.sort_values())
        combined = combined.loc[test.index]
        pd.testing.assert_frame_equal(test[["smiles", "scaffold", "pIC50"]], combined[["smiles", "scaffold", "pIC50"]])
        test[model] = combined.predicted_pIC50
    assay = pd.read_csv(EXP / "data/curated.csv", usecols=["molecule_id", "assay_id", "document_id"])
    test = test.reset_index().merge(assay, on="molecule_id", validate="many_to_one", how="left")
    if test[["assay_id", "document_id", *MODELS]].isna().any().any():
        raise ValueError("Every evaluated prediction must have a measured assay context")
    rows, cutoff = [], plan["active_cutoff_pIC50"]
    for current, group in test.groupby("split_seed"):
        truth = group.pIC50.ge(cutoff)
        total_pairs = int(truth.sum() * (~truth).sum())
        reference_mae = (group.RandomForest - group.pIC50).abs().mean()
        for model in MODELS:
            correct, pairs, mixed_assays = same_assay_counts(group, model, cutoff)
            mae = (group[model] - group.pIC50).abs().mean()
            rows.append({"split_seed": current, "historical": current == seed, "model": model,
                         "MAE": mae, "delta_MAE_vs_RF": mae - reference_mae,
                         "pooled_AUROC": roc_auc_score(truth, group[model]) if total_pairs else np.nan,
                         "pooled_pairs": total_pairs, "within_assay_pairs": pairs,
                         "within_assay_mixed_assays": mixed_assays, "within_assay_correct_credit": correct,
                         "within_assay_AUROC": correct / pairs if pairs else np.nan})
    out = pd.DataFrame(rows)
    if set(out.split_seed) != {*plan["split_seeds"], seed}:
        raise ValueError("Missing evaluation split")
    out.to_csv(HERE / "test_assay_comparisons.csv", index=False)
    print(out[~out.historical].groupby("model")[["MAE", "delta_MAE_vs_RF", "pooled_AUROC",
                                                "within_assay_AUROC"]].median().round(4))


if __name__ == "__main__":
    main()
