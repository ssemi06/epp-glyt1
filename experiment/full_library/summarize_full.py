"""Check release-wide model coverage, compare predictions and draw the screened chemical space."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import finish, structure_figure, style

SELECT = HERE / "selection"
OUT = HERE / "figures"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def compare_models(representatives):
    rf = load(HERE / "results/score_manifest.json")
    graph = load(HERE / "chemprop_results/chemprop_manifest.json")
    experiment = load(HERE / "source_manifest.json")
    selection = load(SELECT / "selection_audit.json")
    rules = load(HERE.parent / "screening/protocol.json")
    if rf["source_rows"] != graph["rows"] or len(rf["shards"]) != len(graph["shards"]):
        raise ValueError("The two models' release coverage differs")
    if rf["source_rows"] + selection["without_canonical_smiles"] != selection["release_ids"]:
        raise ValueError("Incomplete release inventory")
    if (selection["release_inventory_sha256"] != experiment["inventory_sha256"]
            or rf["scored"] != selection["rf_scored_ids"]
            or rf["source_rows"] != experiment["ids_with_canonical_smiles"]
            or selection["release_ids"] != experiment["distinct_compound_ids"]):
        raise ValueError("Release, scoring and selection counts or inventory checksum differ")
    threshold = rules["min_predicted_pIC50"]
    sums = np.zeros(6, dtype=np.float64)
    counts = np.zeros((2, 2), dtype=np.int64)
    rep_ids = set(representatives.molecule_id)
    hits = []
    rng = np.random.default_rng(20261121)
    replay_sample = []
    pilot = pd.read_csv(HERE.parent / "screening/scored.csv", usecols=["molecule_id","predicted_pIC50"])
    pilot = pilot.set_index("molecule_id").predicted_pIC50
    pilot_replays = []
    for src, alt in zip(rf["shards"], graph["shards"], strict=True):
        if src["sha256"] != alt["signature"]["source_sha256"]:
            raise ValueError("Graph predictions reference a different score shard")
        forest = pd.read_csv(HERE / "results" / src["file"], usecols=["molecule_id", "predicted_pIC50"])
        deep = pd.read_csv(HERE / "chemprop_results" / alt["file"], usecols=["molecule_id", "chemprop_pIC50"])
        if not forest.molecule_id.equals(deep.molecule_id) or len(forest) != src["rows"]:
            raise ValueError("Model score IDs are not aligned in " + src["file"])
        x, y = forest.predicted_pIC50.to_numpy(), deep.chemprop_pIC50.to_numpy()
        valid = np.isfinite(x) & np.isfinite(y)
        a, b = x[valid], y[valid]
        if valid.any():
            i = int(rng.choice(np.flatnonzero(valid)))
            replay_sample.append({"molecule_id": forest.molecule_id.iloc[i], "predicted_pIC50": x[i],
                                  "chemprop_pIC50": y[i], "source": "one_paired_ID_per_shard"})
        sums += [len(a), a.sum(), b.sum(), np.dot(a,a), np.dot(b,b), np.dot(a,b)]
        grouping = (a >= threshold).astype(int)*2 + (b >= threshold).astype(int)
        counts += np.bincount(grouping, minlength=4).reshape(2, 2)
        hits.extend(deep[deep.molecule_id.isin(rep_ids)].to_dict("records"))
        shared = forest[forest.molecule_id.isin(pilot.index)].set_index("molecule_id").predicted_pIC50
        if not shared.empty:
            pilot_replays.append((shared - pilot.loc[shared.index]).abs())

    n, sx, sy, xx, yy, xy = sums
    if int(n) != counts.sum():
        raise ValueError("Incomplete overlap between models")
    corr = (xy - sx*sy/n) / np.sqrt((xx-sx*sx/n)*(yy-sy*sy/n))
    agreement = pd.DataFrame([{"rf_at_or_above_threshold": bool(i), "chemprop_at_or_above_threshold": bool(j),
                                "molecule_ids": int(counts[i,j])} for i in range(2) for j in range(2)])
    agreement.to_csv(SELECT / "model_agreement.csv", index=False)
    evidence = representatives.merge(pd.DataFrame(hits, columns=["molecule_id", "chemprop_pIC50"]),
                                     on="molecule_id", validate="one_to_one")
    if len(evidence) != len(representatives) or evidence.chemprop_pIC50.isna().any():
        raise ValueError("Missing a representative's D-MPNN prediction")
    admet = pd.read_csv(SELECT / "admet_profile.csv")
    evidence = evidence.merge(admet[["molecule_id","Caco2_Wang"]], on="molecule_id", validate="one_to_one")
    if len(evidence) != len(representatives):
        raise ValueError("Missing a representative's ADMET profile")
    train = pd.read_csv(HERE.parent / "model_results/splits.csv").query("split == 'train'")
    train = train.set_index("molecule_id")
    evidence["nearest_train_observed_pIC50"] = train.loc[evidence.nearest_train_id, "pIC50"].to_numpy()
    evidence.to_csv(SELECT / "representatives_all_models.csv", index=False)
    replay_sample.extend(evidence[["molecule_id","predicted_pIC50","chemprop_pIC50"]]
                         .assign(source="representative").to_dict("records"))
    pd.DataFrame(replay_sample).drop_duplicates("molecule_id", keep="last").to_csv(
        SELECT / "replay_sample.csv", index=False)
    previous = pd.concat(pilot_replays)
    if not previous.index.is_unique or set(previous.index) != set(pilot.index):
        raise ValueError("The complete library does not cover every previous screen ID")
    summary = {
        "unit": "ChEMBL molecule IDs, including duplicate parents and known target records",
        "inventory_sha256": selection["release_inventory_sha256"],
        "release_ids": selection["release_ids"], "release_no_canonical_smiles": selection["without_canonical_smiles"],
        "represented_in_structure_archive": rf["source_rows"], "rf_scored_ids": rf["scored"],
        "chemprop_scored_ids": graph["status_counts"]["scored"], "both_scored_ids": int(n),
        "pIC50_threshold": threshold, "prediction_pearson_r_over_paired_ids": float(corr),
        "mean_rf_prediction": sx/n, "mean_chemprop_prediction": sy/n,
        "pilot_ids_checked": len(previous), "pilot_scores_replayed_within_1e-8": int((previous <= 1e-8).sum()),
        "pilot_max_absolute_difference": float(previous.max()),
        "validation_test_max_abs_replay_error": graph["validation_test_max_abs_replay_error"],
        "ranking_model": "RandomForest chosen on validation MAE; Chemprop supplies a second prediction trained on the same labels",
    }
    (SELECT / "model_coverage.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def make_density_plot(representatives):
    density = pd.read_csv(SELECT / "screening_density.csv")
    audit = load(SELECT / "selection_audit.json")
    rules = load(HERE.parent / "screening/protocol.json")
    if int(density["count"].sum()) != audit["unique_external_parents"]:
        raise ValueError("Density bins do not reconcile to the external universe")
    ix = np.rint(density.similarity_bin_left.to_numpy()*100).astype(int)
    iy = np.rint(density.pIC50_bin_low.to_numpy()*20).astype(int)
    ymin, ymax = iy.min(), iy.max() + 1
    matrix = np.zeros((ymax-ymin, 100), dtype=np.int64)
    matrix[iy-ymin, ix] = density["count"]
    style()
    fig, ax = plt.subplots(figsize=(8.0,4.6), layout="constrained")
    mesh = ax.pcolormesh(np.arange(101)/100, np.arange(ymin, ymax+1)/20, np.ma.masked_equal(matrix,0),
                         cmap="viridis", norm=LogNorm(vmin=1, vmax=max(2, matrix.max())), rasterized=True)
    ax.axhline(rules["min_predicted_pIC50"], lw=1, ls="--", color="#B3590A")
    ax.axvline(rules["max_bitopertin_similarity"], lw=1, ls=":", color="#B3590A")
    for marker, row in zip(["D","^","s"], representatives.itertuples()):
        ax.scatter(row.bitopertin_similarity, row.predicted_pIC50, s=60, marker=marker,
                   facecolor="#FDD171", edgecolor="#182D43", label=row.molecule_id, zorder=4)
    ax.set(xlim=(0,1), xlabel="Tanimoto similarity to bitopertin",
           ylabel="Predicted GlyT1 uptake inhibition (RF pIC₅₀)")
    ax.set_title(f"Unique external parent structures (n = {audit['unique_external_parents']:,})",
                 loc="left", fontweight="bold", fontsize=12)
    if len(representatives):
        ax.legend(loc="lower right", fontsize=8)
    fig.colorbar(mesh, ax=ax, label="Structures per bin (log scale)", shrink=0.90)
    finish(fig, "external_screen.png", OUT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true", help="use already aggregated full-library tables")
    args = parser.parse_args()
    reps = pd.read_csv(SELECT / "representatives.csv").sort_values("rank")
    if not args.figures_only:
        compare_models(reps)
    OUT.mkdir(exist_ok=True)
    make_density_plot(reps)
    structure_figure(reps, screen=SELECT, folder=OUT)
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    structures = {}
    for row in reps.itertuples():
        mol = Chem.MolFromSmiles(row.smiles)
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
        structures[row.molecule_id] = (gen.GetFingerprint(mol), Chem.MolToSmiles(generic, isomericSmiles=False))
    pairs = []
    for (a, (fp1, core1)), (b, (fp2, core2)) in combinations(structures.items(), 2):
        pairs.append((a, b, DataStructs.TanimotoSimilarity(fp1, fp2), core1 == core2))
    pd.DataFrame(pairs, columns=["molecule_a","molecule_b","morgan_tanimoto","same_generic_murcko"]
                 ).to_csv(SELECT / "representative_similarity.csv", index=False)
    print("Regenerated external-library density and representative structures.")


if __name__ == "__main__":
    main()
