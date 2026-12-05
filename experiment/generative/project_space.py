"""Plot one joint t-SNE of original training, qualified ChEMBL and generated parent structures."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy.sparse import csr_matrix
from sklearn.decomposition import TruncatedSVD
from sklearn.manifold import TSNE
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from figures import BLUE, INK, OCHRE, finish, style
from full_library.select_features import MORGAN

SEED = 20261121
SEED_ID = "CHEMBL1314552"


def main():
    cols = ["molecule_id", "smiles"]
    train = pd.read_csv(EXP / "model_results/splits.csv").query("split == 'train'")[cols]
    qualified = pd.read_csv(EXP / "full_library/selection/qualified.csv.gz", usecols=cols)
    draws = pd.read_csv(HERE / "draw_audit.csv", usecols=[*cols, "status"])
    generated = draws.loc[draws.status.eq("first_connectivity"), cols]
    members = pd.concat([train.assign(cohort="train"), qualified.assign(cohort="qualified"),
                         generated.assign(cohort="generated")], ignore_index=True)
    if len(train) != 213 or len(qualified) != 24962 or members[cols].isna().any().any() or not members.molecule_id.is_unique:
        raise ValueError("Projection populations differ from source tables")
    smiles_codes, smiles = pd.factorize(members.smiles, sort=True)
    fp_rows = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            raise ValueError(f"Structure already accepted by screening could not be parsed: {s}")
        fp_rows.append(MORGAN.GetFingerprint(mol).GetOnBits())
    end = np.cumsum([0] + [len(bits) for bits in fp_rows], dtype=np.int64)
    indices = np.fromiter((i for bits in fp_rows for i in bits), dtype=np.int32, count=end[-1])
    matrix = csr_matrix((np.ones(indices.size, dtype=np.float32), indices, end), shape=(len(smiles), 2048))
    # Dense 50-dimensional coordinates keep the nearest-neighbor search feasible for all parents.
    reducer = TruncatedSVD(n_components=50, random_state=SEED)
    tsne = TSNE(perplexity=30, max_iter=750, init="pca", learning_rate="auto", angle=.5,
                random_state=SEED, n_jobs=4, verbose=1)
    with threadpool_limits(limits=4):
        components = reducer.fit_transform(matrix)
        xy = tsne.fit_transform(components)
    if not np.isfinite(xy).all():
        raise ValueError("Nonfinite projection coordinates")
    members[["x", "y"]] = xy[smiles_codes]
    members.drop(columns="smiles").to_csv(HERE / "projection.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    style()
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.1))
    seed = members.loc[members.molecule_id.eq(SEED_ID)].iloc[0]
    layers = [("qualified", "ChEMBL qualified", "#ADB9C3", 3, .52),
              ("train", "GlyT1 training", BLUE, 9, .80), ("generated", "REINVENT4", OCHRE, 10, .75)]
    for ax in axes:
        for cohort, label, color, size, alpha in layers:
            item = members.loc[members.cohort.eq(cohort)]
            ax.scatter(item.x, item.y, s=size, c=color, alpha=alpha, linewidths=0, label=f"{label}  ({len(item):,})")
        ax.scatter(seed.x, seed.y, s=115, marker="*", c="#E6BB38", edgecolors=INK, linewidths=.9, label="Seed  CHEMBL1314552", zorder=6)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    g = members.query("cohort == 'generated'")
    # A fixed central proportion of generated coordinates defines the enlarged panel.
    lo, hi = np.quantile(g[["x", "y"]], [.05, .95], axis=0)
    lo = np.minimum(lo, [seed.x, seed.y])
    hi = np.maximum(hi, [seed.x, seed.y])
    mid = (lo + hi) / 2
    half = max(1., float(np.max(hi-lo)) * .57)
    axes[1].set_xlim(mid[0]-half, mid[0]+half)
    axes[1].set_ylim(mid[1]-half, mid[1]+half)
    axes[0].set_title("All structures", loc="left", fontsize=12)
    axes[1].set_title("Seed and most generated parents", loc="left", fontsize=12)
    fig.suptitle("Chemical space around the GlyT1 screening seed", x=.055, y=.98, ha="left", color=INK, fontsize=16, fontweight="bold")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, markerscale=1.25, frameon=False, fontsize=9)
    fig.subplots_adjust(left=.04, right=.97, top=.84, bottom=.12, wspace=.12)
    finish(fig, "chemical_space.png", HERE)
    record = {"cohort_rows": members.cohort.value_counts().to_dict(), "distinct_isomeric_smiles_embedded": len(smiles),
              "features": "Binary achiral Morgan radius 2, 2048 bits. One point per distinct canonical isomeric parent SMILES. Overlapping cohorts share coordinates.",
              "svd_components": 50, "svd_explained_variance": float(reducer.explained_variance_ratio_.sum()),
              "method": "Joint Barnes-Hut t-SNE, Euclidean distance on truncated SVD features",
              "perplexity": 30, "max_iter": 750, "iterations_attribute": int(tsne.n_iter_),
              "seed": SEED, "threads": 4, "kl_divergence": float(tsne.kl_divergence_),
              "interpretation": "Descriptive local layout. Exact graph and scaffold matching to ChEMBL 37 establish database novelty.",
              "source": "https://scikit-learn.org/stable/modules/generated/sklearn.manifold.TSNE.html"}
    (HERE / "projection.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
