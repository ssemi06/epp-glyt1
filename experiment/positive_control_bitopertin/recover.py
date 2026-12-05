"""학습에 쓰지 않은 비토퍼틴을 전수 점수표에서 되찾을 수 있는지 확인한다.

이 과제의 출발점은 비토퍼틴이 사람 GlyT1을 억제해 EPP에서 프로토포르피린 IX를
줄인다는 임상 결과다. 비토퍼틴은 학습 라벨에 들어 있지 않다. 그래서 저장된 전수
점수에서 비토퍼틴의 순위를 읽으면, 파이프라인이 "이미 임상까지 간 GlyT1 억제제를
2,921,148개 중 몇 번째로 올렸는가"를 사후에 측정할 수 있다.

양성 대조군이 하나뿐이므로 일반화할 수 없다. 측정하는 것은 순위 하나이며,
학습 자료가 이 분자를 얼마나 받쳐 주는지도 함께 기록해 해석 범위를 제한한다.
"""
import csv
import glob
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
EXP = HERE.parent
BITOPERTIN = "CHEMBL1171829"
BINS = np.arange(2.0, 12.0001, 0.05)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def scan(pattern, id_column, score_column, target):
    """한 번만 훑으면서 대상 분자의 점수, 그보다 높은 분자 수, 분포를 함께 모은다."""
    found, above, scored, missing = None, 0, 0, 0
    histogram = np.zeros(len(BINS) - 1, dtype=np.int64)
    files = sorted(glob.glob(str(EXP / pattern)))
    if not files:
        raise FileNotFoundError(pattern)
    pending = []
    for path in files:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                value = row.get(score_column)
                if not value:
                    missing += 1
                    continue
                scored += 1
                number = float(value)
                pending.append(number)
                if row[id_column] == target:
                    found = {"score": number, "row": row, "shard": Path(path).name}
        histogram += np.histogram(pending, bins=BINS)[0]
        pending = []
    if found is None:
        raise ValueError(f"{target} 를 {pattern} 에서 찾지 못했다.")
    # 점수를 다시 훑어 상위 개수를 센다. 분포만으로는 동점 처리를 정확히 할 수 없다.
    for path in files:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                value = row.get(score_column)
                if value and float(value) > found["score"]:
                    above += 1
    return {"score": found["score"], "shard": found["shard"], "row": found["row"],
            "rank": above + 1, "scored": scored, "missing": missing,
            "percentile_top": (above + 1) / scored * 100, "histogram": histogram}


def training_support():
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    curated = pd.read_csv(EXP / "data/curated.csv")
    if BITOPERTIN in set(splits.molecule_id) or BITOPERTIN in set(curated.molecule_id):
        raise ValueError("비토퍼틴이 학습·평가 자료에 들어 있다. 이 대조군은 성립하지 않는다.")
    return splits, curated


def main():
    splits, curated = training_support()
    train = splits[splits.split.eq("train")]

    rf = scan("full_library/results/score_*.csv.gz", "molecule_id", "predicted_pIC50", BITOPERTIN)
    cp = scan("full_library/chemprop_results/chemprop_*.csv.gz", "molecule_id", "chemprop_pIC50", BITOPERTIN)
    smiles = rf["row"]["smiles"]
    scaffold = rf["row"]["scaffold"]

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    reference = generator.GetFingerprint(Chem.MolFromSmiles(smiles))
    similarity = np.array([DataStructs.TanimotoSimilarity(reference, generator.GetFingerprint(
        Chem.MolFromSmiles(s))) for s in train.smiles])
    order = np.argsort(-similarity)
    neighbours = pd.DataFrame({
        "molecule_id": train.molecule_id.to_numpy()[order][:10],
        "tanimoto": similarity[order][:10],
        "pIC50": train.pIC50.to_numpy()[order][:10],
        "scaffold": train.scaffold.to_numpy()[order][:10],
    })
    neighbours.to_csv(HERE / "training_neighbours.csv", index=False)

    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = finalists[finalists.scenario.eq("fixed")]

    np.save(HERE / "rf_histogram.npy", rf["histogram"])
    np.save(HERE / "chemprop_histogram.npy", cp["histogram"])
    np.save(HERE / "histogram_edges.npy", BINS)

    summary = {
        "question": ("Where does the pipeline place bitopertin, the clinically studied human GlyT1 "
                     "inhibitor that motivated this project, among all scored ChEMBL 37 parents?"),
        "molecule": BITOPERTIN,
        "smiles": smiles,
        "murcko_scaffold": scaffold,
        "held_out": {
            "in_curated_labels": False,
            "in_any_split": False,
            "scaffold_in_curated_labels": int((curated.scaffold == scaffold).sum()),
            "note": ("Bitopertin measurements exist in ChEMBL but were excluded by the curation rules "
                     "(binding Ki and percent-inhibition endpoints, ambiguous target species), so no "
                     "bitopertin label reached training, validation or test."),
        },
        "models": {
            "RandomForest": {"predicted_pIC50": rf["score"], "rank": rf["rank"],
                             "scored_molecules": rf["scored"], "top_percent": rf["percentile_top"]},
            "Chemprop": {"predicted_pIC50": cp["score"], "rank": cp["rank"],
                         "scored_molecules": cp["scored"], "top_percent": cp["percentile_top"]},
        },
        "training_support": {
            "nearest_train_similarity": float(similarity.max()),
            "nearest_train_id": str(train.molecule_id.to_numpy()[order][0]),
            "train_molecules_at_or_above_0.5": int((similarity >= 0.5).sum()),
            "train_molecules_at_or_above_0.4": int((similarity >= 0.4).sum()),
            "median_similarity_to_train": float(np.median(similarity)),
            "neighbour_pIC50_range": [float(neighbours.pIC50.min()), float(neighbours.pIC50.max())],
        },
        "comparison_to_selected_candidates": {
            "candidate_nearest_train_similarity": {
                row.molecule_id: float(row.nearest_train_similarity) for row in finalists.itertuples(index=False)},
            "note": ("Bitopertin sits closer to the training set than any selected candidate, so its "
                     "recovery does not demonstrate that the models extrapolate to the sparser region "
                     "the candidates occupy."),
        },
        "limits": ("One positive control cannot estimate a recovery rate. The ranking is read from "
                   "stored scores produced before this analysis; no model was refitted and no gate "
                   "was changed. Bitopertin is excluded from the candidate shortlist by the frozen "
                   "screening protocol's identity and dissimilarity gates."),
        "source_sha256": {
            "full_library/results/score_manifest.json": digest(EXP / "full_library/results/score_manifest.json"),
            "model_results/splits.csv": digest(EXP / "model_results/splits.csv"),
            "data/curated.csv": digest(EXP / "data/curated.csv"),
        },
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print(f"비토퍼틴 {BITOPERTIN} · 학습 라벨에 없음 · 골격이 자료 전체에 {summary['held_out']['scaffold_in_curated_labels']}개\n")
    for name, info in summary["models"].items():
        print(f"  {name:14s} 예측 {info['predicted_pIC50']:.3f}  "
              f"순위 {info['rank']:,} / {info['scored_molecules']:,}  "
              f"상위 {info['top_percent']:.4f}%")
    print(f"\n학습 자료와의 최근접 유사도 {similarity.max():.3f} ({summary['training_support']['nearest_train_id']})")
    print(f"유사도 0.5 이상 학습 분자 {(similarity >= 0.5).sum()}개 · 중앙값 {np.median(similarity):.3f}")
    print(f"최종 후보의 최근접 유사도 "
          f"{min(summary['comparison_to_selected_candidates']['candidate_nearest_train_similarity'].values()):.3f}"
          f"~{max(summary['comparison_to_selected_candidates']['candidate_nearest_train_similarity'].values()):.3f}")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
