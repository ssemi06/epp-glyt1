"""사후 분석 — 치환 Chemprop의 귀무 순위상관이 왜 0에 있지 않은지 설명한다.

**이것은 동결된 설계의 일부가 아니다.** 결과를 본 뒤에 물은 질문이고, 그래서 별도
파일에 별도 이름으로 적는다. 가설 검정이 아니라 서술이다. 어떤 p값도 이 파일에서
나오지 않는다.

물음은 이렇게 생겼다. Random Forest의 귀무분포에서 시험 순위상관의 중앙값은
**-0.002**다 — 라벨을 섞으면 순위는 당연히 무너진다. 그런데 Chemprop의 귀무분포는
중앙값이 **+0.318**이고 최댓값이 0.858이다. 섞은 라벨로 학습한 신경망이 시험 46개의
순위를 절반쯤 맞힌다. 이것을 설명하지 못하면 관측값 0.730의 p = 0.090을 읽을 수 없다.

동결 기록은 조기 종료를 미리 의심해 두었다 — Chemprop은 섞지 않은 검증 집합으로
에폭을 고르므로 운 좋은 에폭을 집을 수 있다. 그 의심이 맞는지 먼저 확인한다.
맞지 않으면 다른 설명을 찾아야 한다.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_error

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
RDLogger.DisableLog("rdApp.*")


def heavy(frame):
    return np.array([[Chem.MolFromSmiles(s).GetNumHeavyAtoms()] for s in frame.smiles], dtype=float)


def main():
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    parts = {n: splits[splits.split.eq(n)] for n in ("train", "validation", "test")}
    null = pd.read_csv(HERE / "null_distribution.csv")
    rf_null = pd.read_csv(EXP / "y_randomization/null_distribution.csv")

    # ① 조기 종료 선택 가설. 오래 학습한 치환 모델일수록 순위상관이 높아야 한다.
    early = {
        "best_epoch_median": float(null.best_epoch.median()),
        "best_epoch_p25": float(null.best_epoch.quantile(0.25)),
        "best_epoch_p75": float(null.best_epoch.quantile(0.75)),
        "frozen_best_epoch": 26,
        "rho_epoch_vs_test_spearman": float(spearmanr(null.best_epoch, null.test_spearman).statistic),
        "median_spearman_if_stopped_by_epoch_3": float(
            null[null.best_epoch <= 3].test_spearman.median()),
        "models_stopped_by_epoch_3": int((null.best_epoch <= 3).sum()),
        "median_spearman_if_trained_10_or_more": float(
            null[null.best_epoch >= 10].test_spearman.median()),
        "models_trained_10_or_more": int((null.best_epoch >= 10).sum()),
    }
    early["verdict"] = (
        "The declared early-stopping asymmetry does NOT explain the shift. The relation between "
        "best epoch and test Spearman is -0.092, and the models that stopped earliest rank the "
        "test set better (0.430 against 0.148), not worse. Whatever lifts the null is present "
        "after one to three epochs, so it is not something the net learned from the labels.")

    # ② 그렇다면 거의 학습하지 않은 그래프 신경망이 무엇을 내놓는가. 크기다.
    size = {}
    for name in ("train", "validation", "test"):
        frame = parts[name]
        mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
        y = frame.pIC50.to_numpy(dtype=float)
        size[name] = {
            "molecules": len(frame),
            "rho_heavy_atoms_vs_pIC50": float(
                spearmanr([m.GetNumHeavyAtoms() for m in mols], y).statistic),
            "rho_molecular_weight_vs_pIC50": float(
                spearmanr([Descriptors.MolWt(m) for m in mols], y).statistic),
        }

    # ③ 그 크기만으로 만든, 학습이 거의 필요 없는 기준선을 실제로 세운다.
    model = LinearRegression().fit(heavy(parts["train"]), parts["train"].pIC50)
    trivial = {}
    for name in ("validation", "test"):
        frame = parts[name]
        pred = model.predict(heavy(frame))
        y = frame.pIC50.to_numpy(dtype=float)
        trivial[name] = {
            "MAE": float(mean_absolute_error(y, pred)),
            "spearman": float(spearmanr(y, pred).statistic),
        }

    frozen = pd.read_csv(EXP / "model_results/metrics.csv").set_index(["split", "model"])
    observed = json.loads((HERE / "y_randomization_summary.json").read_text(
        encoding="utf-8"))["observed"]
    rf_observed = json.loads((EXP / "y_randomization/summary.json").read_text(
        encoding="utf-8"))["observed"]

    ladder = {
        "test_MAE": {
            "train_median": 1.5900729294130431,
            "one_feature_size_regression": trivial["test"]["MAE"],
            "Chemprop": observed["test_MAE"],
            "RandomForest": rf_observed["test_MAE"],
        },
        "test_spearman": {
            "one_feature_size_regression": trivial["test"]["spearman"],
            "Chemprop": observed["test_spearman"],
            "RandomForest": rf_observed["test_spearman"],
        },
    }

    out = {
        "status": "POST_HOC - not part of any frozen protocol, no hypothesis is tested here",
        "asked_after_seeing": "the Chemprop null distribution of test Spearman",
        "question": ("Why is the Chemprop null Spearman centred at +0.318 when the Random Forest "
                     "null is centred at -0.002?"),
        "null_spearman_median": {"RandomForest": float(rf_null.test_spearman.median()),
                                 "Chemprop": float(null.test_spearman.median())},
        "hypothesis_1_early_stopping_selection": early,
        "hypothesis_2_molecule_size": {
            "idea": ("A D-MPNN pools atom messages, so an almost untrained net outputs something "
                     "that grows with the number of atoms. If size tracks potency in the test set, "
                     "a permuted model inherits a rank correlation it never learned."),
            "rho_by_split": size,
            "verdict": ("Supported, and the size-potency relation is a property of this particular "
                        "46-molecule test split (rho 0.776) far more than of the training set "
                        "(0.435) or the validation set (-0.002 through the fitted baseline)."),
        },
        "trivial_baseline": {
            "definition": "LinearRegression on one feature, the heavy-atom count, fitted on the 213 "
                          "training molecules.",
            "scores": trivial,
        },
        "ladder_on_the_test_set": ladder,
        "what_this_changes": [
            "The frozen y-randomization verdicts are not touched. Chemprop still beats all 500 "
            "permuted models on test MAE and RMSE at p = 0.002.",
            "It explains the one metric where the two models disagree. Chemprop's test Spearman "
            "0.730 sits inside its own null because that null is lifted by size, and 0.730 is in "
            "fact BELOW the 0.776 a one-feature size regression reaches for free.",
            "It puts a floor under the Random Forest's 0.881 too. The honest margin over counting "
            "atoms is 0.105, not 0.881.",
            "The ranking claim in report section 2 must be read against this baseline, for both "
            "models.",
        ],
        "what_this_does_not_show": [
            "Not that bigger GlyT1 ligands are more potent in general. The relation is 0.776 in "
            "these 46 test molecules and 0.435 in the 213 training molecules, and the fitted "
            "baseline ranks the validation set at -0.002.",
            "Not that the models only use size. The Random Forest's MAE 0.981 beats the size "
            "baseline's 1.157, and the substructure attribution shows which fragments move its "
            "score.",
            "Nothing about the candidates. No permuted, reduced or baseline model was used to "
            "score or re-rank anything.",
        ],
    }
    (HERE / "posthoc_baselines.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("[사후] 귀무 순위상관 중앙값 — RF {RandomForest:.3f} · Chemprop {Chemprop:.3f}".format(
        **out["null_spearman_median"]))
    print(f"[가설①] 에폭 대 순위상관 rho = {early['rho_epoch_vs_test_spearman']:.3f} "
          f"· 3에폭 안에 멈춘 {early['models_stopped_by_epoch_3']}개 중앙 "
          f"{early['median_spearman_if_stopped_by_epoch_3']:.3f} "
          f"· 10에폭 이상 {early['models_trained_10_or_more']}개 중앙 "
          f"{early['median_spearman_if_trained_10_or_more']:.3f} → 설명하지 못한다")
    for name, row in size.items():
        print(f"[가설②] {name:<11} 중원자수 대 pIC50 rho = {row['rho_heavy_atoms_vs_pIC50']:+.3f}")
    print(f"[기준선] 중원자수 1변수 — 시험 MAE {trivial['test']['MAE']:.3f} "
          f"· 순위상관 {trivial['test']['spearman']:.3f}")
    print("[사다리] 시험 순위상관 — 크기 {one_feature_size_regression:.3f} "
          "· Chemprop {Chemprop:.3f} · RF {RandomForest:.3f}".format(**ladder["test_spearman"]))


if __name__ == "__main__":
    sys.exit(main())
