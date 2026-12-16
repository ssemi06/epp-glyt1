"""SCScore distribution of the measured GlyT1 training set.

Answers one question: how strict is the Step 4 gate (SCScore <= 3.90) relative
to the chemistry of the target itself? Run from anywhere; prints to stdout.
"""
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

EXP = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EXP))
sys.path.append(str(EXP / "synthetic_accessibility"))

import numpy as np
import pandas as pd
from scscore.scscore_model import score_smiles

GATE = 3.90
POTENT = 7.50


def main() -> None:
    train = pd.read_csv(EXP / "model_results" / "splits.csv")
    sc = np.asarray(score_smiles(train["smiles"].tolist()), dtype=float)
    pic50 = pd.to_numeric(train["pIC50"], errors="coerce").to_numpy()

    print(f"학습셋 GlyT1 분자 {len(sc)}개")
    print(f"  SCScore 중앙값 {np.median(sc):.2f} · 평균 {sc.mean():.2f} "
          f"· 최소 {sc.min():.2f} · 최대 {sc.max():.2f}")
    for q in (10, 25, 50, 75, 90):
        print(f"  {q}백분위 {np.percentile(sc, q):.2f}")
    print(f"  SCScore <= {GATE}: {(sc <= GATE).sum()}개 ({100 * (sc <= GATE).mean():.1f}%)")

    hi = pic50 >= POTENT
    print(f"\npIC50 >= {POTENT}인 {hi.sum()}개")
    print(f"  SCScore 중앙값 {np.median(sc[hi]):.2f}")
    print(f"  SCScore <= {GATE}: {(sc[hi] <= GATE).sum()}개 ({100 * (sc[hi] <= GATE).mean():.1f}%)")
    print(f"  => 4단계 관문은 실측 강력 억제제의 {100 * (sc[hi] > GATE).mean():.1f}%를 떨어뜨린다")

    seeds = pd.concat([pd.read_csv(EXP / "lead_optimization" / "seeds.csv", keep_default_na=False),
                       pd.read_csv(EXP / "lead_optimization" / "seeds_track3.csv", keep_default_na=False)],
                      ignore_index=True)
    print("\n10절 seed 5종")
    for _, r in seeds.iterrows():
        mark = "통과" if float(r["scscore"]) <= GATE else "탈락"
        print(f"  {r['seed_id']:15}{float(r['scscore']):6.3f}  {mark}")


if __name__ == "__main__":
    main()
