"""동결된 랜덤 포레스트를 해부한다 — 후보의 어떤 부분구조가 점수를 올렸고, 그것은 학습에 있는가."""
import argparse
import json
import sys
import time
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator as RFG

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model as M

RDLogger.DisableLog("rdApp.*")
PROTOCOL = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
TOP_BITS = 12
FINALISTS = PROTOCOL["molecules_in_scope"]["finalists"]
CONTROL = PROTOCOL["molecules_in_scope"]["positive_control"]


def generator():
    cfg = M.PROTOCOL["random_forest"]
    return RFG.GetMorganGenerator(radius=cfg["fingerprint_radius"],
                                  fpSize=cfg["fingerprint_bits"],
                                  includeChirality=cfg["include_chirality"])


def fingerprint_with_info(gen, smiles):
    """지문과 함께 각 비트가 어느 원자 환경에서 왔는지 받아 둔다."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"구조를 읽지 못했다: {smiles}")
    extra = RFG.AdditionalOutput()
    extra.AllocateBitInfoMap()
    bits = gen.GetFingerprintAsNumPy(mol, additionalOutput=extra)
    return mol, bits.astype(np.uint8), extra.GetBitInfoMap()


def fragment_smiles(mol, atom, radius):
    """비트를 만든 원자 환경을 조각 SMILES로 되돌린다."""
    if radius == 0:
        return Chem.MolFragmentToSmiles(mol, atomsToUse=[int(atom)], canonical=True)
    env = Chem.FindAtomEnvironmentOfRadiusN(mol, int(radius), int(atom))
    if not env:
        return Chem.MolFragmentToSmiles(mol, atomsToUse=[int(atom)], canonical=True)
    atoms = set()
    for bond in env:
        link = mol.GetBondWithIdx(bond)
        atoms.add(link.GetBeginAtomIdx())
        atoms.add(link.GetEndAtomIdx())
    return Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(atoms), bondsToUse=list(env),
                                    canonical=True)


def forest_split_features(forest):
    used = set()
    for tree in forest.estimators_:
        feature = tree.tree_.feature
        used.update(int(f) for f in feature[feature >= 0])
    return used


def occlude(forest, bits, on_bits):
    """켜진 비트를 하나씩 꺼 보며 예측이 얼마나 내려가는지 잰다. 양수면 그 비트가 점수를 올린 것이다."""
    if not len(on_bits):
        return np.zeros(0), float(forest.predict(bits.reshape(1, -1).astype(np.float64))[0])
    base = float(forest.predict(bits.reshape(1, -1).astype(np.float64))[0])
    probe = np.repeat(bits.reshape(1, -1).astype(np.float64), len(on_bits), axis=0)
    probe[np.arange(len(on_bits)), on_bits] = 0.0
    return base - forest.predict(probe), base


def main(smoke=False):
    started = time.time()
    gen = generator()
    forest = joblib.load(EXP / "model_results/random_forest.joblib")
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    if len(splits) != sum(PROTOCOL["populations"][k] for k in ("train", "validation", "test")):
        raise ValueError("분할 집단이 동결 기록과 다르다")

    finalists = pd.read_csv(EXP / "selection_audit/admet_finalists.csv")
    finalists = finalists[finalists.scenario.eq("fixed")].set_index("molecule_id")
    control = json.loads(
        (EXP / "positive_control_bitopertin/summary.json").read_text(encoding="utf-8"))

    scope = [{"role": row.split, "molecule_id": row.molecule_id, "smiles": row.smiles,
              "pIC50": float(row.pIC50)} for row in splits.itertuples()]
    scope += [{"role": "finalist", "molecule_id": mid,
               "smiles": finalists.loc[mid, "smiles"], "pIC50": np.nan} for mid in FINALISTS]
    scope += [{"role": "positive_control", "molecule_id": CONTROL,
               "smiles": control["smiles"], "pIC50": np.nan}]
    if smoke:
        scope = [row for row in scope if row["role"] in ("finalist", "positive_control")]

    # 학습 213개에 한 번이라도 켜진 비트가 '읽히는 비트'다.
    train = splits[splits.split.eq("train")].reset_index(drop=True)
    train_bits = np.stack([fingerprint_with_info(gen, s)[1] for s in train.smiles])
    train_count = train_bits.sum(axis=0)
    readable = train_count > 0
    used_by_forest = forest_split_features(forest)
    forest_mask = np.zeros(train_bits.shape[1], dtype=bool)
    forest_mask[sorted(used_by_forest)] = True
    train_y = train.pIC50.to_numpy(dtype=float)

    empty = float(forest.predict(np.zeros((1, train_bits.shape[1])))[0])

    coverage, attribution, violations = [], [], []
    for entry in scope:
        mol, bits, info = fingerprint_with_info(gen, entry["smiles"])
        on = np.flatnonzero(bits)
        delta, base = occlude(forest, bits, on)

        invisible = ~readable[on]
        if invisible.any() and np.abs(delta[invisible]).max() > 0.0:
            violations.append({"molecule_id": entry["molecule_id"],
                               "max_abs_delta_on_invisible_bit": float(
                                   np.abs(delta[invisible]).max())})

        positive = float(delta[delta > 0].sum())
        order = np.argsort(-np.abs(delta))
        for rank, index in enumerate(order[:TOP_BITS], start=1):
            bit = int(on[index])
            carriers = np.flatnonzero(train_bits[:, bit])
            environments = info.get(bit, ())
            atom, radius = (environments[0] if environments else (0, 0))
            attribution.append({
                "molecule_id": entry["molecule_id"], "role": entry["role"], "rank": rank,
                "bit": bit, "delta": float(delta[index]),
                "share_of_positive": float(delta[index] / positive) if positive > 0 else np.nan,
                "readable": bool(readable[bit]),
                "used_by_forest": bool(forest_mask[bit]),
                "train_molecules_with_bit": int(len(carriers)),
                "train_pIC50_mean": float(train_y[carriers].mean()) if len(carriers) else np.nan,
                "train_pIC50_min": float(train_y[carriers].min()) if len(carriers) else np.nan,
                "train_pIC50_max": float(train_y[carriers].max()) if len(carriers) else np.nan,
                "n_environments_on_bit": int(len(environments)),
                "radius": int(radius),
                "fragment_smiles": fragment_smiles(mol, atom, radius) if environments else "",
            })

        top3 = float(np.sort(delta[delta > 0])[::-1][:3].sum()) if positive > 0 else 0.0
        coverage.append({
            "role": entry["role"], "molecule_id": entry["molecule_id"],
            "pIC50": entry["pIC50"], "prediction": base,
            "n_on_bits": int(len(on)),
            "n_readable": int(readable[on].sum()),
            "n_invisible": int((~readable[on]).sum()),
            "n_used_by_forest": int(forest_mask[on].sum()),
            "readable_on_bit_fraction": float(readable[on].mean()),
            "forest_used_on_bit_fraction": float(forest_mask[on].mean()),
            "sum_delta": float(delta.sum()),
            "sum_positive_delta": positive,
            "top_bit_share_of_positive": float(delta.max() / positive) if positive > 0 else np.nan,
            "top3_share_of_positive": float(top3 / positive) if positive > 0 else np.nan,
            "prediction_minus_empty": base - empty,
        })

    if violations:
        raise ValueError(f"학습에 없는 비트가 예측을 바꿨다 — 분석이 틀렸다: {violations[:3]}")

    coverage = pd.DataFrame(coverage)
    attribution = pd.DataFrame(attribution)

    def stats(role):
        part = coverage[coverage.role.eq(role)]
        return {"n": int(len(part)),
                "readable_fraction_median": float(part.readable_on_bit_fraction.median()),
                "readable_fraction_min": float(part.readable_on_bit_fraction.min()),
                "readable_fraction_max": float(part.readable_on_bit_fraction.max()),
                "n_on_bits_median": float(part.n_on_bits.median()),
                "n_invisible_median": float(part.n_invisible.median())}

    def one(mid):
        row = coverage[coverage.molecule_id.eq(mid)].iloc[0]
        return {k: (None if pd.isna(row[k]) else float(row[k]) if k != "molecule_id" else row[k])
                for k in ("prediction", "n_on_bits", "n_readable", "n_invisible",
                          "readable_on_bit_fraction", "forest_used_on_bit_fraction",
                          "top_bit_share_of_positive", "top3_share_of_positive",
                          "sum_positive_delta")}

    finalist_rows = coverage[coverage.role.eq("finalist")]
    control_row = coverage[coverage.role.eq("positive_control")].iloc[0]
    out = {
        "question": PROTOCOL["question"],
        "status": "completed_under_the_frozen_protocol",
        "protocol_sha256": (HERE / "decision_protocol.sha256").read_text(
            encoding="utf-8").split()[0],
        "empty_fingerprint_prediction": empty,
        "verification": {
            "invisible_bits_moved_the_prediction": False,
            "note": ("Every bit absent from all 213 training molecules produced a delta of exactly "
                     "0.0, as the fitting rule requires. Checked on every molecule in scope."),
            "total_bits": int(train_bits.shape[1]),
            "bits_present_in_training": int(readable.sum()),
            "bits_used_as_a_split_by_the_forest": int(forest_mask.sum()),
        },
        "by_role": {role: stats(role) for role in coverage.role.unique()},
        "finalists": {mid: one(mid) for mid in FINALISTS},
        "positive_control": {CONTROL: one(CONTROL)},
        "headline": {
            "finalist_readable_fraction_range": [
                float(finalist_rows.readable_on_bit_fraction.min()),
                float(finalist_rows.readable_on_bit_fraction.max())],
            "finalist_invisible_bits_range": [int(finalist_rows.n_invisible.min()),
                                              int(finalist_rows.n_invisible.max())],
            "control_readable_fraction": float(control_row.readable_on_bit_fraction),
            "control_invisible_bits": int(control_row.n_invisible),
            "test_readable_fraction_median": stats("test")["readable_fraction_median"]
            if "test" in set(coverage.role) else None,
        },
        "runtime_seconds": round(time.time() - started, 1),
    }

    if not smoke:
        attribution.to_csv(HERE / "attribution.csv", index=False)
        coverage.to_csv(HERE / "coverage.csv", index=False)
        (HERE / "summary.json").write_text(
            json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"빈 지문 예측 {empty:.3f} · 학습에 나온 비트 {int(readable.sum())} / "
          f"{train_bits.shape[1]} · 숲이 실제로 쓴 비트 {int(forest_mask.sum())}")
    print("검증: 학습에 없는 비트는 모두 기여 0.0")
    print()
    show = coverage[coverage.role.isin(["finalist", "positive_control"])]
    for row in show.itertuples():
        print(f"[{row.role}] {row.molecule_id} · 예측 {row.prediction:.3f}")
        print(f"   켜진 비트 {row.n_on_bits} · 읽히는 {row.n_readable} "
              f"({row.readable_on_bit_fraction:.1%}) · 보이지 않는 {row.n_invisible}")
        print(f"   상위 1비트가 양의 기여의 {row.top_bit_share_of_positive:.1%}, "
              f"상위 3비트가 {row.top3_share_of_positive:.1%}")
    print()
    for role in ("train", "validation", "test"):
        if role in set(coverage.role):
            s = stats(role)
            print(f"[{role}] 읽히는 비율 중앙값 {s['readable_fraction_median']:.1%} "
                  f"[{s['readable_fraction_min']:.1%}, {s['readable_fraction_max']:.1%}] · "
                  f"보이지 않는 비트 중앙값 {s['n_invisible_median']:.0f}")
    print(f"\n{time.time() - started:.0f}초")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", action="store_true", help="후보와 대조만 돌려 배관을 확인한다")
    main(cli.parse_args().smoke)
