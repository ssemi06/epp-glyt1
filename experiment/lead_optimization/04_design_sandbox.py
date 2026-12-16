"""Interactive sandbox for the Section 10 six-step funnel.

Two modes, both reusing the exact thresholds of 02_score_and_filter.py:

  --sweep   Re-apply the funnel to the 3,241 already-scored molecules under
            adjustable thresholds. No model inference: every value (including
            ADMET) is read from scored_all.csv.

  --smiles  Score a NEW molecule drawn by hand. Steps 1-4 and 6 run locally.
            Step 5 (ADMET) needs admet-ai. Installing it in the base
            environment would upgrade RDKit and break the exact reproduction
            of the stored scores, so it is called in a separate venv through
            a subprocess. Without that venv the step is reported as
            unavailable rather than silently passed.

Defaults reproduce the report exactly. Any changed threshold is printed in the
header so a relaxed run can never be mistaken for the submitted result.
"""
import argparse
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
sys.path.append(str(EXP / "synthetic_accessibility"))

import numpy as np
import pandas as pd

# Report defaults — these are the submitted Section 10 thresholds.
DEFAULTS = {
    "tc_train_min": 0.30,
    "mw_max": 550.0,
    "logp_min": -1.0,
    "logp_max": 5.0,
    "esol_min": -5.0,
    "tpsa_min": 90.0,
    "tpsa_max": 135.0,
    "rascore_min": 0.80,
    "scscore_max": 3.90,
    "bbb_max": 0.50,
    "herg_max": 0.50,
    "ames_max": 0.50,
    "dili_max": 0.50,
    "cyp3a4_max": 0.50,
    "solubility_min": -5.0,
    "activity_min": 7.50,
    "delta_min": 0.50,
}

# Per-track Tanimoto window to the seed (step 2).
TC_SEED_WINDOW = {
    "track1_bitopertin": (0.45, 0.75),
    "track2_mpo": (0.50, 0.80),
    "track3_clean_seed": (0.50, 0.80),
}

TRACK_LABEL = {
    "track1_bitopertin": "Track 1 (seed 비토퍼틴)",
    "track2_mpo": "Track 2 (seed CHEMBL4931612)",
    "track3_clean_seed": "Track 3 (무결함 seed)",
}

STEP_NAMES = {
    1: "화학 유효성·중복 제거",
    2: "seed와의 거리",
    3: "물성",
    4: "합성 가능성",
    5: "ADMET",
    6: "활성·선택성",
}


def add_threshold_args(parser: argparse.ArgumentParser) -> None:
    g = parser.add_argument_group("깔때기 기준 (생략하면 보고서 10절과 동일)")
    for name, value in DEFAULTS.items():
        g.add_argument(f"--{name.replace('_', '-')}", type=float, default=value,
                       help=f"기본 {value}")


def changed_thresholds(args: argparse.Namespace) -> dict[str, tuple[float, float]]:
    out = {}
    for name, default in DEFAULTS.items():
        current = float(getattr(args, name))
        if abs(current - default) > 1e-12:
            out[name] = (default, current)
    return out


def banner(changed: dict[str, tuple[float, float]]) -> None:
    if not changed:
        print("기준: 보고서 10절과 동일 (기본값)")
        return
    print("기준 변경됨 — 이 결과는 제출본 수치가 아니다")
    for name, (old, new) in changed.items():
        print(f"  {name}: {old} -> {new}")


def evaluate(df: pd.DataFrame, a: argparse.Namespace) -> pd.DataFrame:
    """Apply the six steps. Returns df with pass_step1..6 and cum_step1..6."""
    out = df.copy()

    # Step 1 is already encoded in the stored file (novelty + dedup).
    out["pass_step1"] = out["pass_step1"] if "pass_step1" in out else True

    lo = out["track"].map(lambda t: TC_SEED_WINDOW[t][0])
    hi = out["track"].map(lambda t: TC_SEED_WINDOW[t][1])
    out["pass_step2"] = (out["tc_seed"].between(lo, hi)
                         & (out["tc_train"] >= a.tc_train_min))

    out["pass_step3"] = ((out["mw_da"] <= a.mw_max)
                         & out["logP"].between(a.logp_min, a.logp_max)
                         & (out["esol_logS"] >= a.esol_min)
                         & out["tpsa_A2"].between(a.tpsa_min, a.tpsa_max))

    out["pass_step4"] = ((out["rascore"] >= a.rascore_min)
                         & (out["scscore"] <= a.scscore_max))

    out["pass_step5"] = ((out["BBB_Martins"] < a.bbb_max)
                         & (out["hERG"] < a.herg_max)
                         & (out["AMES"] < a.ames_max)
                         & (out["DILI"] < a.dili_max)
                         & (out["CYP3A4_Veith"] < a.cyp3a4_max)
                         & (out["Solubility_AqSolDB"] >= a.solubility_min))

    threshold = np.maximum(a.activity_min, out["seed_rf_pic50"] - 0.50)
    out["pass_step6"] = ((out["rf_glyt1_pic50"] >= threshold)
                         & (out["rf_delta_glyt1_glyt2"] >= a.delta_min))

    cum = out["pass_step1"].astype(bool)
    for s in range(1, 7):
        cum = cum & out[f"pass_step{s}"].astype(bool)
        out[f"cum_step{s}"] = cum
    return out


def load_scored() -> pd.DataFrame:
    df = pd.read_csv(OUT / "scored_all.csv", keep_default_na=False)
    seeds = pd.read_csv(OUT / "seeds.csv", keep_default_na=False)
    seeds3 = pd.read_csv(OUT / "seeds_track3.csv", keep_default_na=False)
    rf_map = dict(zip(seeds["seed_id"], seeds["rf_glyt1_pic50"]))
    rf_map.update(dict(zip(seeds3["seed_id"], seeds3["rf_glyt1_pic50"])))
    df["seed_rf_pic50"] = df["seed_id"].map(rf_map).astype(float)
    for col in ("mw_da", "logP", "esol_logS", "tpsa_A2", "rascore", "scscore",
                "BBB_Martins", "hERG", "AMES", "DILI", "CYP3A4_Veith",
                "Solubility_AqSolDB", "rf_glyt1_pic50", "rf_delta_glyt1_glyt2",
                "tc_seed", "tc_train"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def run_sweep(args: argparse.Namespace) -> None:
    df = load_scored()
    scored = evaluate(df, args)
    changed = changed_thresholds(args)

    print("=" * 66)
    banner(changed)
    print("=" * 66)

    tracks = [t for t in TC_SEED_WINDOW if (scored["track"] == t).any()]
    header = f"{'단계':24}" + "".join(f"{TRACK_LABEL[t].split(' ')[1]:>10}" for t in tracks) + f"{'합계':>8}"
    print(header)
    print("-" * len(header))
    for s in range(1, 7):
        row = f"{s}. {STEP_NAMES[s]:21}"
        total = 0
        for t in tracks:
            n = int(scored.loc[scored["track"] == t, f"cum_step{s}"].sum())
            total += n
            row += f"{n:>10}"
        print(row + f"{total:>8}")

    survivors = scored[scored["cum_step6"]]
    print()
    if survivors.empty:
        print("최종 생존: 0개")
        blocked = scored[scored["cum_step4"] & ~scored["cum_step6"]]
        if not blocked.empty:
            print(f"4단계까지 통과했으나 이후 탈락: {len(blocked)}개")
    else:
        print(f"최종 생존: {len(survivors)}개")
        cols = ["molecule_id", "track", "tpsa_A2", "scscore", "BBB_Martins",
                "DILI", "rf_glyt1_pic50", "rf_delta_glyt1_glyt2"]
        shown = survivors[cols].sort_values("BBB_Martins").head(args.top)
        print(shown.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        if args.save:
            survivors.to_csv(args.save, index=False, encoding="utf-8")
            print(f"\n전체 생존자 저장: {args.save}")

    # Single-condition bottleneck report: what is the one thing blocking them?
    print()
    near = scored[scored["cum_step3"]]
    if not near.empty:
        print(f"3단계 통과 {len(near)}개의 개별 조건 탈락 수:")
        checks = {
            "SCScore": near["scscore"] > args.scscore_max,
            "RAscore": near["rascore"] < args.rascore_min,
            "BBB": near["BBB_Martins"] >= args.bbb_max,
            "DILI": near["DILI"] >= args.dili_max,
            "hERG": near["hERG"] >= args.herg_max,
            "AMES": near["AMES"] >= args.ames_max,
            "CYP3A4": near["CYP3A4_Veith"] >= args.cyp3a4_max,
            "용해도": near["Solubility_AqSolDB"] < args.solubility_min,
            "활성": near["rf_glyt1_pic50"] < np.maximum(args.activity_min, near["seed_rf_pic50"] - 0.50),
            "선택성": near["rf_delta_glyt1_glyt2"] < args.delta_min,
        }
        fail_count = sum(v.astype(int) for v in checks.values())
        for label, mask in checks.items():
            n = int(mask.sum())
            solo = int((mask & (fail_count == 1)).sum())
            if n:
                print(f"  {label:8} 탈락 {n:>4}개" + (f"  (이 조건 하나만 걸린 것 {solo}개)" if solo else ""))


def run_single(args: argparse.Namespace) -> None:
    import joblib
    from rdkit import Chem, DataStructs, RDLogger
    RDLogger.DisableLog("rdApp.*")
    import model as glyt1_model
    from chemistry import standardize_smiles
    from screen import descriptors, fingerprint
    from rascore.rascore_model import score_smiles as ra_score_smiles
    from scscore.scscore_model import score_smiles as sc_score_smiles

    seeds = pd.read_csv(OUT / "seeds.csv", keep_default_na=False)
    seeds3 = pd.read_csv(OUT / "seeds_track3.csv", keep_default_na=False)
    all_seeds = pd.concat([seeds, seeds3], ignore_index=True)
    row = all_seeds[all_seeds["seed_id"] == args.seed]
    if row.empty:
        sys.exit(f"seed를 찾을 수 없다: {args.seed}\n가능한 값: {', '.join(all_seeds['seed_id'])}")
    seed = row.iloc[0]

    changed = changed_thresholds(args)
    print("=" * 66)
    banner(changed)
    print(f"seed: {args.seed} ({seed['seed_name']})")
    print("=" * 66)

    smi = standardize_smiles(args.smiles)
    if smi is None:
        print("1. 화학 유효성          탈락 — RDKit이 읽지 못하는 SMILES")
        return
    mol = Chem.MolFromSmiles(smi)
    d = descriptors(mol)

    fp = fingerprint(smi)
    seed_fp = fingerprint(seed["smiles"])
    tc_seed = float(DataStructs.TanimotoSimilarity(fp, seed_fp))

    train = pd.read_csv(EXP / "model_results" / "splits.csv")
    train_fps = [fingerprint(s) for s in train["smiles"]]
    sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
    tc_train = float(max(sims))

    ra = float(ra_score_smiles([smi])[0])
    sc = float(sc_score_smiles([smi])[0])
    fp_mat = glyt1_model.fingerprint_matrix([smi])
    rf1 = joblib.load(EXP / "model_results" / "random_forest.joblib")
    rf2 = joblib.load(EXP / "glyt2_selectivity" / "single_forest.joblib")
    pic50 = float(rf1.predict(fp_mat)[0])
    delta = pic50 - float(rf2.predict(fp_mat)[0])

    track = args.track
    lo, hi = TC_SEED_WINDOW[track]

    def line(step: int, ok, detail: str) -> None:
        mark = {True: "통과", False: "탈락", None: "평가 불가"}[ok]
        print(f"{step}. {STEP_NAMES[step]:20} {mark:9} {detail}")

    print(f"표준화 SMILES: {smi}\n")
    line(1, True, "RDKit 유효")
    ok2 = (lo <= tc_seed <= hi) and tc_train >= args.tc_train_min
    line(2, ok2, f"Tc(seed) {tc_seed:.3f} (허용 {lo}~{hi}) · Tc(학습) {tc_train:.3f} (>= {args.tc_train_min})")
    ok3 = (d["mw_da"] <= args.mw_max and args.logp_min <= d["logP"] <= args.logp_max
           and d["esol_logS"] >= args.esol_min and args.tpsa_min <= d["tpsa_A2"] <= args.tpsa_max)
    line(3, ok3, f"MW {d['mw_da']:.1f} · logP {d['logP']:.2f} · ESOL {d['esol_logS']:.2f} · "
                 f"TPSA {d['tpsa_A2']:.1f} (허용 {args.tpsa_min}~{args.tpsa_max})")
    ok4 = ra >= args.rascore_min and sc <= args.scscore_max
    line(4, ok4, f"RAscore {ra:.3f} (>= {args.rascore_min}) · SCScore {sc:.3f} (<= {args.scscore_max})")

    admet = predict_admet_or_none(smi)
    if admet is None:
        line(5, None, "admet-ai를 찾을 수 없다 — BBB·hERG·AMES·DILI·CYP3A4·용해도 계산 불가. "
                      "전용 venv 경로는 EPP_ADMET_PYTHON으로 지정한다")
    else:
        ok5 = (admet["BBB_Martins"] < args.bbb_max and admet["hERG"] < args.herg_max
               and admet["AMES"] < args.ames_max and admet["DILI"] < args.dili_max
               and admet["CYP3A4_Veith"] < args.cyp3a4_max
               and admet["Solubility_AqSolDB"] >= args.solubility_min)
        line(5, ok5, f"BBB {admet['BBB_Martins']:.3f} (< {args.bbb_max}) · DILI {admet['DILI']:.3f} · "
                     f"hERG {admet['hERG']:.3f} · AMES {admet['AMES']:.3f}")

    threshold = max(args.activity_min, float(seed["rf_glyt1_pic50"]) - 0.50)
    ok6 = pic50 >= threshold and delta >= args.delta_min
    line(6, ok6, f"RF pIC50 {pic50:.3f} (>= {threshold:.2f}) · GlyT1-GlyT2 차 {delta:.3f} (>= {args.delta_min})")

    bbb_text = f"{admet['BBB_Martins']:.3f}" if admet else "—"
    print()
    print(f"{'비교':22}{'TPSA':>8}{'SCScore':>9}{'BBB':>8}{'RF pIC50':>10}")
    print(f"{'당신의 분자':20}{d['tpsa_A2']:>8.1f}{sc:>9.3f}{bbb_text:>8}{pic50:>10.3f}")
    print(f"{'seed ' + args.seed:20}{float(seed['tpsa_A2']):>8.1f}{float(seed['scscore']):>9.3f}"
          f"{float(seed['BBB_Martins']):>8.3f}{float(seed['rf_glyt1_pic50']):>10.3f}")


ADMET_BRIDGE = r"""
import json, sys
from admet_ai import ADMETModel
smiles = json.loads(sys.argv[1])
m = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
p = m.predict(smiles=smiles)
rows = [p.iloc[i].to_dict() for i in range(len(smiles))] if hasattr(p, "iloc") else [p]
print("@@ADMET@@" + json.dumps([{k: float(v) for k, v in r.items()} for r in rows]))
"""


def admet_python() -> Path | None:
    """admet-ai lives in its own venv so the base interpreter keeps the RDKit
    version that reproduces the stored scores. Override with EPP_ADMET_PYTHON."""
    import os
    override = os.environ.get("EPP_ADMET_PYTHON")
    if override:
        return Path(override) if Path(override).is_file() else None
    for rel in (".venv-admet/Scripts/python.exe", ".venv-admet/bin/python"):
        cand = EXP.parent.parent / rel
        if cand.is_file():
            return cand
    return None


def run_batch(args: argparse.Namespace) -> None:
    """Score many hand-drawn molecules at once: one table, one ADMET call."""
    import joblib
    from rdkit import Chem, DataStructs, RDLogger
    RDLogger.DisableLog("rdApp.*")
    import model as glyt1_model
    from chemistry import standardize_smiles
    from screen import descriptors, fingerprint
    from rascore.rascore_model import score_smiles as ra_score_smiles
    from scscore.scscore_model import score_smiles as sc_score_smiles

    spec = pd.read_csv(args.batch, sep="\t", keep_default_na=False)
    seeds = pd.concat([pd.read_csv(OUT / "seeds.csv", keep_default_na=False),
                       pd.read_csv(OUT / "seeds_track3.csv", keep_default_na=False)],
                      ignore_index=True).set_index("seed_id")

    changed = changed_thresholds(args)
    print("=" * 110)
    banner(changed)
    print("=" * 110)

    smiles = [standardize_smiles(s) for s in spec["smiles"]]
    bad = [n for n, s in zip(spec["name"], smiles) if s is None]
    if bad:
        print(f"RDKit이 읽지 못한 분자: {', '.join(bad)}")
    keep = [i for i, s in enumerate(smiles) if s is not None]
    spec = spec.iloc[keep].reset_index(drop=True)
    smiles = [smiles[i] for i in keep]

    train = pd.read_csv(EXP / "model_results" / "splits.csv")
    train_fps = [fingerprint(s) for s in train["smiles"]]
    rf1 = joblib.load(EXP / "model_results" / "random_forest.joblib")
    rf2 = joblib.load(EXP / "glyt2_selectivity" / "single_forest.joblib")
    fp_mat = glyt1_model.fingerprint_matrix(smiles)
    pic50 = rf1.predict(fp_mat).astype(float)
    delta = pic50 - rf2.predict(fp_mat).astype(float)
    ra = np.asarray(ra_score_smiles(smiles), dtype=float)
    sc = np.asarray(sc_score_smiles(smiles), dtype=float)
    admet = predict_admet_many(smiles)

    head = (f"{'분자':16}{'seed':15}{'TPSA':>7}{'SCS':>6}{'BBB':>7}{'DILI':>6}"
            f"{'hERG':>6}{'pIC50':>7}{'Tc':>6}  {'1':^3}{'2':^3}{'3':^3}{'4':^3}{'5':^3}{'6':^3}  병목")
    print(head)
    print("-" * len(head))

    rows = []
    for i, r in spec.iterrows():
        smi = smiles[i]
        seed = seeds.loc[r["seed_id"]]
        d = descriptors(Chem.MolFromSmiles(smi))
        fp = fingerprint(smi)
        tc_seed = float(DataStructs.TanimotoSimilarity(fp, fingerprint(seed["smiles"])))
        tc_train = float(max(DataStructs.BulkTanimotoSimilarity(fp, train_fps)))
        lo, hi = TC_SEED_WINDOW[r["track"]]
        a = admet[i] if admet else None

        ok = {1: True,
              2: (lo <= tc_seed <= hi) and tc_train >= args.tc_train_min,
              3: (d["mw_da"] <= args.mw_max and args.logp_min <= d["logP"] <= args.logp_max
                  and d["esol_logS"] >= args.esol_min
                  and args.tpsa_min <= d["tpsa_A2"] <= args.tpsa_max),
              4: ra[i] >= args.rascore_min and sc[i] <= args.scscore_max,
              5: None if a is None else (
                  a["BBB_Martins"] < args.bbb_max and a["hERG"] < args.herg_max
                  and a["AMES"] < args.ames_max and a["DILI"] < args.dili_max
                  and a["CYP3A4_Veith"] < args.cyp3a4_max
                  and a["Solubility_AqSolDB"] >= args.solubility_min),
              6: (pic50[i] >= max(args.activity_min, float(seed["rf_glyt1_pic50"]) - 0.50)
                  and delta[i] >= args.delta_min)}

        reasons = []
        if not ok[2]:
            if not (lo <= tc_seed <= hi):
                reasons.append(f"Tc {tc_seed:.2f}")
            if tc_train < args.tc_train_min:
                reasons.append(f"Tc학습 {tc_train:.2f}")
        if not ok[3]:
            if not (args.tpsa_min <= d["tpsa_A2"] <= args.tpsa_max):
                reasons.append(f"TPSA {d['tpsa_A2']:.1f}")
            if not (args.logp_min <= d["logP"] <= args.logp_max):
                reasons.append(f"logP {d['logP']:.2f}")
            if d["esol_logS"] < args.esol_min:
                reasons.append(f"ESOL {d['esol_logS']:.2f}")
            if d["mw_da"] > args.mw_max:
                reasons.append(f"MW {d['mw_da']:.0f}")
        if not ok[4]:
            if sc[i] > args.scscore_max:
                reasons.append(f"SCScore {sc[i]:.2f}")
            if ra[i] < args.rascore_min:
                reasons.append(f"RAscore {ra[i]:.2f}")
        if a and ok[5] is False:
            for label, key, limit, worse_is_high in (
                    ("BBB", "BBB_Martins", args.bbb_max, True), ("hERG", "hERG", args.herg_max, True),
                    ("AMES", "AMES", args.ames_max, True), ("DILI", "DILI", args.dili_max, True),
                    ("CYP3A4", "CYP3A4_Veith", args.cyp3a4_max, True),
                    ("용해도", "Solubility_AqSolDB", args.solubility_min, False)):
                bad_val = a[key] >= limit if worse_is_high else a[key] < limit
                if bad_val:
                    reasons.append(f"{label} {a[key]:.2f}")
        if not ok[6]:
            thr = max(args.activity_min, float(seed["rf_glyt1_pic50"]) - 0.50)
            if pic50[i] < thr:
                reasons.append(f"활성 {pic50[i]:.2f}")
            if delta[i] < args.delta_min:
                reasons.append(f"선택성 {delta[i]:.2f}")

        mark = {True: "O", False: "X", None: "?"}
        flags = "".join(f"{mark[ok[s]]:^3}" for s in range(1, 7))
        allpass = all(ok[s] is True for s in range(1, 7))
        print(f"{r['name'][:15]:16}{r['seed_id'][:14]:15}{d['tpsa_A2']:>7.1f}{sc[i]:>6.2f}"
              f"{(a['BBB_Martins'] if a else float('nan')):>7.3f}{(a['DILI'] if a else float('nan')):>6.2f}"
              f"{(a['hERG'] if a else float('nan')):>6.2f}{pic50[i]:>7.2f}{tc_seed:>6.2f}  {flags}  "
              + ("전단계 통과" if allpass else " · ".join(reasons)))
        rows.append({"name": r["name"], "smiles": smi, "seed_id": r["seed_id"], "track": r["track"],
                     "tpsa_A2": d["tpsa_A2"], "logP": d["logP"], "mw_da": d["mw_da"],
                     "esol_logS": d["esol_logS"], "rascore": ra[i], "scscore": sc[i],
                     "rf_glyt1_pic50": pic50[i], "rf_delta_glyt1_glyt2": delta[i],
                     "tc_seed": tc_seed, "tc_train": tc_train,
                     **({k: a[k] for k in ("BBB_Martins", "hERG", "AMES", "DILI",
                                           "CYP3A4_Veith", "Solubility_AqSolDB")} if a else {}),
                     **{f"pass_step{s}": ok[s] for s in range(1, 7)},
                     "all_pass": allpass})

    if args.save:
        pd.DataFrame(rows).to_csv(args.save, index=False, encoding="utf-8")
        print(f"\n저장: {args.save}")


def predict_admet_many(smiles: list[str]):
    """Return one dict per input SMILES, or None if admet-ai is unreachable."""
    try:
        from admet_ai import ADMETModel
    except ImportError:
        pass
    else:
        model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
        pred = model.predict(smiles=smiles)
        return [pred.iloc[i].to_dict() for i in range(len(smiles))]

    exe = admet_python()
    if exe is None:
        return None
    import json
    import subprocess
    proc = subprocess.run([str(exe), "-c", ADMET_BRIDGE, json.dumps(smiles)],
                          capture_output=True, text=True, encoding="utf-8")
    for line in proc.stdout.splitlines():
        if line.startswith("@@ADMET@@"):
            return json.loads(line[len("@@ADMET@@"):])
    return None


def predict_admet_or_none(smiles: str):
    got = predict_admet_many([smiles])
    return got[0] if got else None


def main() -> None:
    p = argparse.ArgumentParser(
        description="10절 6단계 깔때기 실험 도구",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""예시
  기본(보고서 재현):   python 04_design_sandbox.py --sweep
  TPSA 하한 완화:      python 04_design_sandbox.py --sweep --tpsa-min 80
  SCScore 완화:        python 04_design_sandbox.py --sweep --scscore-max 4.60
  직접 그린 분자:      python 04_design_sandbox.py --smiles "CN1CCC(...)CC1"
""")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--sweep", action="store_true",
                      help="이미 채점된 3,241개에 기준을 다시 적용한다")
    mode.add_argument("--smiles", help="새로 그린 분자 하나를 채점한다")
    mode.add_argument("--batch", type=Path,
                      help="name/smiles/seed_id/track 열을 가진 TSV를 한 번에 채점한다")
    p.add_argument("--seed", default="CHEMBL1171829", help="--smiles 모드의 비교 seed")
    p.add_argument("--track", default="track1_bitopertin", choices=list(TC_SEED_WINDOW),
                   help="--smiles 모드의 거리 조건")
    p.add_argument("--top", type=int, default=20, help="생존자 출력 개수")
    p.add_argument("--save", type=Path, help="생존자 전체를 CSV로 저장")
    add_threshold_args(p)
    args = p.parse_args()

    if args.sweep:
        run_sweep(args)
    elif args.batch:
        run_batch(args)
    else:
        run_single(args)


if __name__ == "__main__":
    main()
