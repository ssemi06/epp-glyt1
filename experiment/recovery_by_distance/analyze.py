"""동결된 구간으로 알려진 활성 회수율을 학습 거리별로 가른다.

새로 학습하거나 새로 점수를 매기지 않는다. retrospective_enrichment가 남긴 동결 재현
점수표를 읽어 구간별 AUROC · EF@1% · 게이트 통과율만 계산한다.

배경 분자는 '측정된 비활성'이 아니라 '활성 여부 미상'이다. 그래서 여기 AUROC는 측정된
활성을 라벨 없는 화학과 얼마나 잘 가르는지를 뜻한다.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
SOURCE = EXP / "retrospective_enrichment"
MIN_ACTIVE, MIN_BACKGROUND = 3, 30
BOOTSTRAP, SEED = 2000, 20261206


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_protocol():
    path = HERE / "decision_protocol.json"
    expected = (HERE / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0]
    if digest(path) != expected:
        raise ValueError("동결 이후 판정 기준이 바뀌었다.")
    protocol = json.loads(path.read_text(encoding="utf-8"))
    for relative, recorded in protocol["inputs_sha256"].items():
        if digest(EXP.parent / relative) != recorded:
            raise ValueError(f"입력이 동결 당시와 다르다: {relative}")
    return protocol, expected


def auroc(positive, negative):
    """순위 기반 AUROC. 동점은 평균 순위를 받는다."""
    if not len(positive) or not len(negative):
        return float("nan")
    joined = np.concatenate([positive, negative])
    ranks = pd.Series(joined).rank(method="average").to_numpy()
    total = ranks[:len(positive)].sum()
    return float((total - len(positive) * (len(positive) + 1) / 2)
                 / (len(positive) * len(negative)))


def auroc_interval(positive, negative, rng):
    draws = [auroc(rng.choice(positive, len(positive), replace=True),
                   rng.choice(negative, len(negative), replace=True))
             for _ in range(BOOTSTRAP)]
    return float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))


def enrichment(frame, column):
    n_band, n_active = len(frame), int(frame.is_active.sum())
    k = math.ceil(0.01 * n_band)
    if not k or not n_active:
        return k, 0, float("nan")
    top = frame.sort_values(column, ascending=False, kind="stable").head(k)
    hits = int(top.is_active.sum())
    return k, hits, float((hits / k) / (n_active / n_band))


def main():
    protocol, protocol_sha = load_protocol()
    edges = protocol["band_edges"]
    scores = pd.read_csv(SOURCE / "replay_scores.csv.gz", low_memory=False)
    rng = np.random.default_rng(SEED)

    labels, assign = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        labels.append(f"[{lo:.1f}, {hi:.1f})" if hi < 1.0 else f"[{lo:.1f}, 1.0]")
    for value in scores.nearest_train_similarity:
        index = min(np.searchsorted(edges, value, side="right") - 1, len(labels) - 1)
        assign.append(labels[max(index, 0)])
    scores["band"] = assign

    anchors = protocol["anchors"]
    anchor_band = {name: labels[max(min(np.searchsorted(edges, value, side="right") - 1,
                                        len(labels) - 1), 0)]
                   for name, value in list(anchors["finalists"].items())
                   + [("bitopertin", anchors["bitopertin_nearest_train_similarity"])]}

    rows = []
    for panel in sorted(scores.panel.unique()):
        for method, role in (("rf_pic50", "primary"), ("chemprop_pic50", "secondary")):
            for band in labels:
                frame = scores[scores.panel.eq(panel) & scores.band.eq(band)]
                active = frame[frame.is_active]
                background = frame[~frame.is_active]
                k, hits, factor = enrichment(frame, method)
                row = {"panel": panel, "method": method, "method_role": role, "band": band,
                       "n_total": len(frame), "n_active": len(active),
                       "n_background": len(background),
                       "k_1pct": k, "hits_1pct": hits, "EF_1pct": factor,
                       "cascade_pass_active": int(active.passes_cascade.sum()),
                       "cascade_pass_fraction": (float(active.passes_cascade.mean())
                                                 if len(active) else float("nan")),
                       "reportable": bool(len(active) >= MIN_ACTIVE
                                          and len(background) >= MIN_BACKGROUND)}
                if row["reportable"]:
                    positive = active[method].to_numpy()
                    negative = background[method].to_numpy()
                    row["AUROC"] = auroc(positive, negative)
                    row["AUROC_lo95"], row["AUROC_hi95"] = auroc_interval(positive, negative, rng)
                else:
                    row["AUROC"] = row["AUROC_lo95"] = row["AUROC_hi95"] = float("nan")
                rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "recovery_by_distance.csv", index=False)

    source_split = []
    for band in labels:
        frame = scores[scores.panel.eq("random") & scores.band.eq(band) & scores.is_active]
        counts = frame.source.value_counts().to_dict()
        source_split.append({"band": band, "actives": int(len(frame)), **counts})

    primary = table[table.panel.eq("random") & table.method.eq("rf_pic50")].set_index("band")
    finalist_band = anchor_band[sorted(anchors["finalists"])[0]]
    if len({anchor_band[m] for m in anchors["finalists"]}) != 1:
        raise ValueError("최종 후보가 한 구간에 모이지 않는다. 보고 방식을 다시 정해야 한다.")
    bito_band = anchor_band["bitopertin"]

    summary = {
        "protocol_sha256": protocol_sha,
        "protocol_recorded_utc": protocol["recorded_utc"],
        "status": protocol["design"],
        "question": protocol["question"],
        "band_edges": edges,
        "anchor_bands": anchor_band,
        "finalist_band": finalist_band,
        "bitopertin_band": bito_band,
        "primary_panel": "random",
        "primary_method": "rf_pic50",
        "bands": {band: {column: (None if isinstance(primary.loc[band, column], float)
                                  and math.isnan(primary.loc[band, column])
                                  else (float(primary.loc[band, column])
                                        if isinstance(primary.loc[band, column], (int, float,
                                                                                  np.floating,
                                                                                  np.integer))
                                        else primary.loc[band, column]))
                         for column in ("n_total", "n_active", "n_background", "AUROC",
                                        "AUROC_lo95", "AUROC_hi95", "k_1pct", "hits_1pct",
                                        "EF_1pct", "cascade_pass_active",
                                        "cascade_pass_fraction")}
                  for band in labels},
        "actives_by_source_per_band": source_split,
        "headline": {
            "finalist_band": finalist_band,
            "finalist_band_actives": int(primary.loc[finalist_band, "n_active"]),
            "finalist_band_AUROC": (None if math.isnan(primary.loc[finalist_band, "AUROC"])
                                    else float(primary.loc[finalist_band, "AUROC"])),
            "bitopertin_band_AUROC": (None if math.isnan(primary.loc[bito_band, "AUROC"])
                                      else float(primary.loc[bito_band, "AUROC"])),
        },
        "reading": {
            "background": "배경 분자는 활성 여부 미상이다. 측정된 비활성이 아니다.",
            "wide_intervals": "먼 구간은 측정된 활성이 적어 구간이 넓다. 그 폭 자체가 결과다.",
            "not_a_reranking": "선언된 사후 층화다. 후보 순위도 선별 기준도 바꾸지 않는다.",
        },
        "source_sha256": protocol["inputs_sha256"],
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                       encoding="utf-8")

    print(f"동결 기준 {protocol_sha[:12]}… · 구간 {edges}")
    print(f"최종 후보 구간 {finalist_band} · 비토퍼틴 구간 {bito_band}\n")
    header = f"{'구간':>12s} {'분자':>7s} {'활성':>4s} {'AUROC':>7s} {'95% 구간':>16s} {'EF@1%':>7s} {'게이트통과':>7s}"
    print("무작위 배경 · RF")
    print(header)
    for band in labels:
        row = primary.loc[band]
        mark = "  ← 최종 후보" if band == finalist_band else ("  ← 비토퍼틴" if band == bito_band else "")
        auc = "   -   " if math.isnan(row.AUROC) else f"{row.AUROC:7.3f}"
        span = "        -       " if math.isnan(row.AUROC) else \
            f"[{row.AUROC_lo95:6.3f}, {row.AUROC_hi95:6.3f}]"
        factor = "   -   " if math.isnan(row.EF_1pct) else f"{row.EF_1pct:7.2f}"
        print(f"{band:>12s} {int(row.n_total):7,d} {int(row.n_active):4d} {auc} {span} "
              f"{factor} {int(row.cascade_pass_active):3d}/{int(row.n_active):<3d}{mark}")
    print("\n구간별 활성 출처")
    for entry in source_split:
        extra = " · ".join(f"{k} {v}" for k, v in entry.items() if k not in ("band", "actives"))
        print(f"{entry['band']:>12s} {entry['actives']:3d}  {extra}")
    print(f"\n저장: {HERE / 'summary.json'}")


if __name__ == "__main__":
    main()
