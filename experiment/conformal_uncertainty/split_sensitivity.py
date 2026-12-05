"""Enumerate the possible nine-scaffold calibration sets, keeping the screening models fixed."""
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent


def main():
    data = pd.read_csv(OUT / "frozen_points.csv")
    protocol = json.loads((OUT / "frozen_protocol.json").read_text(encoding="utf-8"))
    n_cal = protocol["calibration_scaffold_count"]
    target = protocol["nominal_coverage"]
    gate = json.loads((OUT.parent / "screening/protocol.json").read_text(encoding="utf-8"))["min_predicted_pIC50"]
    primary = pd.read_csv(OUT / "frozen_quantiles.csv").query("method == 'absolute'").set_index("model")
    summary, candidates = [], []
    for model, panel in data.groupby("model"):
        held = panel.loc[panel.split.ne("candidate")].copy()
        held["residual"] = (held.observed - held.prediction).abs()
        held = held.sort_values("residual")
        names, codes = np.unique(held.scaffold, return_inverse=True)
        assignments = np.asarray(list(combinations(range(len(names)), n_cal)))
        group_mask = np.zeros((len(assignments), len(names)), dtype=bool)
        group_mask[np.arange(len(assignments))[:, None], assignments] = True
        is_cal = group_mask[:, codes]
        counts = is_cal.sum(axis=1)
        k = np.ceil((counts + 1) * target).astype(int)
        if (k > counts).any():
            raise ValueError("An allocation has insufficient calibration molecules")
        # Held molecules are sorted by absolute residual, so this locates the k-th calibration score.
        radii = held.residual.to_numpy()[np.argmax(is_cal.cumsum(axis=1) >= k[:, None], axis=1)]
        test_hits = ~is_cal & (held.residual.to_numpy() <= radii[:, None])
        fractions = test_hits.sum(axis=1) / (~is_cal).sum(axis=1)
        original = (is_cal == held.split.eq("calibration").to_numpy()).all(axis=1)
        if original.sum() != 1 or not np.isclose(radii[original][0], primary.at[model, "q"], rtol=0, atol=1e-12):
            raise ValueError("The original allocation or radius was not reproduced")
        for metric, values in [("half_width", radii), ("test_fraction_covered", fractions)]:
            levels = np.quantile(values, [0, .05, .50, .95, 1])
            summary.append({"model": model, "metric": metric, "allocations": len(assignments),
                            "original_value": values[original][0],
                            **dict(zip(["min", "p05", "median", "p95", "max"], levels, strict=True))})
        for row in panel.loc[panel.split.eq("candidate")].itertuples():
            keeps_gate = (row.prediction - radii >= gate).sum()
            candidates.append({"model": model, "molecule_id": row.molecule_id, "activity_gate": gate,
                               "allocations": len(radii), "lower_at_or_above_gate": int(keeps_gate),
                               "fraction": keeps_gate/len(radii)})
    pd.DataFrame(summary).to_csv(OUT / "split_sensitivity.csv", index=False)
    pd.DataFrame(candidates).to_csv(OUT / "split_thresholds.csv", index=False)


if __name__ == "__main__":
    main()
