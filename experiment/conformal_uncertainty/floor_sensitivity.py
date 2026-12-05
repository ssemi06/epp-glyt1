"""Check how the prespecified spread floor affects the normalized intervals."""
import numpy as np
import pandas as pd

from frozen import HERE, SPREAD_FLOOR, quantile, read


def main():
    intervals = read(HERE / "intervals.csv")
    normalized = intervals.loc[intervals.method.eq("scaled")]
    results = []
    for model, group in normalized.groupby("model"):
        calibration = group.split.eq("calibration")
        test = group.split.eq("test")
        candidates = group.split.eq("candidate")
        if not (group.spread > 0).all():
            raise ValueError("A zero spread makes the comparison without a floor undefined")
        for floor in (0.0, 0.025, SPREAD_FLOOR, 0.10):
            scale = group.spread.clip(lower=floor)
            residual = (group.prediction - group.observed).abs()
            rank, q = quantile((residual / scale)[calibration])
            widths = 2 * q * scale
            inside = group.observed.between(group.prediction - widths / 2, group.prediction + widths / 2)
            if floor == SPREAD_FLOOR:
                np.testing.assert_allclose(widths, group.width, atol=1e-12, rtol=0)
                if not np.array_equal(inside[test], group.loc[test, "covered"]):
                    raise ValueError("Reference test coverage differs from the frozen analysis")
            row = {
                "model": model, "floor_pIC50": floor, "prespecified": floor == SPREAD_FLOOR,
                "n_calibration": int(calibration.sum()), "order_statistic": rank, "q": q,
                "n_test": int(test.sum()), "test_covered": int(inside[test].sum()),
                "test_median_width": float(widths[test].median()),
                "n_calibration_below_floor": int((group.spread[calibration] < floor).sum()),
                "n_test_below_floor": int((group.spread[test] < floor).sum()),
                "n_candidates_below_floor": int((group.spread[candidates] < floor).sum()),
            }
            for molecule_id, width in zip(group.loc[candidates, "molecule_id"], widths[candidates], strict=True):
                row[f"{molecule_id}_width"] = width
            results.append(row)
    pd.DataFrame(results).to_csv(HERE / "floor_sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
