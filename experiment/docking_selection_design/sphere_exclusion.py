"""Derive the number of representatives by RF-ordered sphere exclusion at each study threshold."""
import numpy as np
import pandas as pd
from rdkit import DataStructs

from coverage import CUTOFFS, HERE, load_inputs


def assign(frame, initial, fps, cutoff):
    picked = list(np.flatnonzero(initial))
    chosen_fps = [fps[i] for i in picked]
    representative = np.arange(len(frame))
    similarity = np.ones(len(frame))
    for i in np.flatnonzero(~initial):
        distances = DataStructs.BulkTanimotoSimilarity(fps[i], chosen_fps)
        pos = int(np.argmax(distances))
        if distances[pos] >= cutoff:
            representative[i] = picked[pos]
            similarity[i] = distances[pos]
        else:
            picked.append(i)
            chosen_fps.append(fps[i])
    chosen = np.zeros(len(frame), dtype=bool)
    chosen[picked] = True
    if (not np.all(chosen[representative]) or np.any(similarity < cutoff)
            or not np.array_equal(chosen, representative == np.arange(len(frame)))
            or not np.all(representative[~chosen] < np.flatnonzero(~chosen))):
        raise AssertionError("Eligibility or assignments do not agree with the RF-first rule.")
    return chosen, representative, similarity


def main():
    _, frame, initial, fps = load_inputs()
    rows = []
    for cutoff in CUTOFFS:
        chosen, rep, score = assign(frame, initial, fps, cutoff)
        rows.append({"tanimoto_cutoff": cutoff, "total_pool": len(frame), "total_panel": int(chosen.sum()),
                     "additional_dockings": int(chosen.sum() - initial.sum()),
                     "excluded_with_representative": int((~chosen).sum()),
                     "scaffolds_in_panel": frame.loc[chosen, "scaffold"].nunique(),
                     "min_assignment_tanimoto_among_excluded": score[~chosen].min(),
                     "median_assignment_tanimoto_among_excluded": np.median(score[~chosen])})
        if cutoff == 0.5:
            mapping = frame[["molecule_id", "qualified_rank", "scaffold"]].copy()
            mapping["already_docked"] = initial
            mapping["representative"] = chosen
            mapping["representative_id"] = frame.molecule_id.to_numpy()[rep]
            mapping["assignment_tanimoto"] = score
            mapping.to_csv(HERE / "sphere_assignments_t0_5.csv.gz", index=False,
                           compression={"method": "gzip", "mtime": 0})
        print(f"T >= {cutoff}: {chosen.sum()} representatives", flush=True)
    pd.DataFrame(rows).to_csv(HERE / "sphere_sizes.csv", index=False)


if __name__ == "__main__":
    main()
