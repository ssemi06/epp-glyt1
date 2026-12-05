"""Plot external scaffold contributions and sample-size-adjusted coverage at A4 text width."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    counts = pd.read_csv(HERE / "added_coverage.csv").query("stage == 'qualified'").set_index("cohort")
    rare = pd.read_csv(HERE / "rarefaction.csv").query("stage == 'eligible' and sample_parents == 1000").set_index("cohort")
    cohorts = ["drugbank", "coconut", "enamine", "zinc"]
    labels = ["DrugBank 승인약", "COCONUT", "Enamine", "ZINC20"]
    plt.rcParams.update({"font.family": ["Malgun Gothic", "DejaVu Sans"], "font.size": 10, "axes.unicode_minus": False})
    fig, (ax, normalized) = plt.subplots(1, 2, figsize=(7.0, 2.65), gridspec_kw={"width_ratios": [1, 1]})
    fig.subplots_adjust(left=.2, right=.96, bottom=.22, top=.76, wspace=.32)
    pos = np.arange(len(cohorts))
    total = counts.loc[cohorts, "unique_scaffolds"]
    extra = counts.loc[cohorts, "new_scaffolds_vs_chembl_and_reinvent"]
    ax.barh(pos, total, height=.47, color="#c6d7e0", label="통과 골격 전체")
    ax.barh(pos, extra, height=.47, color="#086f65", label="두 비교군에 없는 골격")
    for i, (new, all_) in enumerate(zip(extra, total, strict=True)):
        ax.text(all_+3, i, f"{new}/{all_}", va="center", fontsize=9)
    ax.set_xlim(0, 120)
    ax.set_yticks(pos, labels)
    ax.set_title("선별 통과 후", loc="left", weight="bold")
    ax.set_xlabel("추가 골격 / 통과 골격 (개)")
    expected = rare.loc[cohorts, "expected_scaffolds"]
    normalized.hlines(pos, 0, expected, color="#b4d3cf", lw=3)
    normalized.scatter(expected, pos, color="#086f65", s=29)
    for i, value in enumerate(expected):
        normalized.annotate(f"{value:.0f}", (value, i), xytext=(-2, -11), textcoords="offset points", ha="center", fontsize=9)
    normalized.set_xlim(0, 1050)
    normalized.set_xticks([0, 500, 1000])
    normalized.set_title("같은 크기의 선별 전 표본", loc="left", weight="bold")
    normalized.set_xlabel("모분자 1,000개의 기대 골격 수")
    normalized.set_yticks(pos, [])
    for axis in (ax, normalized):
        axis.set_ylim(3.62, -.55)
        axis.spines[["top", "right", "left"]].set_visible(False)
        axis.tick_params(axis="y", length=0)
    fig.savefig(HERE / "report_coverage.png", dpi=300, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
