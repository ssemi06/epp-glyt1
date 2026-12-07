"""Extend the archived full-release funnel with the W13 Ro5 and scaffold decisions."""
import argparse
import csv
import gzip
import io
import json
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import draw, load_figure_data


def save_release_decisions(parents):
    archived = HERE.parent / "full_library/selection"
    audit = json.loads((archived / "selection_audit.json").read_text(encoding="utf-8"))
    by_id = {p["molecule_id"]: p for p in parents}
    translated = {"selected": "selected", "retained": "retained_below_final_three",
                  "excluded_scaffold_cap": "excluded_scaffold_cap3", "excluded_ro5": "excluded_ro5"}
    changed_stages = {"selected", "lower_ranked_same_scaffold", "below_representative_cap"}
    counts = Counter()
    with TemporaryDirectory(dir=HERE) as directory:
        dst = Path(directory) / "id_decisions.csv.gz"
        with gzip.open(archived / "id_decisions.csv.gz", "rt", encoding="utf-8", newline="") as src, dst.open("wb") as raw:
            with gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=4) as stream:
                with io.TextIOWrapper(stream, encoding="utf-8", newline="") as out:
                    writer = csv.writer(out, lineterminator="\n")
                    writer.writerow(["molecule_id", "decision", "failed_property_rules", "within_scaffold_rank_after_ro5"])
                    for row in csv.DictReader(src):
                        decision = row["decision"]
                        rank = ""
                        parent = by_id.pop(row["molecule_id"], None)
                        if (parent is not None) != (decision in changed_stages):
                            raise ValueError(f"Archived and W13 populations disagree for {row['molecule_id']}")
                        if parent is not None:
                            decision = translated[parent["primary_cap3_status"]]
                            rank = parent["within_scaffold_rank_after_ro5"]
                        counts[decision] += 1
                        writer.writerow([row["molecule_id"], decision, row["failed_property_rules"], rank])
        if by_id or sum(counts.values()) != audit["release_ids"]:
            raise ValueError("Unmatched IDs in the W13 release decision ledger")
        summary = Path(directory) / "decision_counts.csv"
        with summary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["decision", "id_count"])
            writer.writerows(sorted(counts.items()))
        dst.replace(HERE / dst.name)
        summary.replace(HERE / summary.name)


def main(*, figures_only=False):
    archived, labels, _ = load_figure_data()
    before = [row for row in archived if int(row["order"]) <= 10]
    if before[-1]["stage"] != "physicochemical":
        raise ValueError("Unexpected last stage before the W13 audit")
    with gzip.open(HERE / "parent_decisions.csv.gz", "rt", newline="", encoding="utf-8") as stream:
        parents = list(csv.DictReader(stream))
    if len(parents) != int(before[-1]["count"]):
        raise ValueError("Qualified population differs from the archived screening funnel")
    eligible = [p for p in parents if p["ro5_status"] == "pass"]
    retained = [p for p in eligible if p["primary_cap3_status"] in ("selected", "retained")]
    selected = sorted((p for p in retained if p["primary_cap3_status"] == "selected"),
                      key=lambda p: int(p["qualified_rank"]))
    rows = before.copy()
    for stage, group, label in (
        ("ro5_pass", eligible, "Lipinski 위반 1개 이하"),
        ("ro5_cap3", retained, "골격마다 상위 최대 3개 보존"),
        ("top_representatives", selected, "보존한 모분자 중 최종 후보 선발"),
    ):
        scaffolds = {p["scaffold"] for p in group}
        novel = {p["scaffold"] for p in group if p["seen_training_scaffold"] == "False"}
        rows.append(dict(order=len(rows) + 1, stage=stage, unit="unique_parent", count=len(group),
                         unique_parents=len(group), scaffold_groups=len(scaffolds),
                         scaffold_groups_absent_from_train=len(novel),
                         acyclic_records=sum(p["scaffold"] == "ACYCLIC" for p in group)))
        labels[stage] = label
    with (HERE / "representatives.csv").open(encoding="utf-8", newline="") as stream:
        panel = [r["molecule_id"] for r in csv.DictReader(stream) if r["scenario"] == "ro5_cap3"]
    if [r["molecule_id"] for r in selected] != panel:
        raise ValueError("Mismatch between the primary scaffold ledger and representative IDs")
    if not figures_only:
        save_release_decisions(parents)
        with (HERE / "screening_funnel.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with (HERE.parent / "selection_audit/admet_finalists.csv").open(encoding="utf-8-sig",
                                                                    newline="") as stream:
        fixed = sorted((r for r in csv.DictReader(stream) if r["scenario"] == "fixed"),
                       key=lambda r: int(r["panel_rank"]))
    if len(fixed) != 3:
        raise ValueError("Expected three fixed-ADMET finalists")
    notes = [f"물성을 통과한 {len(parents):,}개에서 Lipinski 위반 수를 확인한 결과, 추가 제외는 {len(parents) - len(eligible):,}개였다.",
             "보고서의 최종 후보 3개(" + " · ".join(r["molecule_id"] for r in fixed) +
             ")는 같은 통과 모분자에서 갈라지는 고정 ADMET 갈래에서 나온다."]
    draw((rows, labels, selected), output=HERE, footnotes=notes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true", help="선별 원장을 보존하고 그림만 다시 생성한다.")
    main(figures_only=parser.parse_args().figures_only)
