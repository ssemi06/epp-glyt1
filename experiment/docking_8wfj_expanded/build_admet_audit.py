"""Build and reopen the W13 Excel crosswalk of exploratory panel membership and fixed ADMET flags."""

import csv
import gzip
import json
from pathlib import Path
import tempfile

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
AUDIT = EXP / "selection_audit"
BOOK = HERE / "도킹_ADMET_대조.xlsx"
ENDPOINTS = ("hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB")
HEAD = [
    "ChEMBL ID", "탐색패널 위치", "RF 전체 통과군 순위", "분자 구분", "탐색패널 포함(1)",
    "탐색용 입력 준비 실패(1)", "탐색선발에서 ADMET으로 실제 제외(1)",
    "고정 ADMET 적용 시 종합 제외(1)", *[f"{k} 기준 위반(1)" for k in ENDPOINTS], *ENDPOINTS,
    "기존 고정 ADMET 최종3(1)", "기존 고정 ADMET 최종 순위",
]


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def table(book, name, header, records, widths):
    ws = book.create_sheet(name)
    ws.append(header)
    for record in records:
        ws.append(record)
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = ws.dimensions
    ws.row_dimensions[1].height = 43
    for cell in ws[1]:
        cell.font = Font(name="맑은 고딕", size=10, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="21445B")
        cell.alignment = Alignment(vertical="center", wrap_text=True)
    for column, width in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(column)].width = width
    return ws


def main():
    panel = rows(EXP / "docking_selection_design/recommended_panel.csv")
    original = rows(EXP / "docking_8wfj_67/candidates.csv")
    main_ready = rows(HERE / "candidates.csv")
    backup, = rows(HERE / "replacement/candidates.csv")
    repl = json.loads((HERE / "replacement/selection.json").read_text(encoding="utf-8"))
    resolution = json.loads((HERE / "preparation_resolution.json").read_text(encoding="utf-8"))
    rejected, = resolution["unavailable_ids"]
    actual = {r["molecule_id"] for r in [*original, *main_ready, backup]}
    positions = {r["molecule_id"]: int(r["panel_position"]) for r in panel}
    positions[backup["molecule_id"]] = int(backup["panel_position"])
    old = {r["molecule_id"] for r in original}
    if (repl["replacement"]["unavailable_id"] != rejected or actual != (set(positions) - {rejected})
            or len(actual) != 579 or len(positions) != 580
            or {positions[mid] for mid in actual} != set(range(1, 580))):
        raise ValueError("Invalid realized exploratory panel")
    decisions = {r["molecule_id"]: r for r in rows(AUDIT / "admet_scenario_decisions.csv.gz")}
    finalists = {r["molecule_id"]: int(r["panel_rank"]) for r in rows(AUDIT / "finalist_decisions.csv")}
    threshold = json.loads((AUDIT / "admet_gate.json").read_text(encoding="utf-8"))["thresholds"]
    if (len(decisions) != 24962 or set(finalists.values()) != {1, 2, 3} or set(finalists) & actual
            or tuple(t["endpoint"] for t in threshold) != ENDPOINTS):
        raise ValueError("Invalid ADMET tables or unexpected panel overlap")

    def audit_row(mid, role):
        data = decisions[mid]
        scores = [float(data[k]) for k in ENDPOINTS]
        flags = []
        for score, t in zip(scores, threshold, strict=True):
            if t["operator"] not in ("lt", "ge"):
                raise ValueError("Unknown ADMET threshold comparison")
            fails = score >= t["value"] if t["operator"] == "lt" else score < t["value"]
            flags.append(int(fails))
        stored = set(filter(None, data["fixed_failed_endpoints"].split("|")))
        if stored != {k for k, fail in zip(ENDPOINTS, flags) if fail}:
            raise ValueError(f"Raw scores disagree with archived ADMET decisions for {mid}")
        return [mid, positions.get(mid), int(data["qualified_rank"]), role, int(mid in actual),
                int(mid == rejected), 0, int(any(flags)), *flags, *scores, int(mid in finalists), finalists.get(mid)]

    panel_rows = []
    for mid in sorted(actual, key=positions.get):
        role = "기존 67개" if mid in old else "대체 입력" if mid == backup["molecule_id"] else "추가 원안"
        panel_rows.append(audit_row(mid, role))
    missed = [audit_row(rejected, "입체구조 생성 실패")]
    final_rows = [audit_row(mid, "별도 ADMET 최종후보") for mid in sorted(finalists, key=finalists.get)]
    if sum(r[7] for r in panel_rows) != 549 or any(r[7] for r in final_rows):
        raise ValueError("Archived fixed ADMET count differs from the reviewed cohort")
    book = Workbook()
    book.remove(book.active)
    overview = [
        ("실제 탐색 도킹 패널", 579, "기존 67개 + 추가 원안 511개 + 대체 1개. 선정표이며 실행 완료 여부는 분자별 로그에서 확인한다."),
        ("고정 ADMET 다섯 조건 통과", 30, "579개에 기존 고정 기준을 대입해 모두 통과한 수."),
        ("고정 ADMET 조건 1개 이상 위반", 549, "탐색 패널에는 포함됨. 실제 탐색 선발은 구조 대표성 기준을 사용했다."),
        ("ADMET으로 실제 탐색 제외", 0, "탐색 패널 선정에서 ADMET을 제외 조건으로 사용한 건수."),
        ("원안 중 입력 준비 실패", 1, f"{rejected}의 지정 입체화학을 유지한 3차원 구조 생성 실패. 대체 ID {backup['molecule_id']}가 같은 위치를 차지했다."),
        ("검토한 고유 탐색 후보 ID", 580, "실제 패널 579개와 입력 준비 실패 1개."),
        ("기존 고정 ADMET 최종 후보", 3, "RF·ADMET 별도 선발 경로에서 최종 3개. 579개 탐색 패널과 중복은 0개."),
        ("579개와 기존 최종 3개 교집합", 0, "세 후보는 별도 시트에 기록했다."),
        ("중복 제거한 표 전반의 고유 ID", 583, "탐색 검토 580개와 기존 고정 ADMET 최종 3개."),
        ("0/1 해석", None, "열 제목의 사건이 발생하면 1, 아니면 0. 종합 제외는 다섯 위반 플래그 중 하나라도 1인 경우다."),
        ("고정 ADMET 통과 기준", None, "hERG, AMES, DILI, CYP3A4_Veith는 각각 0.5 미만. Solubility_AqSolDB는 −5 이상 (예측 log₁₀ mol/L)."),
    ]
    ws = table(book, "요약", ["항목", "값", "해석"], overview, [40, 15, 100])
    for r in range(2, ws.max_row + 1):
        ws.cell(r, 3).alignment = Alignment(wrap_text=True, vertical="center")
        ws.row_dimensions[r].height = 32
    widths = [21, 15, 16, 23, 15, 17, 22, 20, 13, 13, 13, 17, 20, 12, 12, 12, 16, 20, 18, 17]
    for sheet, data in (("탐색패널_579", panel_rows), ("입력실패_1", missed), ("기존ADMET최종_3", final_rows)):
        ws = table(book, sheet, HEAD, data, widths)
        for cells in ws.iter_rows(min_row=2, min_col=14, max_col=18):
            for cell in cells:
                cell.number_format = "0.000000"
    sources = [
        ("전체 ChEMBL 고유 ID의 Ro5 값·제외 사유 (2,921,148개)", "../ro5_audit/id_ro5.csv.gz"),
        ("전체 ChEMBL ID의 활동 우선 경로 최종 판정 (2,921,148개)", "../scaffold_quota/id_decisions.csv.gz"),
        ("물성 통과 모분자 단계별 플래그 (24,962개, 엑셀)", "../selection_audit/선별_단계_감사.xlsx"),
        ("24,962개 모분자 고정 ADMET 예측값·위반 항목·시나리오별 실제 판정", "../selection_audit/admet_scenario_decisions.csv.gz"),
        ("고정 기준 수치·비교 연산자", "../selection_audit/admet_gate.json"),
        ("기존 고정 ADMET 최종 3개 및 RF 순위", "../selection_audit/finalist_decisions.csv"),
        ("최초 탐색 579개 제안 및 위치", "../docking_selection_design/recommended_panel.csv"),
        ("기존 67개 입력", "../docking_8wfj_67/candidates.csv"), ("추가 입력 511개", "candidates.csv"),
        ("입체화학 검토·실패 판정", "preparation_resolution.json"),
        ("대체 입력 1개의 결정과 파일 체크섬", "replacement/selection.json"),
    ]
    if any(not (HERE / path).is_file() for _, path in sources):
        raise FileNotFoundError("An audit reference is unavailable")
    table(book, "출처", ["용도·범위", "이 워크북 폴더 기준 상대 경로"], sources, [65, 83])
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        staged = Path(tmp) / BOOK.name
        book.save(staged)
        saved = load_workbook(staged, read_only=True, data_only=True)
        try:
            current = list(saved["탐색패널_579"].values)[1:]
            errors = list(saved["입력실패_1"].values)[1:]
            finalists_saved = list(saved["기존ADMET최종_3"].values)[1:]
            if (len(current) != 579 or {r[0] for r in current} != actual or sum(r[7] for r in current) != 549
                    or sum(not r[7] for r in current) != 30 or any(r[6] or r[18] or not r[4] for r in current)
                    or any(r[7] != int(any(r[8:13])) for r in [*current, *errors, *finalists_saved])
                    or len(errors) != 1 or errors[0][0] != rejected or errors[0][4:7] != (0, 1, 0)
                    or [r[19] for r in finalists_saved] != [1, 2, 3]
                    or {r[0] for r in finalists_saved} != set(finalists) or any(r[4] for r in finalists_saved)):
                raise ValueError("Excel round-trip audit failed")
        finally:
            saved.close()
        staged.replace(BOOK)
    print(f"Verified {BOOK.name}: 579 exploratory; 30 pass / 549 fail; one geometry failure; final-three overlap 0.")


if __name__ == "__main__":
    main()
