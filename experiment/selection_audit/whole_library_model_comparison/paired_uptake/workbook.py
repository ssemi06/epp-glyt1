"""Create a Korean results workbook with a separate input sheet for future paired measurements."""

import argparse
import json
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation

HERE = Path(__file__).resolve().parent
NAME = "두_후보_GlyT1_실측대조.xlsx"
INK = "173849"
ACCENT = "246D75"
FONT = "맑은 고딕"
COMPOUNDS = ("CHEMBL4575765", "CHEMBL4545680")


def setup(sheet, title, subtitle, headers, widths):
    n = len(headers)
    for row, text, size, shade in ((1, title, 17, INK), (2, subtitle, 10, "355463")):
        sheet.merge_cells(start_row=row, start_column=1, end_row=row, end_column=n)
        cell = sheet.cell(row, 1, text)
        cell.font = Font(name=FONT, size=size, bold=row == 1, color=shade)
        cell.alignment = Alignment(vertical="center", wrap_text=True)
    sheet.row_dimensions[1].height = 38
    sheet.row_dimensions[2].height = 40
    for col, (header, width) in enumerate(zip(headers, widths, strict=True), 1):
        cell = sheet.cell(4, col, header)
        cell.font = Font(name=FONT, bold=True, color="FFFFFF", size=10)
        cell.fill = PatternFill("solid", fgColor=ACCENT)
        cell.alignment = Alignment(wrap_text=True, vertical="center")
        sheet.column_dimensions[get_column_letter(col)].width = width
    sheet.row_dimensions[4].height = 32
    sheet.freeze_panes = "B5"
    sheet.sheet_view.showGridLines = False
    sheet.print_options.horizontalCentered = True
    sheet.sheet_properties.pageSetUpPr.fitToPage = True
    sheet.page_setup.orientation = "landscape"
    sheet.page_setup.fitToWidth = 1
    sheet.page_setup.fitToHeight = 1


def body(sheet, row, values):
    for col, value in enumerate(values, 1):
        cell = sheet.cell(row, col, value)
        cell.font = Font(name=FONT, size=10, color=INK)
        cell.alignment = Alignment(vertical="center", wrap_text=True)
        if row % 2:
            cell.fill = PatternFill("solid", fgColor="EDF4F3")
    sheet.row_dimensions[row].height = 38


def link(cell, target):
    cell.hyperlink = target
    cell.font = Font(name=FONT, size=10, color="235B90", underline="single")


def rank_formula(n):
    a, b, av, bv = f"E{n}", f"H{n}", f"F{n}", f"I{n}"

    def upper(rel):
        return f'OR({rel}="=",{rel}="<",{rel}="<=")'

    def lower(rel):
        return f'OR({rel}="=",{rel}=">",{rel}=">=")'

    def strictly_less(left_rel, left_value, right_rel, right_value):
        return (
            f"AND({upper(left_rel)},{lower(right_rel)},OR({left_value}<{right_value},"
            f'AND({left_value}={right_value},OR({left_rel}="<",{right_rel}=">"))))'
        )

    valid = f"AND(OR({upper(a)},{lower(a)}),OR({upper(b)},{lower(b)}),ISNUMBER({av}),ISNUMBER({bv}),{av}>0,{bv}>0)"
    compared = (
        f'IF(AND({a}="=",{b}="=",{av}={bv}),"동률",'
        f'IF({strictly_less(a, av, b, bv)},"A 우세",IF({strictly_less(b, bv, a, av)},"B 우세","순서 미정")))'
    )
    return (
        f'=IF(COUNTA(A{n}:I{n})=0,"",IF(COUNTA(A{n}:I{n})<9,"입력 대기",IF({valid},{compared},"입력 확인")))'
    )


def generate(path):
    report = json.loads((HERE / "measurement_review.json").read_text(encoding="utf-8"))
    book = Workbook()
    summary = book.active
    summary.title = "후보 대조"
    setup(
        summary,
        "사람 GlyT1 글리신 흡수 · 두 후보 실측 대조",
        f"{report['date']} 기준으로 두 후보의 동일 조건 실측 순서는 미정이다. 활성 예측과 공개 실험 결과는 다른 열에 표시했다.",
        [
            "후보",
            "PubChem CID",
            "RF 예측 pIC₅₀",
            "Chemprop 예측 pIC₅₀",
            "공개 GlyT1 흡수 IC₅₀ (nM)",
            "확인한 공개 실험",
        ],
        [23, 16, 18, 22, 24, 52],
    )
    notes = ["미생물 관련 백분율 측정 6건", "DNA2 효소 실험 2건. 등록 구조의 입체중심 1개는 미지정."]
    for idx, (mid, note) in enumerate(zip(COMPOUNDS, notes, strict=True), 5):
        cand = report["candidates"][mid]
        body(
            summary,
            idx,
            [
                mid,
                cand["pubchem_cid"],
                cand["RF_pIC50"],
                cand["Chemprop_pIC50"],
                cand["reported_human_GlyT1_uptake_IC50_nM"],
                note,
            ],
        )
        link(summary.cell(idx, 2), f"https://pubchem.ncbi.nlm.nih.gov/compound/{cand['pubchem_cid']}")
        for col in (3, 4):
            summary.cell(idx, col).number_format = "0.000"
    totals = report["same_assay_test"]["overall"]
    for idx, note in enumerate(
        (
            "공개 실험은 ChEMBL과 PubChem에서 같은 실험을 한 번씩만 셌다. 개별 기록은 ‘공개 실험’ 시트에서 확인할 수 있다.",
            f"같은 실험에서 측정한 기존 시험 분자 {totals['pairs']}쌍 중 두 모델이 반대로 정렬한 것은 {totals['discordant']}쌍이다. "
            f"그중 RF가 {totals['rf_correct']}쌍, Chemprop이 {totals['chemprop_correct']}쌍의 관측 순서를 맞혔다.",
            "두 후보의 예측 격차는 RF 0.736, Chemprop 0.865 pIC₅₀다. 기존 측정쌍에서 두 모델이 반대로 예측하면서 두 격차를 모두 충족한 사례는 0쌍이다.",
            "두 후보를 실제로 같은 조건에서 측정한 결과는 ‘실측 입력’에 기록한다. 두 번째 시료의 로트와 입체형을 함께 적는다.",
        ),
        9,
    ):
        summary.merge_cells(start_row=idx, start_column=1, end_row=idx, end_column=6)
        body(summary, idx, [note])
    public = book.create_sheet("공개 실험")
    setup(
        public,
        "후보에 연결된 공개 실험",
        "각 행의 ChEMBL activity ID와 PubChem AID는 동일한 실험을 가리킨다. ID를 누르면 해당 원자료가 열린다.",
        [
            "후보",
            "ChEMBL activity ID",
            "ChEMBL assay ID",
            "PubChem AID",
            "표적 ID",
            "지표",
            "수치",
            "단위",
            "원기록의 정성 판정",
        ],
        [22, 21, 21, 17, 20, 20, 14, 12, 24],
    )
    for idx, r in enumerate(report["public_assays"], 5):
        body(
            public,
            idx,
            [
                r["candidate"],
                r["chembl_activity_id"],
                r["chembl_assay_id"],
                r["pubchem_aid"],
                r["target_id"],
                r["endpoint"],
                float(r["value"]) if r["value"] is not None else None,
                r["units"],
                r["text"],
            ],
        )
        link(
            public.cell(idx, 2),
            f"https://www.ebi.ac.uk/chembl/api/data/activity/{r['chembl_activity_id']}.json",
        )
        link(public.cell(idx, 4), f"https://pubchem.ncbi.nlm.nih.gov/bioassay/{r['pubchem_aid']}")
    public.auto_filter.ref = f"A4:I{public.max_row}"
    compare = book.create_sheet("문헌 실험별 검산")
    setup(
        compare,
        "골격 시험 세트 · 같은 실험 안의 분자쌍",
        "사람 GlyT1 글리신 흡수 IC₅₀를 같은 assay ID 안에서 비교했다. ‘RF 일치’와 ‘Chemprop 일치’는 두 예측 순서가 반대인 쌍만 센다. 여러 쌍이 같은 분자를 공유한다.",
        [
            "ChEMBL assay ID",
            "시험 분자 수",
            "전체 쌍",
            "두 모델 반대",
            "RF 일치",
            "Chemprop 일치",
            "두 후보만큼 양쪽 격차가 큰 반대 쌍",
        ],
        [24, 16, 16, 18, 17, 18, 30],
    )
    for idx, r in enumerate(report["same_assay_test"]["per_assay"], 5):
        body(
            compare,
            idx,
            [
                r[k]
                for k in (
                    "assay_id",
                    "molecules",
                    "pairs",
                    "discordant",
                    "rf_correct",
                    "chemprop_correct",
                    "both_margins_if_discordant",
                )
            ],
        )
        link(compare.cell(idx, 1), f"https://www.ebi.ac.uk/chembl/api/data/assay/{r['assay_id']}.json")
    body(
        compare,
        compare.max_row + 1,
        [
            "합계",
            report["same_assay_test"]["test_molecules"],
            *[
                totals[k]
                for k in (
                    "pairs",
                    "discordant",
                    "rf_correct",
                    "chemprop_correct",
                    "both_margins_if_discordant",
                )
            ],
        ],
    )
    entry = book.create_sheet("실측 입력")
    setup(
        entry,
        "동일 조건 사람 GlyT1 글리신 흡수 IC₅₀ 입력",
        "A = CHEMBL4575765, B = CHEMBL4545680. 같은 조건에서 얻은 두 값을 nM로 환산해 한 줄에 입력한다. 조건 ID에는 세포·글리신 농도·판독 시점을 추적할 수 있는 기록을 연결한다.",
        [
            "실험·배치 ID",
            "원자료 파일 또는 기록 ID",
            "공통 조건 ID",
            "A 시료·로트",
            "A 관계",
            "A IC₅₀ (nM)",
            "B 시료·로트·입체형",
            "B 관계",
            "B IC₅₀ (nM)",
            "측정된 두 시료의 순서",
        ],
        [19, 27, 24, 22, 11, 17, 28, 11, 17, 24],
    )
    dv = DataValidation(type="list", formula1='"=,<,<=,>,>="', allow_blank=True, showErrorMessage=True)
    dv.error = "목록에서 보고 관계를 고르세요."
    entry.add_data_validation(dv)
    dv.add("E5:E24")
    dv.add("H5:H24")
    for idx in range(5, 25):
        body(entry, idx, [None] * 9 + [rank_formula(idx)])
        for col in (5, 8):
            entry.cell(idx, col).number_format = "@"
        for col in (6, 9):
            entry.cell(idx, col).number_format = "0.########"
    entry.merge_cells("A26:J26")
    body(
        entry,
        26,
        [
            "‘우세’는 보고값 또는 서로 겹치지 않는 범위에서 IC₅₀가 더 낮은 시료를 뜻한다. 반복 간 변동과 신뢰구간은 원자료에서 함께 검토한다."
        ],
    )
    entry.merge_cells("A27:J27")
    body(
        entry,
        27,
        [
            "B는 공개 구조에서 입체형이 지정되지 않았다. R·S 중 하나를 측정한 경우에는 해당 시료형의 결과로 기록한다."
        ],
    )
    book.calculation.fullCalcOnLoad = True
    with path.open("xb") as f:
        book.save(f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=HERE / NAME,
        help="New workbook path; existing measurements are protected",
    )
    generate(parser.parse_args().output)
