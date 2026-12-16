"""Draw the GlyT1 model selection and execution summary from the two verified tables."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font

LABELS = {"TrainMedian": "학습 중앙값", "RandomForest": "Random Forest"}
EVALUATION = ("TrainMedian", "RandomForest", "Chemprop")
EXECUTION = ("RandomForest", "Chemprop", "ADMET-AI", "GNINA", "AutoDock Vina", "REINVENT4",
             "ChemBERTa-2", "AttentiveFP", "LightGBM", "SCScore · RAscore",
             "Chemprop 다중작업 (GlyT1+GlyT2)", "GlyT2 단일작업 (RandomForest)")
PAGE_WIDTH = 480  # Vector points, approximately 169 mm at report scale.
FONT_MEASURE = TextToPath()


def rows_by_model(name, expected):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_model = {row["model"]: row for row in rows}
    if len(rows) != len(by_model) or set(by_model) != set(expected):
        raise ValueError(f"Unexpected model set in {name}")
    return by_model


def wrap(text, family, size, width, weight="normal"):
    """Fit Korean words and numeric labels within the vector column in points."""
    prop = FontProperties(family=family, size=size, weight=weight)
    lines = []
    line = ""
    for word in text.split():
        candidate = " ".join(filter(None, (line, word)))
        if line and FONT_MEASURE.get_text_width_height_descent(candidate, prop, False)[0] > width:
            lines.append(line)
            line = word
        else:
            line = candidate
    return [*lines, line]


def duration(seconds, estimated=False):
    if not seconds:
        return "기록 없음"
    total = round(float(seconds))
    hours, rest = divmod(total, 3600)
    minutes, secs = divmod(rest, 60)
    if hours:
        text = f"{hours}시간 {minutes}분"
    elif minutes:
        text = f"{minutes}분 {secs:02}초"
    else:
        text = f"{secs}초"
    return f"{text} (추정)" if estimated else text


def draw():
    performance = rows_by_model("performance.csv", EVALUATION)
    execution = rows_by_model("execution.csv", EXECUTION)
    if not any(row["selected_for_ranking"].lower() == "true" for row in performance.values()):
        raise ValueError("순위 모델이 표시되지 않았습니다")
    family = korean_font()
    plt.rcParams.update({"font.family": family, "text.color": INK, "pdf.fonttype": 42})
    margin, right = 8, PAGE_WIDTH - 8
    role_x, time_x = 119, right
    details_width = 270
    detail_rows = []
    for key in EXECUTION:
        row = execution[key]
        name = wrap(LABELS.get(key, key), family, 11.1, role_x - margin - 8, weight="bold")
        hardware = wrap(row["resource_ko"], family, 9.4, role_x - margin - 8)
        role = wrap(row["role_ko"], family, 11, details_width)
        scope = wrap(row["scope_ko"], family, 10.2, details_width)
        height = max(36, 13 * (len(role) + len(scope)) + 10,
                     13 * len(name) + 12 * len(hardware) + 14)
        detail_rows.append((key, name, hardware, role, scope, height))

    sample = execution["RandomForest"]
    sample_size = int(sample["sample_rows"])
    if sample_size != int(execution["Chemprop"]["sample_rows"]):
        raise ValueError("Replay workloads differ between activation models")
    replay = (f"{sample_size:,}개 입력을 재실행한 프로세스 CPU 시간은 구조 처리·RF {float(sample['sample_process_cpu_s']):.1f}초, "
              f"Chemprop {float(execution['Chemprop']['sample_process_cpu_s']):.1f}초였다.")
    with (HERE / "unused.csv").open(encoding="utf-8-sig", newline="") as stream:
        skipped = list(csv.DictReader(stream))
    skipped_rows = []
    for row in skipped:
        name = wrap(row["model"], family, 11.1, role_x - margin - 8, weight="bold")
        kind = wrap(row["kind_ko"], family, 9.4, role_x - margin - 8)
        reason = wrap(row["reason_ko"], family, 10.2, details_width)
        height = max(30, 27 + 13 * len(reason) + 8, 13 * len(name) + 12 * len(kind) + 14)
        skipped_rows.append((row, name, kind, reason, height))
    note_texts = [replay,
                  "'추정'은 층화 표본에서 잰 행당 CPU 시간에 전체 행 수를 곱한 값이며 전수 경과시간은 계측하지 않았다.",
                  "GNINA 경과 시간은 병렬 실행 시작부터 종료까지이며 가상머신 지연 약 17분을 포함한다."]
    footnotes = [wrap(note, family, 10.2, right - margin) for note in note_texts]
    half = (len(detail_rows) + 1) // 2
    parts = [detail_rows[:half], detail_rows[half:]]
    for index, part in enumerate(parts, start=1):
        table_y = 74
        table_end = table_y + sum(row[-1] for row in part)
        notes = footnotes if index == len(parts) else []
        page_height = table_end + sum(13 * len(lines) + 4 for lines in notes) + 46
        fig = plt.figure(figsize=(PAGE_WIDTH / 72, page_height / 72), dpi=120, facecolor="white")
        ax = fig.add_axes([0, 0, 1, 1], xlim=(0, PAGE_WIDTH), ylim=(page_height, 0))
        ax.axis("off")

        def label(x, y, text, size, color=INK, weight="normal", align="left"):
            ax.text(x, y, text, ha=align, va="center", fontsize=size, color=color, fontweight=weight)

        def rule(y, x0=margin, x1=right, color=RULE):
            ax.plot([x0, x1], [y, y], color=color, lw=.65, solid_capstyle="butt")

        title = f"실행한 모델 {len(execution)}종의 적용 범위와 CPU 시간 ({index}/{len(parts)})"
        label(margin, 20, title, 15, TEAL, "bold")
        label(margin, 61, "모델 · 실행 환경", 10.6, MUTED, "bold")
        label(role_x, 61, "맡은 역할과 적용 대상", 10.6, MUTED, "bold")
        label(time_x, 61, "경과 시간", 10.6, MUTED, "bold", "right")
        rule(table_y)
        y = table_y
        for key, name, hardware, role, scope, height in part:
            row = execution[key]
            for j, line in enumerate(name):
                label(margin, y + 12 + j * 13, line, 11.1, weight="bold")
            for j, line in enumerate(hardware):
                label(margin, y + 13 + 13 * len(name) + j * 12, line, 9.4, MUTED)
            for j, line in enumerate(role):
                label(role_x, y + 12 + j * 13, line, 11)
            for j, line in enumerate(scope):
                label(role_x, y + 12 + (len(role) + j) * 13, line, 10.2, MUTED)
            label(time_x, y + 12, duration(row["elapsed_s"], "추정" in row["elapsed_scope_ko"]), 11, align="right")
            y += height
            rule(y)
        y += 13
        for lines in notes:
            for line in lines:
                label(margin, y, line, 10.2, MUTED)
                y += 13
            y += 4
        if notes:
            label(margin, y + 3, "수치 및 실행 근거   performance.csv · execution.csv", 9.4, MUTED)
        stem = HERE / f"model_selection_{index}"
        fig.savefig(stem.with_suffix(".pdf"), metadata={"Title": title, "CreationDate": None, "ModDate": None})
        fig.savefig(stem.with_suffix(".png"), dpi=300)
        plt.close(fig)

    draw_unused(skipped_rows, family, margin, right, role_x)


def draw_unused(skipped_rows, family, margin, right, role_x):
    """쓰지 않기로 한 모델을 별도 한 장으로 그린다."""
    head = 104
    table_y = head + 26
    page_height = table_y + sum(row[-1] for row in skipped_rows) + 30
    fig = plt.figure(figsize=(PAGE_WIDTH / 72, page_height / 72), dpi=120, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, PAGE_WIDTH), ylim=(page_height, 0))
    ax.axis("off")

    def label(x, y, text, size, color=INK, weight="normal", align="left"):
        ax.text(x, y, text, ha=align, va="center", fontsize=size, color=color, fontweight=weight)

    def rule(y, x0=margin, x1=right, color=RULE):
        ax.plot([x0, x1], [y, y], color=color, lw=.65, solid_capstyle="butt")

    title = f"쓰지 않기로 한 모델 {len(skipped_rows)}종과 그 근거"
    label(margin, 20, title, 16.5, weight="bold")
    label(margin, 44, "계산 자원과 사전 판정 기준에 따라 적용하지 않았고, 판단 근거를 함께 남겼다.", 10.8, MUTED)
    rule(60)
    label(margin, head, "모델 · 종류", 10.6, MUTED, "bold")
    label(role_x, head, "판정과 근거", 10.6, MUTED, "bold")
    rule(table_y)
    y = table_y
    for row, name, kind, reason, height in skipped_rows:
        for j, line in enumerate(name):
            label(margin, y + 12 + j * 13, line, 11.1, weight="bold")
        for j, line in enumerate(kind):
            label(margin, y + 13 + 13 * len(name) + j * 12, line, 9.4, MUTED)
        label(role_x, y + 12, row["status_ko"], 11, TEAL, "bold")
        for j, line in enumerate(reason):
            label(role_x, y + 29 + j * 13, line, 10.2, MUTED)
        y += height
        rule(y)
    label(margin, y + 16, "판정 근거   unused.csv · week3_docking/feasibility/decision.json", 9.4, MUTED)
    fig.savefig(HERE / "model_unused.pdf", metadata={"Title": title, "CreationDate": None, "ModDate": None})
    fig.savefig(HERE / "model_unused.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    draw()

