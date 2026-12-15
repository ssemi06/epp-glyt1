"""Draw the two model decision figures used in the course report."""

import csv
import json
from statistics import median

from figure import EVALUATION, EXECUTION, HERE, INK, MUTED, PAGE_WIDTH, RULE, TEAL, korean_font, rows_by_model
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


def canvas(height):
    fig = plt.figure(figsize=(PAGE_WIDTH / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, PAGE_WIDTH), ylim=(height, 0))
    ax.axis("off")
    return fig, ax


def label(ax, x, y, value, size=10.2, color=INK, weight="normal"):
    ax.text(x, y, value, fontsize=size, color=color, fontweight=weight, va="center")


def rule(ax, y):
    ax.plot([8, PAGE_WIDTH - 8], [y, y], lw=0.65, color=RULE, solid_capstyle="butt")


def save(fig, name, title):
    fig.savefig(HERE / f"{name}.png", dpi=300)
    fig.savefig(HERE / f"{name}.pdf", metadata={"Title": title, "CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_performance():
    data = rows_by_model("performance.csv", EVALUATION)
    rf = data["RandomForest"]
    title = "활성 예측 오차는 평가 자료에 따라 달랐다"
    fig, ax = canvas(184)
    label(ax, 8, 14, title, 15, weight="bold")
    label(ax, 8, 35, "평균절대오차(MAE) · pIC$_{50}$ 단위 · 짧은 막대일수록 실측에 가까움", 10.4, MUTED)
    columns = [
        ("골격 검증", f"{rf['validation_n']}개 분자", "validation_mae"),
        ("골격 시험", f"{rf['test_n']}개 분자", "test_mae"),
        ("문헌 교차검증", f"{rf['documents_n']}편 · {rf['document_molecules_n']}개 분자", "document_pooled_mae"),
    ]
    rows = [("RandomForest", "RF", TEAL), ("Chemprop", "Chemprop", "#315E8C"),
            ("TrainMedian", "학습 중앙값", "#6B7883")]
    for i, (_, model_label, color) in enumerate(rows):
        label(ax, 8, 91 + 20 * i, model_label, 11, color, "bold")
    # Each bar starts at zero and uses the same MAE-to-length scale in all three splits.
    for j, (heading, sample, metric) in enumerate(columns):
        x = 100 + 125 * j
        label(ax, x, 57, heading, 11.4, weight="bold")
        label(ax, x, 73, sample, 9.6, MUTED)
        for i, (key, _, color) in enumerate(rows):
            y = 91 + 20 * i
            error = float(data[key][metric])
            width = error * 47
            ax.add_patch(Rectangle((x, y - 3.4), width, 6.8, linewidth=0, color=color))
            label(ax, x + width + 4, y, f"{error:.3f}", 10.1)
    rule(ax, 146)
    with (HERE.parent / "model_comparison/paired_mae.csv").open(encoding="utf-8-sig", newline="") as stream:
        paired, = [row for row in csv.DictReader(stream) if row["split"] == "validation" and row["model"] == "Chemprop"
                   and row["reference"] == "RandomForest"]
    label(ax, 8, 157, f"검증 MAE 차이(Chemprop - RF) {float(paired['delta_mae']):+.3f} · "
          f"골격 {paired['scaffolds']}개 재표집 95% 구간 [{float(paired['ci_low']):+.3f}, {float(paired['ci_high']):+.3f}]", 10.3)
    label(ax, 8, 174, "문헌 교차검증은 문헌을 한 편씩 제외해 예측하고 모든 분자의 절대오차를 평균했다.", 10, MUTED)
    save(fig, "model_selection", title)


def draw_resources():
    data = rows_by_model("execution.csv", EXECUTION)
    rows_by_model("unused.csv", ("Uni-Mol", "Boltz", "AlphaFold3", "DiffDock", "GNINA 기본 CNN 앙상블", "GPU 가속"))
    root = HERE.parent
    feasibility = json.loads((root / "week3_docking/feasibility/decision.json").read_text(encoding="utf-8"))
    docking = json.loads((root / "docking_8wfj/summary.json").read_text(encoding="utf-8"))
    with (root / "parallel_benchmark/runs.csv").open(encoding="utf-8-sig", newline="") as stream:
        timing = list(csv.DictReader(stream))
    elapsed = {w: median(float(row["elapsed_seconds"]) for row in timing if row["workers"] == w) for w in ("1", "2")}
    n_replay, = {int(row["input_ids"]) for row in timing}
    rf, cp = data["RandomForest"], data["Chemprop"]
    qualified = data["ADMET-AI"]["scope_ko"].split(" + ")[0]
    estimates = " / ".join(f"{float(item['elapsed_s']) / 3600:.2f}" for item in (rf, cp))
    if rf["sample_rows"] != cp["sample_rows"] or rf["scope_ko"] != cp["scope_ko"]:
        raise ValueError("RF and Chemprop CPU projections did not use corresponding inputs.")

    def seconds(model):
        return f"{float(data[model]['elapsed_s']):.0f}초"

    extra_models = ("ChemBERTa-2", "AttentiveFP", "LightGBM")
    train_times = " / ".join(f"{float(data[key]['elapsed_s']):.0f}" for key in extra_models)
    gnina_minutes, gnina_seconds = divmod(round(float(data["GNINA"]["elapsed_s"])), 60)
    selectivity_seconds = sum(float(data[key]["elapsed_s"]) for key
                              in ("GlyT2 단일작업 (RandomForest)", "Chemprop 다중작업 (GlyT1+GlyT2)"))
    rows = [
        ("전수 활성", "RF · Chemprop", rf["scope_ko"], f"{estimates}시간", "전수 CPU 추정"),
        ("활성 대조", " · ".join(extra_models), qualified, f"{train_times}초", "각 모델 학습 1회"),
        ("선택성", "GlyT2 단일 RF · GlyT1/2 다중 Chemprop", qualified,
         f"{selectivity_seconds:.0f}초", "두 모델 학습·적용 경과"),
        ("약물성·독성", "ADMET-AI", data["ADMET-AI"]["scope_ko"], seconds("ADMET-AI"), "일괄 예측"),
        ("구조 생성", "REINVENT4 Mol2Mol", data["REINVENT4"]["scope_ko"], seconds("REINVENT4"), "분자 생성"),
        ("합성 접근성", "SCScore · RAscore", data["SCScore · RAscore"]["scope_ko"].split(" · ")[-1],
         seconds("SCScore · RAscore"), "SAscore 포함"),
        ("도킹 검증", "GNINA 단일 CNN", f"8WFJ 대조군 {docking['control_docked']}개",
         f"{gnina_minutes}분 {gnina_seconds}초", "가상머신 병렬 경과"),
        ("엔진 비교", "AutoDock Vina", data["AutoDock Vina"]["scope_ko"].split(" (")[0], seconds("AutoDock Vina"),
         "5건 병렬 경과"),
    ]
    title = "계산 자원과 대조군 검증에 따라 정한 모델 적용 범위"
    fig, ax = canvas(461)
    label(ax, 8, 14, title, 14.4, weight="bold")
    for x, heading in [(8, "목적"), (89, "모델과 적용 대상"), (365, "소요 시간 · 범위")]:
        label(ax, x, 40, heading, 10.3, TEAL, "bold")
    rule(ax, 50)
    for idx, (role, model, scope, time, context) in enumerate(rows):
        top = 50 + 31 * idx
        label(ax, 8, top + 10.5, role, 10.4, weight="bold")
        label(ax, 89, top + 10.5, model, 10.5, weight="bold")
        label(ax, 89, top + 23.5, scope, 9.8, MUTED)
        label(ax, 365, top + 10.5, time, 10.5)
        label(ax, 365, top + 23.5, context, 9.6, MUTED)
        rule(ax, top + 31)
    label(ax, 8, 313, f"전수 CPU는 {int(rf['sample_rows']):,}개 표본에서 추정했다. RF 시간에는 구조 처리도 포함된다.", 10)
    label(ax, 8, 329, f"RF {n_replay:,}개 별도 실측에서 1·2개 프로세스의 경과시간 중앙값은 각각 "
          f"{elapsed['1']:.2f}초와 {elapsed['2']:.2f}초였다.", 10)
    label(ax, 8, 354, "실행 범위를 줄인 근거", 12, TEAL, "bold")
    rule(ax, 365)
    decisions = [
        ("Uni-Mol", "전수 3차원 좌표 생성 비용을 고려해 2차원 활성 모델을 사용했다."),
        ("Boltz · AlphaFold3", "GPU 제약을 고려해 사람 GlyT1의 실험 구조 8WFJ·9J8D를 사용했다."),
        ("GNINA 앙상블·CUDA", f"Intel Arc에서 CPU로 실행했다. 메모리 부족 {feasibility['unscored_non_swap_attempts_ended_by_guest_137']}건으로 단일 CNN을 택했다."),
        ("DiffDock", f"8WFJ 대조군 AUROC {docking['auc']:.2f}가 기준 {docking['minimum_control_auc']:.2f}에 못 미쳐 추가 도킹을 보류했다."),
    ]
    for i, (name, reason) in enumerate(decisions):
        y = 379 + 21 * i
        label(ax, 8, y, name, 10, weight="bold")
        label(ax, 142, y, reason, 9.9)
    save(fig, "model_resources", title)


if __name__ == "__main__":
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "pdf.fonttype": 42})
    draw_performance()
    draw_resources()
