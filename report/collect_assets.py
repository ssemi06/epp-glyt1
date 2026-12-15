"""보고서의 그림·표 복사본과 두 열짜리 인쇄용 모델 그림을 생성하거나 검증한다."""

import argparse
import os
import sys
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile


REPORT = Path(__file__).resolve().parent
EXPERIMENT = REPORT.parent / "experiment"

# 두 경로는 각각 experiment/와 report/를 기준으로 한다.
ASSETS = (
    ("model_selection_summary/model_selection_1.pdf", "그림/02a_실행한_모델_1.pdf"),
    ("model_selection_summary/model_selection_1.png", "그림/02a_실행한_모델_1.png"),
    ("model_selection_summary/model_selection_2.pdf", "그림/02a_실행한_모델_2.pdf"),
    ("model_selection_summary/model_selection_2.png", "그림/02a_실행한_모델_2.png"),
    ("scaffold_quota/screening_funnel.pdf", "그림/03_ChEMBL_전수_선별.pdf"),
    ("scaffold_quota/screening_funnel.png", "그림/03_ChEMBL_전수_선별.png"),
    ("gate_justification/gate_justification.pdf", "그림/03b_기준별_제거량과_근거.pdf"),
    ("gate_justification/gate_justification.png", "그림/03b_기준별_제거량과_근거.png"),
    ("selection_audit/screening_docking_path.png", "그림/03c_선별과_도킹표본.png"),
    ("external_libraries/library_comparison.png", "그림/04_외부_라이브러리_비교.png"),
    ("selection_audit/admet_finalists.pdf", "그림/05_ADMET_최종_후보.pdf"),
    ("selection_audit/admet_finalists.png", "그림/05_ADMET_최종_후보.png"),
    ("candidate_comparison/comparison.pdf", "그림/05_세_후보_구조와_검증_순서.pdf"),
    ("candidate_comparison/comparison.png", "그림/05_세_후보_구조와_검증_순서.png"),
    ("scaffold_quota/scaffold_structures.pdf", "그림/05_후보별_Murcko_골격.pdf"),
    ("scaffold_quota/scaffold_structures.png", "그림/05_후보별_Murcko_골격.png"),
    ("glyt2_selectivity/selectivity.png", "그림/06_GlyT1_GlyT2_선택성.png"),
    ("model_selection_summary/model_unused.pdf", "그림/02b_쓰지_않은_모델.pdf"),
    ("model_selection_summary/model_unused.png", "그림/02b_쓰지_않은_모델.png"),
    ("model_selection_summary/unused.csv", "표/02b_쓰지_않은_모델.csv"),
    ("model_selection_summary/performance.csv", "표/02_모델별_오차.csv"),
    ("model_selection_summary/execution.csv", "표/02_단계별_실행_기록.csv"),
    ("scaffold_quota/screening_funnel.csv", "표/03_ChEMBL_단계별_선별.csv"),
    ("gate_justification/sequential_stages.csv", "표/03_기준별_단계_제거량.csv"),
    ("gate_justification/gate_unique_contribution.csv", "표/03_기준별_고유_기여.csv"),
    ("gate_justification/heldout_similarity_error.csv", "표/08_보류_유사도별_오차.csv"),
    ("generative/novelty_by_stage.csv", "표/04_생성_구조와_골격_대조.csv"),
    ("external_libraries/added_coverage.csv", "표/04_외부_라이브러리_추가_범위.csv"),
    ("candidate_comparison/candidates.csv", "표/05_세_후보_비교.csv"),
    ("selection_audit/admet_finalists.csv", "표/05_ADMET_최종_후보.csv"),
    ("selection_audit/priority_sensitivity.csv", "표/05_첫_후보_순위_민감도.csv"),
    ("selection_audit/finalist_rank_comparison.png", "그림/05_전수_후보순위.png"),
    ("selection_audit/whole_library_model_comparison/comparison.csv", "표/05_전수_후보순위.csv"),
    ("selection_audit/whole_library_model_comparison/paired_uptake/same_assay_pairs.csv", "표/05_동일실험_측정쌍.csv"),
    ("glyt2_selectivity/representatives.csv", "표/06_세_후보_선택성.csv"),
    ("docking_engine_comparison/comparisons.csv", "표/06_도킹_대조군_검증.csv"),
    ("docking_8wfj_disagreement/background_rate.csv", "표/07_8WFJ_기하_배경통과율.csv"),
    ("recovery_by_distance/recovery_by_distance.pdf", "그림/08_거리별_회수율.pdf"),
    ("recovery_by_distance/recovery_by_distance.png", "그림/08_거리별_회수율.png"),
    ("recovery_by_distance/recovery_by_distance.csv", "표/08_거리별_회수율.csv"),
    ("retrospective_enrichment/enrichment.png", "그림/08b_알려진_활성_회수.png"),
    ("y_randomization/y_randomization.pdf", "그림/08c_라벨_섞기_검정.pdf"),
    ("y_randomization/y_randomization.png", "그림/08c_라벨_섞기_검정.png"),
    ("y_randomization/null_comparison.csv", "표/08_라벨_섞기_대조.csv"),
    ("learning_curve/learning_curve.pdf", "그림/08d_학습_곡선.pdf"),
    ("learning_curve/learning_curve.png", "그림/08d_학습_곡선.png"),
    ("learning_curve/curve_summary.csv", "표/08_학습_곡선.csv"),
    ("substructure_attribution/substructure_attribution.pdf", "그림/08e_부분구조_기여.pdf"),
    ("substructure_attribution/substructure_attribution.png", "그림/08e_부분구조_기여.png"),
    ("substructure_attribution/attribution.csv", "표/08_부분구조_기여.csv"),
    ("substructure_attribution/coverage.csv", "표/08_분자별_읽히는_비트.csv"),
    ("chemprop_replication/chemprop_replication.pdf", "그림/08f_Chemprop_복제.pdf"),
    ("chemprop_replication/chemprop_replication.png", "그림/08f_Chemprop_복제.png"),
    ("chemprop_replication/null_comparison.csv", "표/08_Chemprop_귀무대조.csv"),
    ("chemprop_replication/curve_summary.csv", "표/08_Chemprop_학습곡선.csv"),
    ("conformal_uncertainty/current_candidate_intervals.json", "표/08_적합_예측구간.json"),
    ("adr_profile/bitopertin_gate_check.csv", "표/08_기준을_비토퍼틴에.csv"),
    ("brain_exposure/brain_exposure.pdf", "그림/09_뇌_노출.pdf"),
    ("brain_exposure/brain_exposure.png", "그림/09_뇌_노출.png"),
    ("adr_profile/adr_profile.pdf", "그림/09b_이상반응_프로파일.pdf"),
    ("adr_profile/adr_profile.png", "그림/09b_이상반응_프로파일.png"),
    ("adr_profile/endpoint_comparison.csv", "표/09_항목별_비토퍼틴_대조.csv"),
    ("heme_pathway/heme_pathway.pdf", "그림/09c_헴_경로_오프타깃.pdf"),
    ("heme_pathway/heme_pathway.png", "그림/09c_헴_경로_오프타깃.png"),
    ("lead_optimization/lead_optimization.pdf", "그림/10_말초제한_목적설계.pdf"),
    ("lead_optimization/lead_optimization.png", "그림/10_말초제한_목적설계.png"),
    ("lead_optimization/funnel_ab.csv", "표/10_트랙별_단계_생존.csv"),
    ("lead_optimization/pareto_front.csv", "표/10_완화풀_파레토.csv"),
    ("lead_optimization/docking_8wfj_check.csv", "표/10_8WFJ_포켓_기하.csv"),
)

PRINT_ASSET = None  # 그림이 전폭 한 단으로 들어가므로 2단 인쇄본을 만들지 않는다
# 검산된 입력과 출력이 함께 있으면 Pillow 없이도 인쇄본을 확인할 수 있다.
MODEL_PNG_HASH = "ddefec5839c5ed344cdc2431e928f249223dd94dd915cba43ed2638d3d2fd02d"
PRINT_PNG_HASH = "949bfb8062650e0f16eef6764de744d9d5dcd48947d350679aca5b7be2d45544"


def model_print_png(contents):
    from PIL import Image

    # 표 행 사이의 구분선 중 세로 중앙에 가장 가까운 곳에서 나눠 오른쪽에 이어 붙인다.
    gutter = 40
    with Image.open(BytesIO(contents)) as src:
        if src.mode != "RGBA" or src.size[0] != 2000:
            raise ValueError("모델 원본 그림의 폭 또는 형식이 바뀌었습니다. 인쇄용 열 분할을 확인하세요.")
        width, height = src.size

        def is_split(y):
            """y 바로 위가 전폭 구분선이고 그 아래 열 줄이 비어 있으면 자를 수 있다."""
            if not 200 < y < height - 200:
                return False
            rule = src.crop((50, y - 3, width - 50, y - 2)).convert("RGB")
            below = src.crop((0, y - 1, width, y + 10)).convert("RGB")
            return (all(low == high < 250 for low, high in rule.getextrema())
                    and below.getextrema() == ((255, 255),) * 3)

        middle = height // 2
        split_y = next((middle + d * s for d in range(height // 2) for s in (1, -1)
                        if is_split(middle + d * s)), None)
        if split_y is None:
            raise ValueError("모델 원본 그림에서 2단으로 나눌 표 구분선을 찾지 못했습니다.")
        image = Image.new("RGBA", (width * 2 + gutter, max(split_y, height - split_y)), "white")
        image.paste(src.crop((0, 0, width, split_y)), (0, 0))
        image.paste(src.crop((0, split_y, width, height)), (width + gutter, 0))
        output = BytesIO()
        image.save(output, format="PNG", dpi=(300, 300))
        return output.getvalue()


def write_copy(destination, contents):
    destination.parent.mkdir(exist_ok=True)
    temporary = NamedTemporaryFile(dir=destination.parent, delete=False)
    try:
        with temporary:
            temporary.write(contents)
        os.replace(temporary.name, destination)
    finally:
        Path(temporary.name).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="복사본과 원본의 내용을 비교한다")
    args = parser.parse_args()

    stale = []
    try:
        for source_name, copy_name in (*ASSETS, *([PRINT_ASSET] if PRINT_ASSET else ())):
            contents = (EXPERIMENT / source_name).read_bytes()
            destination = REPORT / copy_name
            current = destination.read_bytes() if destination.is_file() else None
            if PRINT_ASSET and copy_name == PRINT_ASSET[1]:
                if (current is not None and sha256(contents).hexdigest() == MODEL_PNG_HASH
                        and sha256(current).hexdigest() == PRINT_PNG_HASH):
                    continue
                contents = model_print_png(contents)
            if current == contents:
                continue
            stale.append(copy_name)
            if not args.check:
                write_copy(destination, contents)
    except (OSError, ValueError, ImportError) as error:
        print(error, file=sys.stderr)
        return 1

    if args.check and stale:
        for name in stale:
            print(f"원본과 다르거나 복사본이 없습니다: {name}", file=sys.stderr)
        return 1
    print_copy = "와 인쇄용 그림 1개" if PRINT_ASSET else ""
    print(f"원본 복사본 {len(ASSETS)}개{print_copy} 확인, {len(stale)}개 갱신")
    return 0


if __name__ == "__main__":
    sys.exit(main())
