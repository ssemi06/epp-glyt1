"""Recalculate the report's model comparison using archived predictions and run records."""
import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
MODELS = ["TrainMedian", "RandomForest", "Chemprop"]


def record(relative):
    return json.loads((EXP / relative).read_text(encoding="utf-8"))


def table(relative, index=None):
    return pd.read_csv(EXP / relative, index_col=index)


def performance():
    splits = table("model_results/splits.csv", "molecule_id")
    held = table("model_results/predictions.csv", "molecule_id")
    doc = table("feedback/document_predictions.csv", "molecule_id")
    folds = table("feedback/document_metrics.csv", "document_id")
    curated = table("data/curated.csv", "molecule_id")
    metrics = table("model_results/metrics.csv", ["model", "split"])
    selection = record("model_results/selection.json")
    summary = record("feedback/document_summary.json")

    if splits.groupby("scaffold").split.nunique().max() != 1:
        raise ValueError("A primary scaffold occurs in multiple splits")
    split_n = splits.split.value_counts()
    for data, mask in [(held, splits.split.ne("train")), (doc, splits.split.ne("test"))]:
        baseline = splits.loc[mask].sort_index()
        pd.testing.assert_frame_equal(data[["split", "pIC50", "scaffold"]].sort_index(),
                                      baseline[["split", "pIC50", "scaffold"]])
        if not data.index.is_unique or not np.isfinite(data[MODELS]).all().all():
            raise ValueError("Nonunique IDs or nonfinite predictions")
    pd.testing.assert_series_equal(doc.document_id, curated.loc[doc.index, "document_id"])
    np.testing.assert_allclose(held.TrainMedian, splits.loc[splits.split.eq("train"), "pIC50"].median())
    pd.testing.assert_series_equal(doc.groupby("document_id").size().sort_index(),
                                   folds.molecules.sort_index(), check_names=False)
    if len(doc) != summary["evaluated_molecules"] or len(folds) != summary["evaluated_documents"]:
        raise ValueError("Document sample does not match the recorded evaluation")

    rows = []
    for model in MODELS:
        holdout_mae = held[model].sub(held.pIC50).abs().groupby(held.split).mean()
        absolute_errors = doc[model].sub(doc.pIC50).abs()
        per_document = absolute_errors.groupby(doc.document_id).mean()
        macro = per_document.mean()
        pooled = absolute_errors.mean()
        np.testing.assert_allclose(per_document, folds.loc[per_document.index, model + "_MAE"])
        np.testing.assert_allclose([pooled, macro],
                                   [summary["models"][model]["molecule_weighted_MAE"],
                                    summary["models"][model]["equal_document_weighted_MAE"]])
        np.testing.assert_allclose(holdout_mae, metrics.loc[model].loc[holdout_mae.index, "MAE"])
        rows.append({"model": model, "train_n": split_n["train"], "validation_n": split_n["validation"],
                     "test_n": split_n["test"], "documents_n": len(per_document),
                     "document_molecules_n": len(doc), "validation_mae": holdout_mae["validation"],
                     "test_mae": holdout_mae["test"], "document_macro_mae": macro, "document_pooled_mae": pooled,
                     "selected_for_ranking": model == selection["selected_model"]})
    result = pd.DataFrame(rows)
    # The baseline is a comparator. The frozen choice is the lower validation MAE of the two fitted models.
    validation = result.set_index("model").loc[["RandomForest", "Chemprop"], "validation_mae"]
    if validation.idxmin() != selection["selected_model"]:
        raise ValueError("Validation predictions disagree with the frozen ranking choice")
    return result


def execution():
    full = "full_library/"
    rf_source = full + "results/score_manifest.json"
    cp_source = full + "chemprop_results/chemprop_manifest.json"
    coverage_source = full + "selection/model_coverage.json"
    cpu_source = "feedback/cpu_benchmark.json"
    admet_source = "admet_full/predict_manifest.json"
    gnina_source = "docking_8wfj/gnina_runs.json"
    vina_source = "docking_engine_comparison/engine_manifest.json"
    generate_source = "generative/generation.json"

    rf, cp = record(rf_source), record(cp_source)
    coverage, cpu = record(coverage_source), record(cpu_source)
    scored = coverage["both_scored_ids"]
    structure_count = coverage["represented_in_structure_archive"]
    if rf["source_rows"] != structure_count or cp["rows"] != structure_count:
        raise ValueError("Library input counts differ")
    for manifest in (rf, cp):
        if manifest["status_counts"]["scored"] != scored or sum(s["rows"] for s in manifest["shards"]) != structure_count:
            raise ValueError("Manifest or shard row counts differ from the original screening coverage")
    for a, b in zip(rf["shards"], cp["shards"], strict=True):
        if a["sha256"] != b["signature"]["source_sha256"] or a["rows"] != b["rows"]:
            raise ValueError("RF and Chemprop manifests do not identify the same input rows")
    samples = cpu["sampled_shards"]
    sample_n = sum(s["sample_rows"] for s in samples)
    cpu_seconds = {name: sum(s[name]["cpu_s"] for s in samples) for name in ("rf_and_structure", "chemprop")}
    admet = record(admet_source)
    endpoints = admet["classification_endpoints"] + admet["regression_endpoints"]
    if admet["rows"] != admet["qualified"] + admet["bitopertin"] or admet["predicted_values"] != admet["rows"] * endpoints:
        raise ValueError("ADMET output shape differs from the processed rows and endpoints")
    gnina, gate = record(gnina_source), record("docking_8wfj/summary.json")
    jobs = gnina["jobs"]
    if len(jobs) != gate["control_docked"] or not all(j["exit_code"] == 0 for j in jobs):
        raise ValueError("GNINA control records differ from the completed jobs")
    starts = [datetime.fromisoformat(j["guest_start_utc"]) for j in jobs]
    finishes = [datetime.fromisoformat(j["guest_finish_utc"]) for j in jobs]
    guest_elapsed = (max(finishes) - min(starts)).total_seconds()
    cpus_per_ligand, = {j["settings"][j["settings"].index("--cpu") + 1] for j in jobs}
    vina = record(vina_source)
    v_summary = record("docking_engine_comparison/summary.json")
    expected = {j["id"] for j in jobs} | {v_summary["native_id"]}
    if {j["id"] for j in vina["jobs"]} != expected or not all(j["exit_code"] == 0 for j in vina["jobs"]):
        raise ValueError("Vina reference ligand or four controls differ from the completed panel")
    generation = record(generate_source)
    generated = table("generative/flow.csv", "stage")
    if generation["num_draws"] != generated.loc["sampled", "count"]:
        raise ValueError("Generated draw count differs from the selection flow")

    projected = cpu["full_estimated_cpu_s"]
    if cpu["historical_cpu_recorded"]:
        raise ValueError("Full-run CPU is now instrumented; the projected columns must be replaced")

    b2, b3 = record("model_comparison/b2/manifest.json"), record("model_comparison/b3/manifest.json")
    b6 = record("model_comparison/b6/model_manifest.json")
    b6_eval = record("model_comparison/b6/evaluation_manifest.json")
    sa = record("synthetic_accessibility/score_manifest.json")
    gl2, gl2_multi = record("glyt2_selectivity/single_summary.json"), record("glyt2_selectivity/multitask_summary.json")
    gl2_time = record("glyt2_selectivity/single_runtime.json")
    gl2_multi_time = record("glyt2_selectivity/multitask_runtime.json")
    if b2["model"] != "ChemBERTa-2" or b3["model"] != "AttentiveFP":
        raise ValueError("Auxiliary model manifests do not identify the expected architectures")
    if gl2["qualified_molecules"] != admet["qualified"]:
        raise ValueError("GlyT2 scoring covered a different qualified set than ADMET")

    scope = f"ChEMBL {scored:,}개 ID"
    qualified_scope = f"통과 모분자 {admet['qualified']:,}개"
    rows = [
        ("RandomForest", "후보 순위 결정", scope, f"CPU 작업 프로세스 {rf['workers']}개",
         projected["rf_and_structure"], "표본 실측 행당 CPU × 전체 행 수의 추정값 · 전수 경과시간은 미계측",
         sample_n, cpu_seconds["rf_and_structure"], f"{rf_source}|{coverage_source}|{cpu_source}"),
        ("Chemprop", "두 번째 GlyT1 활성 예측", scope, "CPU D-MPNN",
         projected["chemprop"], "표본 실측 행당 CPU × 전체 행 수의 추정값 · 전수 경과시간은 미계측",
         sample_n, cpu_seconds["chemprop"], f"{cp_source}|{coverage_source}|{cpu_source}"),
        ("ADMET-AI", "약물성·독성 비교", f"통과 모분자 {admet['qualified']:,}개 + 비토퍼틴 · {endpoints}개 항목",
         f"CPU {admet['torch_threads']}스레드", admet["elapsed_s"], "후보와 기준물질의 ADMET 일괄 예측",
         None, None, admet_source),
        ("GNINA", "실측 강·약 대조군 판별", f"8WFJ 대조군 {len(jobs)}개 · 후보 {gate['candidate_docked']}개 (F-1)",
         f"QEMU 가상머신 · 리간드당 CPU {cpus_per_ligand}개", guest_elapsed, "가상머신 시각의 대조군 병렬 구간 · 지연 포함",
         None, None, f"{gnina_source}|docking_8wfj/summary.json"),
        ("AutoDock Vina", "도킹 엔진 간 순위 비교", f"8WFJ 기준 리간드 1개 + 대조군 {v_summary['control_count']}개 (F-2)",
         f"Windows · 리간드당 CPU {vina['parameters']['cpu']}개", vina["elapsed_seconds"],
         f"{len(vina['jobs'])}건 병렬 실행 구간",
         None, None, f"{vina_source}|docking_engine_comparison/summary.json"),
        ("REINVENT4", "선발 구조 주변 후보 생성", f"{generation['num_draws']:,}회 생성 · 고유 연결성 "
         f"{generated.loc['unique_connectivities_scored', 'count']:,}개", f"CPU {generation['cpu_threads']}스레드",
         generation["sampling_wall_seconds"], "Mol2Mol 생성 단계", None, None, f"{generate_source}|generative/flow.csv"),
        ("ChemBERTa-2", "사전학습 SMILES Transformer로 활성 예측 비교",
         f"원래 골격 분할 305개 학습·평가 · {qualified_scope}와 외부 특허 49개 적용",
         "CPU 미세조정", b2["elapsed_seconds"], "배포 토크나이저 미세조정 1회",
         None, None, "model_comparison/b2/manifest.json"),
        ("AttentiveFP", "그래프 attention 모델로 활성 예측 비교",
         f"원래 골격 분할 305개 학습·평가 · {qualified_scope} 적용",
         "CPU PyTorch Geometric", b3["elapsed_seconds"], "학습 1회",
         None, None, "model_comparison/b3/manifest.json"),
        ("LightGBM", "RDKit 기술자 기반 활성 예측 비교",
         f"기술자 {b6['retained_descriptors']}개 · 원래 분할과 {qualified_scope}, 특허 49개 적용",
         "CPU 그래디언트 부스팅", b6["elapsed_seconds"], "모델 적합 1회",
         None, None, "model_comparison/b6/model_manifest.json|model_comparison/b6/evaluation_manifest.json"),
        ("SCScore · RAscore", "합성 접근성 평가",
         f"ChEMBL·생성물·외부 라이브러리 {sa['membership_rows']:,}행 · 고유 구조 {sa['distinct_isomeric_smiles']:,}개",
         f"CPU · RDKit {sa['rdkit_version']}", sa["elapsed_seconds"], "두 신경망과 SAscore 일괄 채점",
         None, None, "synthetic_accessibility/score_manifest.json"),
        ("Chemprop 다중작업 (GlyT1+GlyT2)", "두 표적 동시 학습으로 선택성 예측",
         f"학습 그래프 {gl2_multi['training_graphs']}개 (GlyT1 {gl2_multi['glyt1_training_labels']} · "
         f"GlyT2 {gl2_multi['glyt2_training_labels']}) · {qualified_scope} 적용",
         "CPU D-MPNN", gl2_multi_time["total_elapsed_seconds"],
         "학습·보류 비교·전수 적용의 실측 경과시간 합",
         None, None, "glyt2_selectivity/multitask_summary.json"),
        (f"GlyT2 단일작업 ({gl2['selected_model']})", "두 번째 표적의 억제 예측",
         f"사람 GlyT2 흡수 IC50 구조로 학습 · {qualified_scope} 적용",
         f"CPU · torch 스레드 {gl2['torch_threads']}개", gl2_time["total_elapsed_seconds"],
         "학습과 전수 적용의 실측 경과시간 합",
         None, None, "glyt2_selectivity/single_summary.json"),
    ]
    fields = ["model", "role_ko", "scope_ko", "resource_ko", "elapsed_s", "elapsed_scope_ko",
              "sample_rows", "sample_process_cpu_s", "source_paths"]
    result = pd.DataFrame(rows, columns=fields)
    result["sample_rows"] = result["sample_rows"].astype("Int64")
    result["sample_scope_ko"] = result.model.map({
        "RandomForest": "표본 재실행 · 구조 처리 및 주석, RF 예측, 체크포인트 쓰기",
        "Chemprop": "동일 표본 재실행 · Chemprop 예측 및 체크포인트 쓰기",
    })
    return result


def unused():
    """계산자원 제약 때문에 쓰지 않기로 한 모델과 그 근거."""
    feas = record("week3_docking/feasibility/decision.json")
    rows = [
        ("Uni-Mol", "3D 사전학습 분자 표현", "기획 단계에서만 검토",
         "CPU 전용 환경에서 3D 좌표 생성과 추론 비용이 전수 점수화 예산을 넘었다. 활성 예측은 RF·Chemprop·ChemBERTa-2·AttentiveFP·LightGBM 다섯 개로 대신했다.", ""),
        ("Boltz", "공동접힘 구조 예측", "기획 단계에서만 검토",
         "GPU가 없는 환경에서 복합체 구조 예측은 리간드당 비용이 도킹보다 크다. 실험 공결정 구조 8WFJ·9J8D를 직접 사용했다.", ""),
        ("AlphaFold3", "복합체 구조 예측", "기획 단계에서만 검토",
         "공개 가중치 사용 조건과 GPU 요구가 수업 환경에 맞지 않았다. 표적 구조는 PDB 실험 구조로 확보했다.", ""),
        ("DiffDock", "확산모델 도킹", "실행하지 않음",
         "GNINA 대조군 검증이 사전 기준(AUROC 0.75, 짝별 2/2)에 미달해 도킹 단계 자체를 후보 선별 축에서 제외했다. 같은 수용체에서 다른 도킹 모델을 추가해도 판정 기준을 통과할 근거가 없었다.", ""),
        ("GNINA 기본 CNN 앙상블", "CNN 재채점 기본 설정(모델 5개)", "메모리 부족으로 교체",
         f"기본 설정으로 시작한 작업 {feas['unscored_non_swap_attempts_ended_by_guest_137']}건이 게스트 종료코드 137로 끝났다. "
         f"자세 하나의 점수화에 {feas['native_score_only_guest_seconds']}초가 걸린 측정을 근거로 단일 CNN "
         f"({feas['production_changes'][0].split()[-1]})과 저장 자세 수 축소로 바꿨다.",
         "week3_docking/feasibility/decision.json"),
        ("GPU 가속", "GNINA CUDA 실행", "적용 불가",
         "GNINA의 GPU 가속은 CUDA 11.0 이상을 요구하는 NVIDIA 전용이다. 이 컴퓨터의 그래픽 장치는 Intel Arc이고 NVIDIA GPU가 없어 --no_gpu로 CPU 실행했다.", ""),
    ]
    return pd.DataFrame(rows, columns=["model", "kind_ko", "status_ko", "reason_ko", "source_paths"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Compare recomputed CSVs with the saved files")
    args = parser.parse_args()
    for name, frame in [("performance", performance()), ("execution", execution()), ("unused", unused())]:
        payload = frame.to_csv(index=False, lineterminator="\n", float_format="%.12g").encode("utf-8")
        path = HERE / f"{name}.csv"
        if args.verify:
            if path.read_bytes() != payload:
                raise ValueError(f"Archived {name} table differs from source predictions or run records")
        else:
            with tempfile.NamedTemporaryFile(dir=HERE, delete=False) as stream:
                stream.write(payload)
                tmp = Path(stream.name)
            try:
                os.replace(tmp, path)
            finally:
                tmp.unlink(missing_ok=True)
    print(f"Verified scaffold and document evaluations, plus {len(execution())} recorded model applications.")


if __name__ == "__main__":
    main()
