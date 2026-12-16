# EPP·GlyT1 가상 스크리닝 보고서

[보고서 PDF](EPP_GlyT1_가상스크리닝_보고서.pdf) · [메모를 달 수 있는 Word 원본](EPP_GlyT1_가상스크리닝_보고서.docx)

제출판은 본문 11pt(행간 고정 18pt), A4 14쪽이며 제목 직후 재현성 선언줄 없이 짧은 초록과 10개 절 47문단, 그림 11개·표 4개, 참고문헌 [1]~[9]를 담았다(`solar-pro4-260806` 작성). 첫 실험 후보는 **CHEMBL4575765**다. Random Forest(RF)로 순위를 정하면 약물성과 독성의 고정 기준에서 2위, 같은 항목의 절단값을 모집단 중앙값으로 바꾸면 1위였으며, 두 기준의 상위 세 분자에 모두 든 유일한 후보였다. RF로 선별한 분자를 Chemprop으로 정렬하면 243위·309위였다. 활성 선별과 정렬을 모두 Chemprop으로 수행하면 고정 기준에서 668개 중 245위, 선별군별 중앙값에서 930개 중 421위였다. 최근접 학습 유사도 하한을 0.32로 올리면 후보에서 빠졌다. [전수 비교의 조건별 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [핵심 결론과 반례](../README.md#핵심-결론과-반례)

| 쪽 · 절 | 확인할 판단 | 원자료 |
|---|---|---|
| 1쪽 · 질환과 첫 후보 | FECH 결핍형 EPP에서 GlyT1을 표적으로 선택한 근거 | [환자 세포·임상 근거와 표적 구조](../experiment/target_selection/README.md) |
| 1–3쪽 · 모델 선택 | RF와 Chemprop의 오차 차이, 자원에 따른 적용 범위와 실측·추정 시간 | [골격 단위 비교](../experiment/model_comparison/paired_mae.csv) · [실행한 계산](../experiment/model_selection_summary/execution.csv) · [제외·교체 이유](../experiment/model_selection_summary/unused.csv) |
| 3–5쪽 · 전수 선별 | 2,921,148개 ID에서 물성을 통과한 24,962개 모분자, 이후 두 선발 경로 | [단계별 분자와 골격 수](../experiment/scaffold_quota/screening_funnel.csv) · [ADMET 기준별 집계](../experiment/selection_audit/admet_scenario_counts.csv) · [회수 시험 분자별 판정](../experiment/retrospective_enrichment/replay_scores.csv.gz) |
| 5–6쪽 · 골격 확장 | 단일 출발점 생성, 외부 라이브러리 4종, 같은 예산으로 비교한 4개 출발 구조 | [원 생성물](../experiment/generative/novelty_by_stage.csv) · [외부 라이브러리](../experiment/external_libraries/added_coverage.csv) · [네 출발점의 중복 제거 집계](../experiment/generative/seed_sensitivity/summary.csv) |
| 6–7쪽 · 최종 후보 | 그림 5의 두 선발 경로와 그림 6의 최종 세 구조, 선별·정렬 모델에 따른 순위 | [그림 6 원본](../experiment/selection_audit/finalist_rank_comparison.png) · [분자별 판정과 예측](../experiment/selection_audit/finalist_decisions.csv) · [조건별 전수 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) |
| 7–8쪽 · 선택성 | 최종 후보 세 종의 모델별 GlyT1·GlyT2 예측과 문헌 실측 대조 | [선택성 도판](../experiment/selection_audit/finalist_selectivity.png) · [74쌍 측정값·경계값](../experiment/glyt2_selectivity/pair_checks.csv) · [문헌 보류](../experiment/glyt2_selectivity/pair_document_evaluation.csv) |
| 8–9쪽 · 도킹 검증과 추가 표본 | 표 3에는 두 수용체의 초기 검증이 실렸다. 67개에서 579개로 확대한 근거, 3·7·40개를 더한 고유합 629개, 포켓 기준 통과 35/40과 459/589는 본문과 별도 원장에서 확인할 수 있다. | [선정 이력과 질문별 분모](../experiment/docking_selection_design/docking_history.md) · [포켓 기준 비교 원장](../experiment/docking_8wfj_disagreement/background_rate.csv) · [8WFJ 대조군](../experiment/docking_8wfj/summary.json) |
| 9–12쪽 · 유사도 0.30과 예측 오차 | 그림 8은 학습 유사도에 따른 활성 회수, 그림 9는 시험 지표, 표 4는 유사도 0.30 양쪽에서 비교 가능한 실측 자료를 다룬다. | [실험별 측정·예측 오차](../experiment/independent_glyt1_boundary/README.md) · [별도 특허 원자료](../experiment/independent_glyt1_boundary/supplement/README.md) · [그림 9의 시험 지표](../experiment/chemprop_replication/null_comparison.csv) |
| 12–13쪽 · 질환 맥락 | 그림 10은 후보와 비토퍼틴의 뇌 노출 예측과 대안 패널을 보여준다. 최종 후보의 FECH 등급 E는 직접 실측 근거가 부족하다는 뜻이다. | [뇌 노출 예측](../experiment/brain_exposure/summary.json) · [헴 경로 7개 효소](../experiment/heme_pathway/README.md) · [FECH 근거 등급](../experiment/fech_offtarget/README.md) |
| 13–14쪽 · 목적 지향 설계 | 그림 11은 세 Track 생성물의 분포와 Pareto 대표 두 종의 병목을 보여준다. 엄격 기준 통과는 세 Track 모두 0/2,048이다. 참고문헌은 14쪽에 있다. | [단계별 생존](../experiment/lead_optimization/funnel_ab.csv) · [파레토 대표](../experiment/lead_optimization/pareto_front.csv) |

## 집필 기록과 재현

제출판은 Upstage의 Solar Pro 4(`solar-pro4-260806`)가 작성했다. 아래 기록에서 최종 원고 JSON, Solar Pro 4 요청·응답 기록, 원자료 재계산 검산 결과를 추적할 수 있다. 응답 기록 폴더의 `절별집필/`은 열 절의 집필 기록이다. `최종제출본_SolarPro4_응답기록_용어통일/`은 영문 용어 통일(`seed`·`Random Forest`·`Pareto`·`Track`)과 초록·자료 환경 메타데이터·비임상 범위 마감을 재집필한 기록이고, **제출본과 일치하는 마지막 기록은** `최종제출본_SolarPro4_응답기록_결함교정_함축/`으로 10절 4문단의 집필 지시문 누출을 없애고 5절 1문단의 `Ames 0.497` 주어를 `CHEMBL4931612`로 바로잡으며 중복 줄글을 함축한 것이다. [최종 원고 JSON](manuscript.json) · [Solar Pro 4 응답 기록](작성기록/최종제출본_SolarPro4_응답기록_결함교정_함축/) · [통과 검증 로그](작성기록/최종제출본_SolarPro4_응답기록_결함교정_함축/통과검증_로그.txt) · [이전 판 기록](작성기록/최종제출본_SolarPro4_응답기록_가독성_양성대조_2차/) · [핵심 결론 원자료 대조](작성기록/핵심결론_원자료대조.json)

제출용 후보 도판과 선택성 수치를 다시 그려 대조할 때와 전체 집계를 검산할 때에는 프로젝트 루트에서 다음 명령을 사용한다.

```powershell
python -X utf8 skill/epp-glyt1-report/scripts/제출본_점검.py
python -X utf8 skill/epp-glyt1-report/scripts/check_evidence.py
python -X utf8 report/collect_assets.py --check
python -X utf8 report/check_counterexamples.py --check report/작성기록/핵심결론_원자료대조.json
python -X utf8 experiment/selection_audit/figure_finalist_decisions.py --whole-library --check
```
