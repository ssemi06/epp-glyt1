# EPP·GlyT1 가상 스크리닝 보고서

[보고서 PDF](EPP_GlyT1_가상스크리닝_보고서.pdf) · [메모를 달 수 있는 Word 원본](EPP_GlyT1_가상스크리닝_보고서.docx)

제출판은 본문 11pt, A4 12쪽이며 그림 10개·표 4개를 담았다. 첫 실험 후보는 **CHEMBL4575765**다. 랜덤 포레스트로 순위를 정하면 약물성과 독성의 고정 기준에서 2위, 같은 항목의 절단값을 모집단 중앙값으로 바꾸면 1위였으며, 두 기준의 상위 세 분자에 모두 든 유일한 후보였다. RF로 선별한 분자를 Chemprop으로 정렬하면 243위·309위였다. 활성 선별과 정렬을 모두 Chemprop으로 수행하면 고정 기준에서 668개 중 245위, 선별군별 중앙값에서 930개 중 421위였다. 최근접 학습 유사도 하한을 0.32로 올리면 후보에서 빠졌다. [전수 비교의 조건별 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [핵심 결론과 반례](../README.md#핵심-결론과-반례)

| 쪽 · 절 | 확인할 판단 | 원자료 |
|---|---|---|
| 1쪽 · 질환과 첫 후보 | FECH 결핍형 EPP에서 GlyT1을 표적으로 선택한 근거 | [환자 세포·임상 근거와 표적 구조](../experiment/target_selection/README.md) |
| 2–3쪽 · 모델 선택 | RF와 Chemprop의 오차 차이, 자원에 따른 적용 범위와 실측·추정 시간 | [골격 단위 비교](../experiment/model_comparison/paired_mae.csv) · [실행한 계산](../experiment/model_selection_summary/execution.csv) · [제외·교체 이유](../experiment/model_selection_summary/unused.csv) |
| 4쪽 · 전수 선별 | 2,921,148개 ID에서 물성을 통과한 24,962개 모분자, 이후 두 선발 경로 | [단계별 분자와 골격 수](../experiment/scaffold_quota/screening_funnel.csv) · [ADMET 기준별 집계](../experiment/selection_audit/admet_scenario_counts.csv) · [회수 시험 분자별 판정](../experiment/retrospective_enrichment/replay_scores.csv.gz) |
| 5쪽 · 골격 확장 | 단일 출발점 생성, 외부 라이브러리 4종, 같은 예산으로 비교한 4개 출발 구조 | [원 생성물](../experiment/generative/novelty_by_stage.csv) · [외부 라이브러리](../experiment/external_libraries/added_coverage.csv) · [네 출발점의 중복 제거 집계](../experiment/generative/seed_sensitivity/summary.csv) |
| 6쪽 · 최종 후보 | 그림 5의 두 선발 경로와 그림 6의 최종 세 구조, 선별·정렬 모델에 따른 순위 | [그림 6 원본](../experiment/selection_audit/finalist_rank_comparison.png) · [분자별 판정과 예측](../experiment/selection_audit/finalist_decisions.csv) · [조건별 전수 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) |
| 7쪽 · 선택성 | 최종 후보 세 종의 모델별 GlyT1·GlyT2 예측과 문헌 실측 대조 | [선택성 도판](../experiment/selection_audit/finalist_selectivity.png) · [74쌍 측정값·경계값](../experiment/glyt2_selectivity/pair_checks.csv) · [문헌 보류](../experiment/glyt2_selectivity/pair_document_evaluation.csv) |
| 8쪽 · 도킹 검증과 추가 표본 | 표 3에는 두 수용체의 초기 검증이 실렸다. 67개에서 579개로 확대한 근거, 3·7·40개를 더한 고유합 629개, 포켓 기준 통과 35/40과 459/589는 본문과 별도 원장에서 확인할 수 있다. | [선정 이력과 질문별 분모](../experiment/docking_selection_design/docking_history.md) · [포켓 기준 비교 원장](../experiment/docking_8wfj_disagreement/background_rate.csv) · [8WFJ 대조군](../experiment/docking_8wfj/summary.json) |
| 9–10쪽 · 유사도 0.30과 예측 오차 | 그림 8은 학습 유사도에 따른 활성 회수, 그림 9는 시험 지표, 표 4는 유사도 0.30 양쪽에서 비교 가능한 실측 자료를 다룬다. | [실험별 측정·예측 오차](../experiment/independent_glyt1_boundary/README.md) · [별도 특허 원자료](../experiment/independent_glyt1_boundary/supplement/README.md) · [그림 9의 시험 지표](../experiment/chemprop_replication/null_comparison.csv) |
| 11–12쪽 · 질환별 예측과 참고문헌 | 11쪽 그림 10은 세 후보와 헴 경로 효소의 관계를 보여준다. 최종 후보의 FECH 등급 E는 직접 실측 근거가 부족하다는 뜻이다. 참고문헌은 12쪽까지 이어진다. | [헴 경로 7개 효소](../experiment/heme_pathway/README.md) · [FECH 근거 등급](../experiment/fech_offtarget/README.md) |

## 집필 기록과 재현

제출판은 Upstage의 Solar Pro 4(`solar-pro4-260806`)가 작성했다. 아래 기록에서 첫 집필 요청, 9개 절의 응답, 제출 Word·PDF의 SHA-256을 추적할 수 있다. [첫 요청](작성기록/8절도판_검증판/solar-request.json) · [첫 응답](작성기록/8절도판_검증판/solar-response.json) · [9개 절의 집필 기록](작성기록/8절도판_검증판/section-completion.json) · [조판 원고](작성기록/8절도판_검증판/manuscript.json) · [제출 파일 검증](작성기록/8절도판_검증판/검증결과.json)

**제출 파일 검증**은 기존 응답으로 원고를 다시 조판해 원고 JSON 전체와 Word 내부 파일 28개를 대조한다. PDF의 그림·표·쪽 수와 DOI 링크, 인용 원자료도 검사한다. 저장소 루트에서 아래와 같이 실행한다. 필요한 패키지와 **새 Solar 세션에서의 독립 집필** 절차는 [채점자 재현 안내](../REPRODUCE.md#보고서-독립-재현)에 있다.

```powershell
python -X utf8 report/verify_submission.py --records "report/작성기록/8절도판_검증판"
```

로컬 입력 커밋 `715dc5f`의 복제본에서 새 Solar 세션으로 집필했다. 5절의 집필 지시 문구와 8절의 유사도 구간 설명은 별도 복제본에서 보완 지침을 적용해 Solar가 다시 작성했다. 최종 독립 원고는 본문 11pt, 11쪽, 9개 절, 그림 10개, 표 4개다. 두 판에서 채택한 응답 ID 20개는 모두 달랐고, 후보·순위·단계별 수와 14개 도표 및 인용 원자료 27개를 대조해 일치를 확인했다. [독립 원고 Word](작성기록/8절도판_독립재현/독립원고.docx) · [독립 원고 PDF](작성기록/8절도판_독립재현/독립원고.pdf) · [독립 원고 파일 검증](작성기록/8절도판_독립재현/검증결과.json) · [두 원고 대조 결과](작성기록/8절도판_독립재현/비교결과.json) · [5·8절 재검토 기록](작성기록/8절도판_독립재현/재검토기록.json)

제출용 후보 도판과 선택성 수치를 다시 그려 대조할 때와 전체 집계를 검산할 때에는 프로젝트 루트에서 다음 명령을 사용한다.

```powershell
python -X utf8 experiment/selection_audit/figure_finalist_decisions.py --whole-library --check
python -X utf8 skill/epp-glyt1-report/scripts/check_evidence.py
```
