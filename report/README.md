# EPP·GlyT1 가상 스크리닝 보고서

[보고서 PDF](EPP_GlyT1_가상스크리닝_보고서.pdf) · [메모를 달 수 있는 Word 원본](EPP_GlyT1_가상스크리닝_보고서.docx)

제출판은 본문 11pt, A4 10쪽이며 그림 9개·표 4개를 담았다. 첫 실험 후보는 **CHEMBL4575765**다. 랜덤 포레스트로 순위를 정하면 약물성과 독성의 고정 기준에서 2위, 같은 항목의 절단값을 모집단 중앙값으로 바꾸면 1위였으며, 두 기준의 상위 세 분자에 모두 든 유일한 후보였다. RF로 선별한 분자를 Chemprop으로 정렬하면 243위·309위였다. 활성 선별과 정렬을 모두 Chemprop으로 수행하면 고정 기준에서 668개 중 245위, 선별군별 중앙값에서 930개 중 421위였다. 최근접 학습 유사도 하한을 0.32로 올리면 후보에서 빠졌다. [전수 비교의 조건별 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [핵심 결론과 반례](../README.md#핵심-결론과-반례)

| 쪽 · 절 | 확인할 판단 | 원자료 |
|---|---|---|
| 1쪽 · 질환과 첫 후보 | FECH 결핍형 EPP에서 GlyT1을 표적으로 선택한 근거 | [환자 세포·임상 근거와 표적 구조](../experiment/target_selection/README.md) |
| 2–3쪽 · 모델 선택 | RF와 Chemprop의 오차 차이, 자원에 따른 적용 범위와 실측·추정 시간 | [골격 단위 비교](../experiment/model_comparison/paired_mae.csv) · [실행한 계산](../experiment/model_selection_summary/execution.csv) · [제외·교체 이유](../experiment/model_selection_summary/unused.csv) |
| 4쪽 · 전수 선별 | 2,921,148개 ID에서 물성을 통과한 24,962개 모분자, 이후 두 선발 경로 | [단계별 분자와 골격 수](../experiment/scaffold_quota/screening_funnel.csv) · [ADMET 기준별 집계](../experiment/selection_audit/admet_scenario_counts.csv) · [회수 시험 분자별 판정](../experiment/retrospective_enrichment/replay_scores.csv.gz) |
| 5쪽 · 골격 확장 | 단일 출발점 생성, 외부 라이브러리 4종, 같은 예산으로 비교한 4개 출발 구조 | [원 생성물](../experiment/generative/novelty_by_stage.csv) · [외부 라이브러리](../experiment/external_libraries/added_coverage.csv) · [네 출발점의 중복 제거 집계](../experiment/generative/seed_sensitivity/summary.csv) |
| 6쪽 · 최종 후보 | 그림 5의 두 선발 경로와 그림 6의 최종 세 구조, 선별·정렬 모델에 따른 순위 | [그림 6 원본](../experiment/selection_audit/finalist_rank_comparison.png) · [분자별 판정과 예측](../experiment/selection_audit/finalist_decisions.csv) · [조건별 전수 순위](../experiment/selection_audit/whole_library_model_comparison/comparison.csv) |
| 7쪽 · 선택성 | 최종 후보 세 종의 모델별 GlyT1·GlyT2 예측과 문헌 실측 대조 | [선택성 도판](../experiment/selection_audit/finalist_selectivity.png) · [74쌍 측정값·경계값](../experiment/glyt2_selectivity/pair_checks.csv) · [문헌 보류](../experiment/glyt2_selectivity/pair_document_evaluation.csv) |
| 8쪽 · 도킹 검증과 추가 표본 | 첫 67개에서 579개로 늘린 구조 대표성 기준, 목적별 3·7·40개 추가 후 고유합 629개, 포켓 기준 통과 35/40과 459/589 | [선정 이력과 질문별 분모](../experiment/docking_selection_design/docking_history.md) · [9J8D 대조군](../experiment/week3_docking/summary.json) · [8WFJ 대조군](../experiment/docking_8wfj/summary.json) |
| 9쪽 · 유사도 0.30 검증 | 기존 보관 실측 모분자 183개에서 두 단일 실험의 오차 방향과 합산 결과를 비교했다. 별도 Albany 특허 모분자 167개는 모두 0.40 이상이다. | [어세이별 표와 집단의 독립성](../experiment/independent_glyt1_boundary/README.md) · [별도 특허의 선별과 원자료](../experiment/independent_glyt1_boundary/supplement/README.md) · [여덟 구조의 용해도 조회 결과](../experiment/solubility_evidence/README.md) |
| 10쪽 · 질환별 예측과 후속 측정 | 말초 노출, 피부 감작, 헴 경로 효소 대조와 미측정 후보의 후속 실험 | [헴 경로 7개 효소](../experiment/heme_pathway/README.md) · [FECH 근거 등급](../experiment/fech_offtarget/README.md) |

## 집필 기록과 재현

[제출판 Solar 집필 요청](작성기록/독립실측_검증판/solar-request.json) · [절 구성에 대한 첫 응답](작성기록/독립실측_검증판/solar-response.json) · [아홉 절의 Solar 집필 기록](작성기록/독립실측_검증판/section-completion.json) · [조판 원고](작성기록/독립실측_검증판/manuscript.json) · [공식 DOCX·PDF 검증](작성기록/독립실측_검증판/검증결과.json)

제출판은 저장된 Solar 응답으로 다시 조판해 원고의 모든 바이트와 DOCX 내부 파일 27개를 대조했다. 이전 8쪽 판의 [Word](작성기록/전수비교_제출판/EPP_GlyT1_가상스크리닝_보고서.docx)와 [PDF](작성기록/전수비교_제출판/EPP_GlyT1_가상스크리닝_보고서.pdf), [이전 판 새 복제본의 재집필 대조](작성기록/전수비교_독립재현/비교결과.json)를 함께 보관했다.

프로젝트 루트에서 다음 명령을 실행하면 저장한 Solar 응답으로 Word 원고를 다시 조판한다. 저장된 응답을 사용할 때에는 API 키가 필요 없다.

```powershell
python -X utf8 report/generate_report.py render --records report/작성기록/독립실측_검증판 --docx report/EPP_GlyT1_재현본.docx --pdf report/EPP_GlyT1_재현본.pdf
```

새 원고를 집필할 때는 빈 기록 폴더를 지정한다. 다음 예시는 Windows 사용자 환경 변수 `upstage`에서 인증값을 읽어 Upstage 공식 API를 호출한다. [집필·조판 재현 안내](../skill/epp-glyt1-report/references/production.md)

```powershell
python -X utf8 report/generate_report.py generate --provider upstage --key-env upstage --records report/새집필기록 --docx report/EPP_GlyT1_새원고.docx --pdf report/EPP_GlyT1_새원고.pdf
```

제출용 후보 도판과 선택성 수치를 다시 그려 대조할 때와 전체 집계를 검산할 때에는 프로젝트 루트에서 다음 명령을 사용한다.

```powershell
python -X utf8 experiment/selection_audit/figure_finalist_decisions.py --whole-library --check
python -X utf8 skill/epp-glyt1-report/scripts/check_evidence.py
```
