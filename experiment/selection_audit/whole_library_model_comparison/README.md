# 활성 선별과 최종 정렬 모델을 바꾸면 첫 후보가 달라지는가

**CHEMBL4575765는 최종 순서를 랜덤 포레스트(RF)로 정한 모든 조건에서 1~2위였다.** Chemprop으로 순서를 정하면 두 모델 모두 활성 기준을 통과한 이 분자가 243~421위로 내려갔다. 이전 비교는 RF가 선별한 24,962개에서 출발했다. 최신 보고서의 그림 6은 ChEMBL 37 전체의 저장된 활성 점수에서 출발해 첫 선별에 쓰는 모델과 마지막 정렬에 쓰는 모델을 각각 바꾼 결과를 담았다. [그림 6 원본](../finalist_rank_comparison.png) · [보고서](../../../report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [이전 순위표](../../../report/표/05_첫_후보_순위_민감도.csv)

![고정 ADMET 기준과 각 선별 후보군의 중앙값 기준에서 두 모델을 교차한 CHEMBL4575765의 순위](priority_rank.png)

| 활성 선별 모델 | 최종 정렬 모델 | 고정 ADMET 기준 | 해당 선별 후보군의 ADMET 중앙값 |
|---|---|---:|---:|
| RF | RF | 2 / 996 | 1 / 1,048 |
| Chemprop | RF | 2 / 668 | 1 / 930 |
| RF | Chemprop | 243 / 996 | 309 / 1,048 |
| Chemprop | Chemprop | 245 / 668 | 421 / 930 |

분자는 순위, 분모는 정렬 후 골격당 최대 3개를 남긴 후보 수다. Chemprop으로 활성 선별과 최종 정렬을 모두 하되 원래 RF 후보군의 ADMET 중앙값을 그대로 쓰면 **310/772**였다. 선별 후보군을 고정한 이 조건에서 중앙값만 다시 구하면 **421/930**이 된다. [10개 조건의 순위·후보 수](comparison.csv) · [항목별 실제 절단값](admet_thresholds.csv)

## 후보가 바뀐 단계

- **활성 선별.** ChEMBL 37의 2,921,148개 ID 중 두 모델의 점수가 있는 ID는 2,897,798개였다. 기존 표적 기록, 중복 구조 등 원래의 제외 규칙을 적용한 외부 모분자는 2,595,427개였다. 활성 하한 pIC₅₀ 6.5, 비토퍼틴과의 비유사성, 학습 구조와의 유사도 하한 0.30, 물성과 Lipinski 기준을 적용하면 RF에서 24,962개, Chemprop에서 20,603개가 남았다. 공통 20,158개, RF에만 4,804개, Chemprop에만 445개였다. [전체 ID의 점수 보유 현황](../../full_library/selection/model_coverage.json) · [단계별 통과 수](flow.csv) · [두 선별 목록의 교집합](audit.json)
- **최종 정렬.** Chemprop으로 선별한 뒤 고정 ADMET 기준을 통과한 1,028개를 두 방식으로 정렬했다. 골격당 3개 제한을 각 순위에 적용하면 각각 668개가 남고, 이 중 622개가 겹쳤다. 후보 CHEMBL4575765는 RF 순위에서 2위, Chemprop 순위에서 245위였다. Chemprop 정렬을 유지한 채 처음의 선별 모델만 바꿨을 때 이 후보보다 앞에 새로 들어온 분자는 CHEMBL4517511(145위)과 CHEMBL3449291(239위) 두 개였다. [분자별 점수·골격·조건별 순위](parents.csv.gz) · [정렬 전후 공통 후보 수](audit.json)
- **두 모델이 다르게 고른 후보.** Chemprop으로 처음부터 선별·정렬하면 CHEMBL4545680이 고정 기준에서 1위, 중앙값 기준에서 3위였다. RF는 CHEMBL4575765의 활성을 더 높게 예측했고(7.770 대 7.034), Chemprop은 CHEMBL4545680의 활성을 더 높게 예측했다(8.016 대 7.151). 두 모델은 같은 학습 라벨을 사용했다. 이 순위 비교가 검증하는 대상은 모델 선택에 따른 실험 우선순위다. [조건별 상위 3개 분자의 예측값](top_three.csv) · [학습 및 예측 기록](../../full_library/selection/model_coverage.json)

## 재실행과 원자료

| 이번에 직접 실행한 항목 | 사용한 원자료와 확인 결과 |
|---|---|
| 전수 선별, ADMET 조건 적용, 골격별 제한 및 최종 순위 | RF·Chemprop 점수 파일 354쌍의 해시와 분자 ID 순서를 맞췄다. RF의 기존 단계별 통과 수 5개와 대조 조건 4개의 후보 순위·상위 3개가 일치했다. [RF 점수 목록](../../full_library/results/score_manifest.json) · [Chemprop 점수 목록](../../full_library/chemprop_results/chemprop_manifest.json) · [기존 단계별 통과 수](../../scaffold_quota/screening_funnel.csv) · [기존 순위](../priority_sensitivity.csv) |
| 추가 후보의 ADMET-AI 추론 | Chemprop에서만 선별된 445개와 기존 대조 후보 3개에 원래 CPU 앙상블을 적용했다. 대조 후보의 5항목 15개 값에서 기존 기록과의 최대 절대차는 5.51 × 10⁻⁸ 미만이었다. [추가 후보별 5항목](added_parent_admet.csv) · [모델 버전·대조 오차](added_admet_run.json) |
| 순위 검산 | 같은 입력에서 ADMET 추가 추론과 집계를 다시 실행해 결과 파일을 바이트 단위로 대조했다. 별도로 Python 표준 라이브러리로 모분자 25,407개의 기록에서 중앙값과 순서를 계산해 10개 조건의 잔류 후보와 모든 순위를 확인했다. [분자별 검산 원자료](parents.csv.gz) · [전수 선별 코드](compare.py) · [순위 독립 검산 코드](verify_ranks.py) |

전수 RF·Chemprop 활성 예측, 기존 24,962개 분자의 ADMET 예측, 구조별 물성 및 Lipinski 판정은 저장값을 사용했다. [원래 ADMET 예측](../../admet_full/predictions.csv.gz) · [구조별 선별 판정 기록](../../filter_ablation/library/manifest.json) · [Lipinski 판정 기록](../../ro5_audit/audit.json)

저장소 최상위에서 다음 명령으로 추가 ADMET 추론과 표를 재검산하고 그림을 그릴 수 있다. 마지막 명령은 Matplotlib과 한글 글꼴을 사용한다.

```powershell
$analysisDir = 'experiment/selection_audit/whole_library_model_comparison'
& '..\..\w10\.venv-admet\Scripts\python.exe' -B -X utf8 "$analysisDir/compare.py" --rerun-admet --check
python -B -X utf8 "$analysisDir/verify_ranks.py"
python -B -X utf8 "$analysisDir/figure.py"
```

**두 후보의 실측 대조.** CHEMBL4575765와 CHEMBL4545680의 분자 구조를 공개 기록 및 과제 원자료와 대조했다. 어느 후보에서도 사람 GlyT1 글리신 흡수 IC₅₀를 확인하지 못했다. 골격 시험 세트의 다른 분자들에서 같은 실험 ID 안의 183쌍을 대조했고, 두 모델이 반대 순서를 낸 76쌍 중 RF 40쌍, Chemprop 36쌍이 실측과 일치했다. 두 후보에서만큼 두 예측이 크게 엇갈린 대조쌍은 0개였다. 과제 설명 「딥러닝.txt」의 최종 프로젝트 4항은 모델 예측으로 후보를 좁힌 과정까지를 요구한다. [두 후보의 출처와 대조쌍](paired_uptake/README.md) · [실측 입력 워크북](paired_uptake/두_후보_GlyT1_실측대조.xlsx) · [과제 지침 대조](../../README.md#과제-지침-대조)
