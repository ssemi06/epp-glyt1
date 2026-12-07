# 보강 계획 — EPP / 사람 GlyT1 가상 스크리닝

기말과제 제출 전 실험 보강 항목을 우선순위로 정리한 문서다. 작성 기준일 2026년 11월 22일,
마지막 갱신 2026년 12월 6일.

> **A~F 절은 11월 22일 시점의 계획이며 역사 기록으로 둔다.** 그 뒤에 확정된 후보와 보고서 구성은
> 아래 [12월 추가 실험](#12월-추가-실험-2026-12-01--12-06)과 [보고서 구성](#보고서-구성과-그림-배치)에
> 있다. 본문 집필 지시는 이 문서가 아니라 `skill/epp-glyt1-report/`가 정본이다.
>
> **최종 후보는 CHEMBL4931612 · CHEMBL4575765 · CHEMBL3717903**(고정 ADMET 기준)이다.
> A~F 절에 나오는 CHEMBL1314552 / CHEMBL1336897 / CHEMBL1317922는 그 이전의
> 활성 우선 갈래 후보이며, 두 갈래는 보고서에서 구분해 설명한다.

---

## W13 과제 지침 반영

FECH 결핍형 EPP의 두 표적을 비교하고, ChEMBL 전체의 Lipinski 위반 수와 골격별 최대 2·3개 규칙을 검산했다. GlyT1 활성·물성 통과 모분자에서 최대 3개씩 보존하면 16,697개가 남고 최종 세 후보는 두 상한에서 일치한다. 원래 선별과 후속 검증의 실행 기록은 아래에 보관했다. [지침별 결과와 증빙](experiment/README.md#과제-지침-대조) · [W13 선별 집계와 그림](experiment/scaffold_quota/screening_funnel.pdf)

## 0. 현황 진단

보강 항목을 읽기 전에 이 네 줄이 전제다.

| 관측 | 값 | 의미 |
|---|---|---|
| 학습 / 검증 / 시험 | 213 / 46 / 46 | 데이터가 작다 |
| 시험 MAE (RF / Chemprop) | 0.981 / 1.063 | pIC₅₀ 1 로그 = 활성 10배 오차 |
| 문헌 LOO MAE (중앙값 / RF / Chemprop) | **0.907** / 0.932 / 1.009 | 상수 예측에 졌다 |
| 두 모델 예측 상관 (2.9M 전체) | 0.022 | 두 모델이 사실상 무관한 값을 낸다 |

**결론: pIC₅₀ 값을 맞히는 회귀 문제로는 모델이 작동하지 않는다.**
후속분석 ①에서 Chemprop의 top-3 적중은 33자리 중 25개로 무작위 기대 21.06을 넘었다.
A-1에서 구한 농축계수는 1.187배였고, 문헌 단위 95% 부트스트랩 구간은 0.996~1.442배였다. 새 문헌에서 효과가 반복될지는 추가 자료가 필요하다. [순위 검증 결과](experiment/metrics_ranking/ranking_summary.csv)

### 실행 환경 제약

Python 3.14.6, **CPU 전용**. 설치 완료 상태:

```
admet_ai 2.0.1 (분류 31개·회귀 10개, 필터 통과 모구조 전체와 비토퍼틴에 적용)
chemprop 2.3.1 · torch 2.15.0 · rdkit 2026.3.6 · scikit-learn 1.9.1
```

Uni-Mol·Boltz·AlphaFold3는 기획 단계에서 검토했다. 실제 CPU 실험에서는 GNINA 기본 CNN 세 모델의 초기 실행이 메모리 한계에 걸렸고, 메모리를 보강한 뒤에도 실험 자세 하나를 채점하는 데 초기화 포함 352초가 걸렸다. 이 측정 결과를 근거로 본 도킹에는 단일 CNN을 사용했다. 표 1에는 전수 점수화의 표본 CPU 시간과 각 후속 도구의 실제 실행 범위를 기록했다. [GNINA 설정 결정 기록](experiment/week3_docking/feasibility/decision.json) · [표 1 · 성능과 계산 범위](experiment/model_selection_summary/model_selection.pdf)

---

## A. 모델을 실제로 작동하게 만들기 (최우선)

### [x] A-1. 회귀 → 순위·분류로 과제 재정의

**왜.** MAE는 애초에 맞지 않는 지표다. 학습값이 6.5~9에 몰려 있으면 중앙값 상수가 MAE를 이기는 것은 당연하다.
스크리닝에서 실제로 필요한 것은 절대값이 아니라 "2.9M 중 상위 몇 개를 고를까"다.

**무엇.**
- 문헌별 LOO에서 MAE 대신 **Spearman ρ, 실험 내 순위 상관, 상위 k 농축(EF), BEDROC(α=20)** 재계산
- 문헌 안에서 일정한 중앙값은 Spearman ρ를 계산할 수 없다. 무작위 순서의 기대 ρ=0과 비교한다.
- 분류 모델(pIC₅₀ ≥ 6.5) 별도 학습 → AUROC · AUPRC · 균형 정확도

**산출물.** `experiment/metrics_ranking/` · 지표별 모델 vs baseline 막대 그림 1장
**입력.** 저장된 `experiment/feedback/document_predictions.csv` 재활용
**비용.** 수십 분
**해석 기준.** 실측값 예측 오차와 상위 후보 선발 성능을 각각 보고하고, 문헌마다 결과가 얼마나 달라지는지 함께 제시한다.

**실행 결과.** 주 평가 11개 문헌(248개 분자)에서 Chemprop의 상위 3개 농축계수는 1.187배였다. 별도 분류기의 문헌별 평균 AUROC는 RF 0.601, Chemprop 0.511이었고, 균형 정확도는 각각 0.504, 0.480이었다. 기존 RF 순위를 사용한다. [모델 비교 그림](experiment/metrics_ranking/ranking_classification.png) · [순위 결과](experiment/metrics_ranking/ranking_summary.csv) · [분류 결과](experiment/metrics_ranking/classification_metrics.csv)

### [x] A-2. 부등호 측정에서 확정되는 분류 라벨 추가

193건 중 부등호만으로 활성을 판정할 수 있는 측정은 55건이었다. 외부 특허 49개를 보호하고 시험 골격과 겹친 1개를 제외해 원래 학습에는 기준 미달 5개를 추가했다. 학습 구조는 213 → 218개, 골격은 79 → 81개가 됐다. [193건의 판정 근거](experiment/censored_training/bounds_audit.csv) · [추가된 분자](experiment/censored_training/original_additions.csv)

원래 시험 AUROC는 RF 0.840 → 0.859, Chemprop 0.869 → 0.924였다. 기존 A-4의 분할 10개에서는 각각 5회, 4회 개선됐다. 두 분류기 모두 외부 특허의 기준 미달 3개를 추가 전후에 활성으로 오판했다. [원래 시험·외부 특허 결과](experiment/censored_training/original_metrics.csv) · [반복 검증 결과](experiment/censored_training/repeated_deltas.csv)

### [x] A-3. GlyT1 활성의 90% 예측구간과 실제 포함률

기존 모델의 예측값을 중심으로 최종 세 후보에 분할 적합 예측구간을 계산했다. 기존 시험 17개 골격에서 보정용 9개와 평가용 8개를 분리했다. 분자별 절대오차로 보정한 구간은 평가 분자 23개 중 RF 21개, Chemprop 23개의 실측값을 포함했다. 골격별 최대오차로 보정하면 세 후보 모두 RF 하한이 활성 기준 6.5 아래였다. 세 후보의 최근접 학습 유사도 범위에는 보정 분자가 없어서 이 범위에 대한 조건부 포함률은 미확인이다. [후보별 구간](experiment/conformal_uncertainty/candidate_intervals.csv) · [유사도별 구간 폭](experiment/conformal_uncertainty/intervals.png)

RF 트리 간 표준편차와 Chemprop MC 드롭아웃을 이용한 구간도 계산했다. 별도 재학습에서는 기존 시험 46개 전부를 평가해 분자별 절대오차 방식의 실측 포함 건수가 RF 42개, Chemprop 41개였다. [세 가지 보정법 비교](experiment/conformal_uncertainty/coverage_summary.csv) · [재학습 검산](experiment/conformal_uncertainty/refit_coverage.csv)

### [x] A-4. 10개 골격 분할에서 모델과 후보 순위 재검증

원래 시험 46개 중 15개가 한 골격에 속했다. 새 분할 10개에서는 매번 기존과 같은 분자 수와 골격 수를 유지하고, 열 번을 합쳐 256개 분자와 92개 골격을 시험했다. RF와 Chemprop의 학습 설정 및 초기화 시드는 고정했다. [분할 설계](experiment/repeated_cv/protocol.json) · [시험 골격 범위](experiment/repeated_cv/split_audit.json)

**모델 선택.** 원래 분할의 검증 MAE는 RF가 0.005 pIC₅₀ 낮았다. 새 분할에서는 검증 오차가 낮은 모델이 Chemprop 7회·RF 3회였고 시험 오차가 낮은 모델은 RF 7회·Chemprop 3회였다. 시험 AUROC 중앙값은 RF 0.784, Chemprop 0.710이었다. [분할별 MAE·AUROC 박스플롯](experiment/repeated_cv/repeated_performance.png) · [짝지은 차이](experiment/repeated_cv/paired_differences.csv)

**후보 선발.** 분할별로 검증에서 선택한 모델에 기존 세 후보를 입력하면 CHEMBL1314552가 7회, CHEMBL1336897이 3회 1위였다. CHEMBL1314552를 먼저 실험한다는 결정은 가장 많은 분할에서 지지를 받았다. [후보별 횟수와 예측 범위](experiment/repeated_cv/lead_summary.csv)

**ChemBERTa-2 보조 비교.** 원자·입체 표기를 보존한 방식은 배포판보다 8/10회 낮은 시험 MAE를 보였다. 분할별 개선폭 중앙값은 0.017 pIC₅₀였다. 두 방식 모두 세 후보 중 CHEMBL1314552를 10회 모두 1위로 평가했다. [토크나이저 비교](experiment/repeated_cv/tokenizer/paired_metrics.csv) · [후보별 점수](experiment/repeated_cv/tokenizer/lead_predictions.csv)

### [x] A-5. 사람 GlyT1 측정 데이터 확장과 성능 검증

**정확한 흡수 IC₅₀.** BI 특허 137개, 표적 주석을 재검토한 ChEMBL의 흡수 실험 48개, 독립 문헌의 SSR-103800 한 개를 추가했다. 학습 구조는 213 → 399개, 골격은 79 → 133개가 됐다. 미국·국제 공개본과 PubChem에 실린 같은 특허 값은 한 번씩만 집계했다. Roche 특허의 마우스 측정 65개는 별도로 기록했다. [추가한 구조와 출처](experiment/data_expansion/original_uptake_additions.csv) · [PubChem 실험 102개의 판정](experiment/data_expansion/pubchem/assay_audit.csv) · [Roche 실시예](experiment/data_expansion/patents/roche_mouse_examples.csv)

**평가.** 반복 분할 10개에서 시험 MAE는 RF 8회, Chemprop 6회 개선됐다. 각 분할의 검증 MAE로 모델을 고르면 기존 세 후보 중 CHEMBL1314552가 9회 1위였다. 외부 특허에서 확장 RF의 활성 적중은 46/46에서 27/46으로 줄었다. [짝지은 성능 비교](experiment/data_expansion/uptake_repeated_summary.csv) · [세 후보의 순위](experiment/data_expansion/uptake_leads.csv) · [외부 특허 판정](experiment/data_expansion/uptake_external.csv)

**보조 측정.** Ki·Kd·EC₅₀·억제율 1,117건을 검토해 304개 구조의 흡수 pEC₅₀ 또는 결합 pKi를 별도 출력으로 학습했다. 원래 시험 Chemprop MAE는 1.063에서 1.485로 늘었다. [보조 측정 정제](experiment/data_expansion/chembl/curation_summary.json) · [결과 그림](experiment/data_expansion/expansion_results.png)

---

## B. 모델 가짓수 늘리기 (배점 1번, 30점)

현재 실행한 딥러닝 도구는 **Chemprop · GNINA · ADMET-AI · REINVENT4 · ChemBERTa-2 · AttentiveFP**다. 마지막 두 모델은 원래 골격 분할과 같은 분자로 CPU에서 학습했다.

| # | 모델 | 종류 | 왜 넣는가 | 비용 |
|---|---|---|---|---|
| B-1 | **ADMET-AI 41개 항목 전면 적용 (완료)** | Chemprop v2 분자 그래프 모델, 분류·회귀 각각 5개 가중치 | 세 후보와 비토퍼틴의 약물성·독성 예측을 전체 통과 구조와 비교 | [CPU 실행 기록](experiment/admet_full/predict_manifest.json) |
| B-2 | **ChemBERTa-2 (완료)** | 사전학습 SMILES Transformer | 배포 토크나이저로 미세조정하고 원자 표기 보존 여부를 점검 | [학습 기록](experiment/model_comparison/b2/manifest.json) |
| B-3 | **AttentiveFP (완료)** | PyTorch Geometric 그래프 모델 | 기존 Chemprop과 같은 원자·결합 특성을 쓰고 원자별 최종 집계 가중치를 확인 | [학습 기록](experiment/model_comparison/b3/manifest.json) |
| B-4 | **GlyT2 선택성 모델** ⭐⭐ | Chemprop / RF | D-0 참조. 두 번째 표적 모델 | 2~3시간 |
| B-5 | **SCScore / RAscore (완료)** | 합성 복잡도·경로 탐색 예측 신경망 | 원래 후보와 생성·외부 후보를 고정 모델로 평가하고 조건별 상위 세 골격을 다시 선발 | [실행 기록](experiment/synthetic_accessibility/score_manifest.json) |
| B-6 | **LightGBM + RDKit 기술자 (완료)** | 그래디언트 부스팅 회귀 | 38개 기술자로 원래 골격 분할, 특허 3건 및 통과 모구조 24,962개 평가 | [모델 계산 109초](experiment/model_comparison/b6/model_manifest.json) |
| B-7 | **DiffDock** | 확산모델 도킹 | GNINA 실패를 DL 도킹으로 보완. 수업 주제와 정합 | 설치 번거로움, 분자당 수 분 |
| B-8 | **REINVENT4 (E-1 완료)** | Mol2Mol Transformer | ChEMBL 선발 구조를 시드로 주변 화학 공간을 탐색 | [생성 시간 4분 20초](experiment/generative/generation.json) |

**B-1 결과.** 통과 모구조 24,962개와 비토퍼틴의 41개 항목을 계산했다. GlyT1 예측 1위 CHEMBL1314552는 세 후보 중 hERG 차단과 CYP3A4 억제 점수가 가장 높았다. 두 항목에서 모두 점수가 낮고 예측 용해도가 가장 높은 CHEMBL1336897을 함께 측정하면, GlyT1 억제력과 별도로 두 후보의 차이를 검증할 수 있다. [네 분자 비교](experiment/admet_full/profile.png) · [41개 항목별 원점수와 백분위](experiment/admet_full/profile_candidates.csv)

**B-2/B-3 결과.** 같은 시험 46개에서 MAE는 RF 0.981, Chemprop 1.063, ChemBERTa-2 1.147, AttentiveFP 1.490 pIC₅₀였다. 두 신규 모델의 검증 MAE도 RF보다 높아 전수 탐색의 순위 산정에는 기존 RF를 유지했다. 배포 토크나이저는 서로 다른 구조 일부를 같은 입력으로 바꿨고, AttentiveFP의 마지막 원자별 가중치는 세 대표 분자에서 거의 균등했다. [같은 분자의 네 모델 비교](experiment/model_comparison/comparison.png) · [원래 대표 세 분자의 모델별 순위](experiment/model_comparison/lead_predictions.csv) · [원자별 가중치](experiment/model_comparison/b3/candidate_attention.png)

미리 정한 별도 비교에서 원자·입체 표기를 보존한 ChemBERTa-2는 시험 MAE가 0.960으로 낮아졌다. RF와의 차이(−0.021)의 골격 재표집 구간은 0을 포함했다. 외부 특허의 기존 기준 미달 분자 3개는 주 비교의 신규 모델 두 개가 모두 활성으로 오판했다. [토크나이저 민감도](experiment/model_comparison/tokenizer_sensitivity.csv) · [특허 판정표](experiment/model_comparison/patent_metrics.csv)

**B-5 결과.** ChEMBL 통과 모구조 24,962개 중 24,351개가 RAscore 0.50 이상이었고, 기준을 0.90으로 올려도 원래 세 후보가 선발됐다. 세 후보 중 CHEMBL1317922의 SCScore(4.101)와 SAscore(2.241)가 가장 낮았다. ChEMBL 제75백분위인 SCScore 3.9023 이하 조건까지 적용하면 18,366개가 남고 원래 RF 6·9·11위가 세 자리를 채웠다. 외부 신규 골격은 102개 중 40개, REINVENT 생성물은 482개 중 15개가 두 조건을 함께 통과했다. [세 후보와 라이브러리 비교 그림](experiment/synthetic_accessibility/accessibility.png) · [조건별 선발 결과](experiment/synthetic_accessibility/gate_picks.csv) · [공개 경로 탐색 자료 검산](experiment/synthetic_accessibility/benchmark/metrics.csv)

**B-6 결과.** 검증 MAE는 LightGBM 0.676, RF 0.781이었고, 시험 MAE는 각각 1.160, 0.981 pIC₅₀였다. LightGBM은 부등호 특허에서 활성 32/46개, 기준 미달 0/3개를 맞혔다. 별도 특허의 정량 IC₅₀ 137개에서는 MAE가 0.473으로 RF 0.579와 Chemprop 0.561보다 작았다. 기존 세 후보의 LightGBM 순위는 통과 모구조 24,962개 중 810·13,665·14,061위였다. [성능과 순위 그림](experiment/model_comparison/b6/comparison.png) · [후보별 점수](experiment/model_comparison/b6/lead_ranks.csv) · [별도 특허의 실측 검증](experiment/model_comparison/b6/patent_exact_metrics.csv)

> 쓰지 않기로 한 모델과 그 이유도 표로 남긴다. 그 자체가 배점 1번의 평가 대상이다.

---

## C. "virtual screening"을 실제로 검증하기

### [x] C-1. 회고적 농축 검증 — 알려진 활성 분자의 회수

**평가 질문.** 문헌 안에서 상위 3개를 고른 후속분석 ①을 확장해, 알려진 활성 분자를 ChEMBL 배경에 섞었을 때 전체 선발 규칙이 몇 개를 회수하는지 평가한다.

**무엇.** 알려진 GlyT1 활성 분자(학습 제외분 + 2주차 특허 49개)를 ChEMBL 무작위 배경 분자 수만 개에 섞어
전체 스크리닝 파이프라인을 그대로 통과시킨다 → **EF 1%, EF 5%, AUROC, BEDROC** 계산.
물성 매칭 decoy(DUD-E 방식)로 한 번 더.

**산출물.** 농축 곡선 그림 1장 · 지표 표
**비용.** 2~3시간 (저장된 점수 재활용 시 단축)
**실행 결과.** 학습·검증 모구조와 겹치지 않는 활성 70개를 평가했다. RF 점수만 사용한 상위 1%에서는 무작위 배경 30,000개에서 19개(EF 27.12), 물성 매칭 배경 3,500개에서 15개(EF 21.25)를 회수했다. 모든 필터와 골격 규칙까지 적용할 때 실제 회수는 두 배경 모두 2개였다. 외부 특허 활성 46개는 학습 구조와의 유사도에서 41개, 물성에서 5개가 탈락했다. [농축 곡선](experiment/retrospective_enrichment/enrichment.png) · [지표표](experiment/retrospective_enrichment/metrics_summary.csv) · [단계별 회수](experiment/retrospective_enrichment/replay_flow.csv)

### [x] C-2. 선발 조건별 후보 수·골격 다양성·실측 활성 회수 비교

외부 모구조 2,595,427개에서 선발 조건을 하나씩 해제했다. 학습 구조 유사도 하한을 풀면 통과 모구조가 24,962개에서 1,065,152개로 늘고 기존 상위 세 후보는 모두 유지됐다. 물성 조건을 풀면 원래 세 후보 중 CHEMBL1314552만 남았다. 같은 24,962개를 Chemprop 점수로 정렬했을 때도 상위 세 분자가 모두 바뀌었다. [조건별 전수 결과](experiment/filter_ablation/library/summary.csv) · [선발과 활성 회수 비교 그림](experiment/filter_ablation/filter_ablation.png)

분자 조건의 가능한 24개 순서는 최종 통과 집합이 같았다. 골격 대표를 물성보다 먼저 고르면 CHEMBL1336897 대신 CHEMBL1808634가 들어왔다. C-1의 두 배경에서 예측 용해도 하한만 푼 탐색 비교는 상위 1% 적중을 2/70개에서 10/70개, 상위 5%를 2/70개에서 15/70개로 늘렸다. [순서별 탈락 수](experiment/filter_ablation/order_summary.csv) · [예측 용해도 기준과 회수율](experiment/filter_ablation/recovery/esol_sensitivity.csv)

---

## D. 선택성 — 교수가 명시한 선호

### [x] D-0. GlyT2 예측 모델과 두 표적 선택성 비교

**왜.** 수업 예시 2번(P2X3 / P2X2·3)과 5번(CK1δ / CK1ε)이 전부 **"가까운 두 표적을 구분하는 분자 찾기"** 설계이고,
과제 문서에 *"보고서 시각화가 좋음 (산점도: 두 표적을 잘 구분하는 약물 후보 확인 가능)"*이라고 적혀 있다. **선호가 명시돼 있다.**

최종 후보 3개는 두 표적의 실측 IC₅₀ 쌍이 없다. D-0에서는 이들의 선택성을 예측하고, 다른 구조의 실측 쌍을 이용해 모델이 선택성 방향을 구분하는지 평가했다.

**무엇.**
1. GlyT2 억제 모델 학습 (RF + Chemprop, GlyT1과 동일 프로토콜)
2. 최종 24,962개 전체에 GlyT1 · GlyT2 **둘 다 예측**
3. **x축 GlyT1 예측 pIC₅₀ / y축 GlyT2 예측 pIC₅₀ 산점도** — 비교용 IC₅₀ 쌍 74개 중 두 값이 모두 확정된 구조는 1개이고 나머지 73개는 한쪽 방향의 선택성 한계만 산출할 수 있다. 한계값의 방향을 표시하고 후보 3개를 강조한다. 학습 자료는 별도로 사람 GlyT2 흡수 실험을 정제해 확보한다. [기존 실측 쌍 집계](experiment/followup/glyt2_pair_summary.json)
4. 다중작업 Chemprop(GlyT1 + GlyT2 동시)으로 한 번 더 → 소량 데이터에서 멀티태스크 이득 확인

**산출물.** 보고서의 **대표 그림**. 모델 1개 추가 + 가독성 점수 + 필수항목 3번 심화를 동시 해결.
**비용.** 2~3시간
**함께 쓸 한계.** GlyT2 학습 데이터가 더 작고 세포계가 섞여 있다.

**실행 결과.** 사람 GlyT2의 정확한 흡수 IC₅₀ 56개 구조를 정제해 40/8/8로 골격 분할했다. 통과 후보 24,962개에 두 표적의 단일·다중작업 예측을 완료했다. 대표 세 후보의 예측 Δ는 모두 양수였지만 모델에 따라 순서가 달랐다. 비교 문헌을 두 표적에서 함께 제외한 RF는 GlyT1 우세 구조 69/69개, GlyT2 우세 구조 0/5개의 방향을 맞혔다. 선택성만으로 세 후보를 재선발할 근거는 부족했다. [비교 그림](experiment/glyt2_selectivity/selectivity.png) · [세 후보의 점수](experiment/glyt2_selectivity/representatives.csv) · [문헌 제외 결과](experiment/glyt2_selectivity/pair_document_evaluation.csv)

---

## E. 탐색 공간 확장 (추가점수 20점)

### [x] E-1. REINVENT4로 시드 주변 탐색

CHEMBL1314552를 입력한 Mol2Mol의 2,048회 생성에서 1,986회가 유효했고, 중복 제거 후 1,490개 연결구조를 점수화했다. 482개가 원래 필터를 통과했다. 이 중 ChEMBL 37에서 같은 연결구조를 찾지 못한 후보는 476개였으며, 통과한 231개 골격 중 217개가 미등재였다. 같은 수의 ChEMBL 통과 후보를 뽑았을 때의 골격 수 중앙값은 423.5개였다. [단계별 범위](experiment/generative/novelty_by_stage.csv) · [세 집단의 화학 공간](experiment/generative/chemical_space.png)

생성 2위 GEN000014는 시드의 중원자 33개를 보존하면서 카복실기를 추가했다. 두 GlyT1 점수가 시드보다 높았고 hERG 차단과 CYP3A4 억제 점수는 낮았지만 예측 Caco-2 투과성도 낮아졌다. 이 비교 결과는 시드와 함께 측정할 후보의 근거로 사용한다. [시드와 세 생성물의 구조](experiment/generative/generated_structures.png) · [선택성·약물성·합성 접근성 비교](experiment/generative/lead_profiles.csv)

### [x] E-2. 외부 라이브러리 4종 선별

DrugBank 5.1.14 승인약물 참조표 2,845건 전체와 COCONUT·Enamine·ZINC20에서 각 10,000건의 고정 표본을 선별했다. COCONUT 738,793행, Enamine E10M 공개본의 온전한 구조 5,354,410행, ZINC20 재고 분류 A·B 및 반응성 C의 226,985개 ID가 각각의 표집 범위다. Enamine의 다른 형식 데이터는 원본 끝까지 검사해 제외했다. 원래 ChEMBL의 두 모델과 선발 기준을 적용하자 네 자료에서 각각 **33·24·85·98개** 모구조가 통과했다. 자료 간 중복을 제거한 통과 모구조 238개 중 ChEMBL 37과 E-1 생성물에 없던 것은 186개였다. [출처와 표집 기록](experiment/external_libraries/sources/sources_manifest.json) · [승인약물 출처](experiment/external_libraries/approved/source_manifest.json) · [중복 제거 결과](experiment/external_libraries/added_coverage.csv)

### [x] E-3. 라이브러리 간 구조 다양성과 예측 활성 비교

여섯 라이브러리의 선발 전후 골격 수, ChEMBL 37 미등재 골격 비율, 모구조 1,000개당 기대 골격 수와 RF 활성 예측 분포를 한 장에 정리했다. 외부 4개 자료가 추가한 골격은 선발 전 14,076개, 선발 후 **102개**였다. Enamine 표본은 같은 수의 모구조에서 기대 골격이 978.9개로 가장 많았고, 승인약물 통과 골격 20개는 모두 기존 ChEMBL에 있었다. [비교 그림](experiment/external_libraries/library_comparison.png) · [여섯 집합 비교표](experiment/external_libraries/comparison.csv) · [추가 통과 골격 대표 목록](experiment/external_libraries/new_scaffold_leaders.csv)

---

## F. 도킹 — 실패를 살리는 법

두 구조를 함께 평가한 선행 실험에서는 9J8D / iclepertin의 1위 자세가 3.767 Å, 8WFJ / ALX-5407이 1.520 Å였다. 두 구조 모두 2 Å 이내여야 한다는 당시 기준에 미달해 그 실험은 재도킹에서 종료됐다. [구조별 판정](experiment/docking_validation_followup/structural_summary.csv)

### [x] F-1. 8WFJ에서 실측 대조군의 억제력 순서 검증

자세 재현 결과를 근거로 8WFJ를 선택했다. 새 도킹 전에 같은 사람 JAR 세포 실험의 강·약활성 두 짝과 점수 기준을 고정했다. 대조군 4개를 GNINA로 도킹해 각 10개씩 40개 자세를 얻었다. 1위 자세의 CNNaffinity는 네 강·약 비교 중 두 개를 맞혔다(**AUROC 0.50**). 원래 지정한 짝에서는 **1/2**가 맞았고, 약활성 CHEMBL2324484(661 nM)가 네 분자 중 최고점을 받았다. [실행 전 판정 규칙](experiment/docking_8wfj/protocol.json) · [대조군 비교 그림](experiment/docking_8wfj/validation.png)

AUROC ≥ 0.75와 짝별 2/2 적중 기준에 미달해 후보 도킹은 **0건**으로 종료했다. 네 대조군의 병렬 실행 구간은 52분 38초였으며 약 17분의 가상머신 지연이 포함됐다. [분자별 실행 기록](experiment/docking_8wfj/gnina_runs.json) · [후보 단계 판정](experiment/docking_8wfj/summary.json)

### [x] F-2. 두 번째 도킹 엔진으로 합의

8WFJ에서 AutoDock Vina 1.2.7로 ALX-5407과 기측정 대조군 4개를 도킹했다. 실험 리간드의 1위 자세 오차는 Vina **1.449 Å**, 기존 GNINA **1.520 Å**였다. 두 엔진은 대조군 네 개에 같은 순위를 매겼고(Spearman 1.00), 약활성 CHEMBL2324484를 모두 1위에 놓았다. Vina·GNINA·합의 순위 모두 **AUROC 0.50, 지정 짝 1/2 적중**으로 기준에 미달했다. 이번 단계의 미측정 후보 도킹은 0건이다. [사전 판정 기준](experiment/docking_engine_comparison/protocol.json) · [재도킹·순위 비교 그림](experiment/docking_engine_comparison/comparison.png) · [분자별 원점수](experiment/docking_engine_comparison/control_scores.csv)

### [x] F-3. 앙상블 도킹 적용 여부 검증 · 9J8D 재도킹에서 종료

9J8D에서 Vina는 iclepertin의 실험 자세를 2위(1.165 Å)와 9위(1.613 Å)에서 재현했다. 1위 자세의 오차는 **5.985 Å**였고, 2위와의 에너지 차이는 **0.017 kcal/mol**이었다. 같은 2.0 Å 기준으로 8WFJ의 1위 자세는 두 엔진 모두 통과했고, 9J8D의 1위는 둘 다 기준을 초과했다. 사전에 정한 순서에 따라 9J8D 대조군·후보의 추가 도킹은 0건이며 두 구조를 합친 활성 순위는 산출하지 않았다. [도킹 전 기준](experiment/docking_ensemble/protocol.json) · [두 구조의 재도킹 비교](experiment/docking_ensemble/comparison.png) · [대조군 실행 여부](experiment/docking_ensemble/control_decisions.csv)

---

## 우선순위

| 순위 | 항목 | 효과 | 비용 |
|---|---|---|---|
| 1 | **A-1** 순위·분류 지표 재평가 (완료) | 상위 3개 농축과 문헌 간 변동을 정량화 | 수십 분 |
| 2 | **D-0** GlyT2 모델 + 선택성 산점도 (완료) | 24,962개 예측 및 실측 방향 검증 | 2~3h |
| 3 | **C-1** 회고적 농축 검증 (완료) | 두 ChEMBL 배경에서 RF 점수와 전체 선발 규칙의 회수 성능 비교 | 2~3h |
| 4 | **B-1** ADMET-AI 41개 항목 전면 적용 (완료) | 통과 모구조 24,962개와 비토퍼틴의 약물성·독성 예측 비교 | [CPU 5분 14초](experiment/admet_full/predict_manifest.json) |
| 5 | **A-3** conformal 불확실성 (완료) | 세 후보의 활성 구간, 평가 골격별 포함률, 보정 골격 선택 민감도 | [검산 결과](experiment/conformal_uncertainty/coverage_summary.csv) |
| 6 | **E-1** REINVENT4 (완료) | 시드로 생성한 1,490개 고유 구조를 ChEMBL 37과 대조 | [실행 기록](experiment/generative/generation.json) |
| 7 | **F-1** 8WFJ 도킹 검증 (완료) | 실측 대조군 AUROC 0.50, 짝별 1/2 적중으로 후보 도킹 종료 | [대조군 4개 병렬 52분 38초](experiment/docking_8wfj/gnina_runs.json) |
| 8 | **B-2 / B-3** 추가 활성 예측 모델 (완료) | 두 모델을 같은 분할로 평가하고 통과 모구조 24,962개와 외부 특허 49개에 적용 | [성능표](experiment/model_comparison/metrics.csv) |
| 9 | **A-4** 반복 골격 분할 (완료) | 분할 10개에서 모델 40개를 재학습. 검증으로 고른 모델에서 기존 1위 후보가 7회 선두 | [반복 검증 결과](experiment/repeated_cv/metric_summary.csv) |
| 10 | **A-2 / A-5** 데이터 확장 (완료) | 분류용 5개, 정량 흡수 측정 186개, 보조 측정 구조 304개를 별도로 학습·검증 | [확장 전후 비교](experiment/data_expansion/expansion_results.png) |
| 11 | **C-2** 필터별 기여도 분석 (완료) | 외부 모구조 259만 개의 선발 조건과 24가지 적용 순서를 비교하고 두 검증 패널에서 활성 회수율을 확인 | [전수 및 회수 결과](experiment/filter_ablation/filter_ablation.png) |
| 12 | **E-2 / E-3** 라이브러리 간 구조 다양성 비교 (완료) | 외부 32,845건에서 ChEMBL 37·REINVENT에 없던 통과 골격 102개 확인 | [구조 다양성 비교 그림](experiment/external_libraries/library_comparison.png) |
| 13 | **B-6** LightGBM + RDKit 기술자 (완료) | 시험·특허에서 활성 오차를 평가하고 기존 세 후보의 순위를 검증 | [평가 결과](experiment/model_comparison/b6/metrics.csv) |
| 14 | **B-5** 후보의 합성 접근성 비교 (완료) | 두 신경망과 SAscore로 선발 조건별 후보와 골격 수를 비교하고 저자 시험 자료로 경로 탐색 예측을 검증 | [결과 그림](experiment/synthetic_accessibility/accessibility.png) |
| 15 | **F-2** 두 번째 도킹 엔진으로 대조군 검증 (완료) | 8WFJ에서 두 엔진의 대조군 순위가 일치했지만 실측 강·약 구별은 모두 AUROC 0.50, 지정 짝 1/2 | [Vina 5개 병렬 109.83초](experiment/docking_engine_comparison/engine_manifest.json) |
| 16 | **F-3** 두 수용체 구조 비교 (판정 완료) | 9J8D에서 1위 자세가 기준을 초과해 앙상블 평가 종료. 실험에 가까운 자세는 Vina 2위에 위치 | [두 구조·두 엔진의 판정표](experiment/docking_ensemble/structural_summary.csv) |

**1~5번만 수행해도 배점 1·2번과 보고서 필수항목 2·3번이 전부 메워진다.**

---

## 선행 작업

### [ ] 저장소 정리 (새 실험 시작 전)

```
?? experiment/docking_validation_followup/   ?? experiment/feedback/
?? experiment/followup/                      ?? experiment/week1_diversity/
?? experiment/week2_validation/              ?? experiment/week3_docking/
```

최근 3주치 작업 6개 폴더가 전부 untracked이고 GitHub 원격도 없다.
새 실험을 시작하기 전에 커밋하고 원격을 연결한다.
push 전에 100 MB 초과 파일이 추적되지 않았는지 확인한다
(`chembl_37_chemreps.txt.gz` 292 MB는 `experiment/full_library/.gitignore`로 이미 제외됨).

---

## 보고서 구성과 그림 배치

본문 11pt, 과제 분량 상한 20쪽. **집필 지시의 정본은 [`skill/epp-glyt1-report/SKILL.md`](skill/epp-glyt1-report/SKILL.md)이고 절별 원자료는 [`references/evidence.md`](skill/epp-glyt1-report/references/evidence.md)에 있다.** 아래는 현재 확정된 절 구성이다. 11월 계획의 6쪽·그림 4장 배치는 더 이상 쓰지 않는다.

| 절 | 독자가 확인할 내용 | 주 그림·표 |
|---|---|---|
| 1 질환과 표적 | FECH 결핍 → PPIX 축적 → 글리신 공급 → GlyT1의 사슬. 비토퍼틴과 **다른 골격**을 찾는 연구임을 여기서 밝힌다. | 표 1 |
| 2 모델 선택과 검증 | 골격 분할 213/46/46, 검증 MAE RF 0.781 / Chemprop 0.786, 시험 0.981 / 1.063. 어느 모델을 어디에 썼는지. | 그림 1·2 |
| 3 ChEMBL 전수 선별 | 2,921,148 ID → 점수 2,897,798 → 물성 통과 24,962 → 고정 ADMET 996. 활성 우선 갈래와 ADMET 갈래를 구분. | 그림 3 |
| 4 추가 화학 공간 | REINVENT4 신규 골격 217개, 외부 라이브러리 추가 102개. 네 출발점 비교. | 그림 4 · 표 2 |
| 5 세 후보의 구조와 측정 순서 | **CHEMBL4931612 · CHEMBL4575765 · CHEMBL3717903**. 기준을 바꿨을 때 남는 후보. | 그림 5·6 |
| 6 선택성 | Δ = pIC₅₀(GlyT1) − pIC₅₀(GlyT2), 세 모델 이름을 본문에 밝힌다. 실측 대조 74쌍. | 그림 7 |
| 7 도킹 | 8WFJ RMSD 1.520 Å, 대조 AUROC 0.50. **실행 633건 / 통과 모분자와 겹치는 629개.** 기하 통과율 87.5%는 배경 77.9%와 같이 쓴다. | 표 3 |
| **8 방법의 한계** | 비토퍼틴 회수(상위 0.0775%) · 거리별 회수율(가장 큰 구간 AUROC 0.413 [0.336, 0.494]) · 적합 예측구간 16개 전부 문턱 통과 · 비토퍼틴이 우리 DILI 기준에서 탈락. **1쪽.** | 그림 8 |
| **9 질환 맥락** | 뇌 노출 역전(패널 68.1%가 비토퍼틴보다 높음, BBB<0.8 비용 0.048) · 피부 감작 4~6배 · 헴 경로 전부 E등급. **선언된 사후 주석, 1쪽.** | 그림 9 |

8·9절이 새로 들어갔으므로 1~7절의 중복 설명을 줄여 분량을 맞춘다. 새 절을 빼지 않는다.

저장된 계산 결과를 읽는 기본 설정으로 새 커널에서 노트북의 코드 셀 51개를 모두 실행했다. 3.1절에서는 W13 전수 Ro5·골격별 상한·대표 골격·직렬 및 2작업자 실측을 확인했다. 2절은 분자별 예측에서 골격 분할과 문헌별 검증 오차를 다시 계산한다. 3절은 통과 모분자에서 대표 세 ID를 다시 뽑고, 비교표의 예측값을 표적별 활성·ADMET 원자료와 대조한다. [전수 탐색 노트북](experiment/full_library/whole_release.ipynb)

## 12월 추가 실험 (2026-12-01 ~ 12-07)

전부 **선언된 사후 분석**이며 후보 순위도 선별 기준도 바꾸지 않았다. 판정 기준을 자료보다 먼저 동결하고 SHA-256을 남긴 것이 넷이다.

| 실험 | 결론 | 성격 |
|---|---|---|
| [엇갈림 패널 도킹](experiment/docking_8wfj_disagreement/README.md) | 기하 통과 35/40 (87.5%)이지만 배경 459/589 (77.9%)와 **구분되지 않음** (P(≥35) = 9.7%). 기준이 무의미하지도 않음(130/589 탈락). | 부정 |
| [비토퍼틴 양성 대조](experiment/positive_control_bitopertin/README.md) | 학습에 없는 비토퍼틴을 2,897,798개 중 **2,246등(상위 0.0775%)** 으로 회수. 단 학습 최근접 0.519로 후보(0.306~0.329)와 거리가 다름. | 긍정 (조건부) |
| [적합 예측구간](experiment/conformal_uncertainty/README.md) | 현재 후보 **16개 구간 전부가 활성 문턱 6.5를 가로지름.** 모델 불일치(1.206)가 구간 폭(3.211)의 1/3. | 부정 |
| [FECH 비의도적 억제](experiment/fech_offtarget/README.md) | 최종 후보·도킹 전부 E등급. 통과 모분자에서 B 1 · C 31 · D 3. 1차 적중률 사전값 3.27%. | 중립 |
| [헴 경로 7개 효소](experiment/heme_pathway/README.md) | 방향 라벨을 먼저 동결. 후보·도킹 전부 E. 통과 모분자 A 2건, 둘 다 PPIX **감소** 방향·85~87 μM. 증가 방향 A·B·D 0건. 제공처가 바뀌면 "없음"이 바뀜. | 중립 |
| [뇌 노출](experiment/brain_exposure/README.md) | EPP는 말초 질환인데 패널 **68.1%가 비토퍼틴보다 BBB 높음.** BBB<0.8 비용은 **0.048 pIC₅₀**(시험 MAE의 4.9%). 대안 패널로만 제시. | 실행 가능 |
| [이상반응 프로파일](experiment/adr_profile/README.md) | 피부 감작이 비토퍼틴의 **4~6배**(EPP 주증상). DILI는 후보가 유리. **비토퍼틴이 우리 고정 기준에서 DILI 0.963으로 탈락**(통과율 6.3%). | 혼합 |
| [알려진 활성 회수](experiment/retrospective_enrichment/README.md) | EF@1% 27.1배지만 AUROC 0.588. 상위 1% 적중 19개 중 18개가 학습과 가까운 쪽. 고정 게이트는 활성 70개 중 2개만 남김. | 혼합 |
| [y-무작위화](experiment/y_randomization/README.md) | 학습 라벨을 섞은 모델 500개 중 시험 MAE 0.981과 순위 상관 0.881을 따라온 것은 **0개**(p = 0.002). 그러나 검증 MAE는 42개(p = 0.086), 회수 AUROC 0.588은 **133개**(p = 0.267)가 따라왔다. | **긍정 (조건부)** |
| [학습 곡선](experiment/learning_curve/README.md) | 213개에서도 곡선이 내려가는 중. 같은 분자 86개에서 골격 43개 1.178 대 31개 1.357 — **차이 0.179**는 분자 85개를 더 모아 얻은 개선(0.091)의 두 배. 모자란 것은 측정이 아니라 골격. | 실행 가능 |
| [부분구조 기여](experiment/substructure_attribution/README.md) | 비트를 하나씩 꺼서 쟀다. 학습에 없는 비트의 기여는 **정확히 0**. 후보의 조각은 85~90%가 학습에 있어 **낯선 것은 조각이 아니라 조합**. 점수를 올린 기여의 **43~49%가 흔한 조각**(네 분자 1·2위가 모두 탄소와 카보닐). **빈 지문 예측 6.798 > 문턱 6.5** — 활성 기준이 전수의 97.4%를 통과시킨 이유. | 혼합 (설명력 큼) |
| [Chemprop 복제](experiment/chemprop_replication/README.md) | 같은 치환 500개(짝 확인 8.9e-16)와 같은 축소 250회를 두 번째 모델에. **시험 MAE는 두 모델 다 0/500(p = 0.002)** — 구조를 읽는다는 결론은 재현된다. **선별은 재현되지 않는다** — 상위 1%에서 RF 활성 19개(p = 0.006) 대 Chemprop **1개**(p = 0.090), AUROC 0.413. 사후로 드러난 바닥: 시험 46개에서 **중원자수만 세면 순위상관 0.776**이고 Chemprop의 0.730은 그 아래, 자료를 늘려도 평평하다. | 혼합 (경고 큼) |
| [기준별 선별 근거](experiment/gate_justification/README.md) | 네 기준 중 **학습 유사도 하한이 97.97%**를 거름. 그 하한 0.30은 학습 213개의 LOO 최근접 5백분위 0.631의 절반 이하이고, 자료에서 유도했다면 후보 3개가 모두 탈락. 비토퍼틴 조건의 고유 기여는 **6개**. Lipinski 단계는 0개 제거. | 부정 |
| [거리별 회수율](experiment/recovery_by_distance/README.md) | 출처와 학습 거리가 **완전히 교락.** 거리를 고정하면 가장 큰 구간 AUROC **0.413 [0.336, 0.494]** — 구간 전체가 0.5 아래. 원래의 0.917은 *가까운 활성*과 *먼 배경*을 가른 값. | 부정 (가장 중요) |

## 보강 이후 — skill / report  *(완료)*

**2026-12-06 기준 완료.** `skill/epp-glyt1-report/`에 SKILL.md · references/evidence.md · scripts/check_evidence.py가 있고, 등록본 두 곳(`.opencode/skills/`, `.agents/skills/`)과 동기화되어 있다. 아래는 당시 설계 의도의 기록이다.

- `skill/`은 README 요약이 아니라 **분량 제약이 걸린 집필 지시서**여야 한다.
  현재 README 53 KB를 그대로 입력하면 solar pro4는 반드시 장황하게 쓴다
  (과제 문서가 지적한 *"AI에 제약없이 글을 작성시키면 분량이 늘어나는 문제"*가 그대로 재현된다).
- 구성안: `SKILL.md`(섹션별 최대 분량·금지사항·문체 규칙) · `facts.md`(숫자만, 10 KB 이하) ·
  `figures.md`(파일경로 + 캡션 + 배치) · `report_template.md` · `generate_report.py`(docx 11pt 고정).
- 보고서 **최대 20장**, 동점 시 **짧은 쪽에 가산점**. 본문 11pt 고정.
- 부정적 결과(LOO에서 중앙값 baseline 우세, 도킹 사전 기준 미달)는 **유지한다.**
  deliverable에 "한계 설명"이 명시돼 있다. 다만 결론을 압도하지 않도록 SKILL.md에서 비중을 강제한다 —
  결론·후보 구조 1.5쪽, 한계는 마지막 0.5쪽 불릿.
