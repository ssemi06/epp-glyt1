**사람 GlyT1 글리신 흡수 IC₅₀가 측정된 모분자 183개로 원래 모델을 점검했다. 학습 유사도 0.30 양쪽을 같은 실험에서 비교할 수 있었던 자료는 두 건이며, 이 자료로 최적 하한을 정하기는 어렵다.**

학습 분자와의 유사도 0.30은 ChEMBL 전수 선별에서 바로 앞 단계의 97.97%를 제외한 기준이다. 지금까지 골격 분할 검증·시험 92개 중 하한 미만이 1개뿐이었다. 이번에는 원래 모델 개발용 305개와 앞서 사용한 외부 특허 검증군(활성 46개·경계 아래 3개)을 제외하고, **동일 어세이의 실측값이 경계 양쪽에 있는지** 확인했다. [원래 기준 감사](../gate_justification/README.md) · [구간별 원자료](by_source_and_band.csv) · [두 실험 비교 그림](boundary_comparison.png)

### 같은 실험에서 본 예측 오차

표의 아래쪽은 최근접 학습 유사도 0.20 이상 0.30 미만, 위쪽은 0.30 이상 0.40 미만이다. 값은 예측 pIC₅₀와 실측 pIC₅₀의 평균절대오차(MAE)다. 1.0 차이는 IC₅₀의 열 배 차이에 해당한다.

| 출처·어세이 | 아래 / 위 모분자 | RF MAE 아래 / 위 | Chemprop MAE 아래 / 위 | 실측 활성 아래 / 위 |
|---|---:|---:|---:|---:|
| Boehringer Ingelheim 특허 · 사람 SK-N-MC 세포 | 106 / 2 | 0.547 / 0.390 | 0.530 / 0.534 | 103 / 2 |
| Varnes 등 · 사람 GlyT1 발현 CHO 세포 | 10 / 26 | 0.851 / 0.698 | 1.128 / 0.925 | 4 / 3 |

CHO 실험에서는 하한 위에서 두 모델의 평균 오차가 작았다. SK-N-MC 실험은 하한 위에 분자가 두 개뿐이다. 모든 출처를 단순히 합치면 아래 119개·위 29개에서 RF MAE가 0.592·0.710, Chemprop MAE가 0.602·0.906이었다. 아래쪽 119개 가운데 106개가 한 특허에서 왔고, 위쪽 29개 가운데 26개는 CHO 실험에서 왔다. 실측 활성이 확인된 비율도 109/119와 6/29로 달랐다(활성 경계 pIC₅₀ ≥ 6.5). 합산 오차에는 유사도 외에 출처, 화학계열, 실측 효력 분포의 차이가 들어 있다. [분자별 실측·예측·최근접 학습 분자 ID](scored.csv)

### 출처와 독립성

| 자료 | 고유 모분자 | 측정 맥락 |
|---|---:|---|
| [US9233953B2 원특허](https://patents.google.com/patent/US9233953B2/en) | 134 | 사람 SK-N-MC 세포의 글리신 흡수. 같은 발명인 WO2015055698A1, BindingDB 기록과 PubChem 재수록은 한 출처로 셌다. |
| [Varnes 등, 2010](https://doi.org/10.1016/j.bmcl.2010.06.085) | 38 | 사람 재조합 GlyT1의 CHO 세포 방사성 글리신 흡수. 개발 자료의 별도 문헌 CHEMBL4219104와 J. G. Varnes 등 저자가 겹친다. [개발 문헌](https://pubmed.ncbi.nlm.nih.gov/29486970/) |
| [Terui 등, 2008](https://doi.org/10.1016/j.bmcl.2008.10.104) | 10 | 사람 T98G 세포의 고리형 펩티드 흡수 억제. 이번 자료의 10개 모두 학습 유사도 0.30 미만이다. |
| [Boulay 등, 2008](https://doi.org/10.1016/j.pbb.2008.06.009) | 1 | SSR-103800의 사람 SK-N-MC 세포 글리신 흡수 억제. 논문 표 1의 2.0 ± 0.4 nM 중 중심값을 사용했다. |

네 자료는 과거 **별도의 확장 모델을 학습**할 때 사용했다. 이번 평가는 이 측정 자료를 학습하지 않은 **원래 213개 학습 분자의 동결 RF·Chemprop 체크포인트**에만 해당한다. 신규로 확보한 실험 데이터 수를 보관 자료 183개로 늘려 세지 않는다. 같은 연구자나 기업의 연구 프로그램 간 독립성까지 보장하지 못한다. 개발 분자 목록에는 EUbOPEN 약리 자료를 경유한 이클레르틴(CHEMBL5314576)도 포함되어 있다. [원래 분할](../model_results/splits.csv) · [확장 자료의 선행 용도](../data_expansion/protocol.json) · [ChEMBL 원문 식별자](chembl_documents.json)

1. 보관된 원천 후보 218개 중 원자료 정제에서 정확한 IC₅₀, 사람 글리신 흡수, 구조 확인 조건을 통과한 186개를 가져왔다. 검출 한계만 제시된 값, 특허가 저용해도를 경고한 값, 해석할 입체배치가 불명확한 예시는 앞 단계에서 제외했다. [218개 원천 감사표](../data_expansion/uptake_audit.csv)
2. 305개와 기존 검증 특허의 분자 ID·별칭, 입체를 무시한 표준화 모분자, 어세이·문헌 번호를 대조했다. 검증 특허에서는 기존 판정군 49개 외에도 같은 문헌에 속한 원래 측정 행들의 연결성을 보호했다. ChEMBL 문헌 레코드의 PMID·DOI·특허 번호를 대조했고, 보관 186개 중 이 조건에서 추가 탈락한 행은 0개였다. 같은 모분자 연결성으로 묶인 3개 행은 모두 제외해 한 입체이성질체의 활성을 임의로 대표시키는 일을 피했다. [판정 원장](eligibility.csv)
3. 기존 구현으로 반경 2·2,048비트 비키랄 Morgan 지문과 학습 213개에 대한 최대 Tanimoto를 계산했다. 정확한 IC₅₀(nM)로부터 pIC₅₀ = 9 − log₁₀(IC₅₀/nM)를 산출했다. 모델 및 프로토콜 체크섬을 검증한 뒤 추론만 수행했다. 가까운 경계 구간과 그 밖의 구간을 모두 표에 보존했다. [결과·입력 체크섬](summary.json) · [평가 규칙](protocol.json)

### 새로 조사한 문헌과 특허

별도 수집한 Albany 특허 US9045445B2는 개발 자료의 Cioffi 등과 연구자·화학계열이 겹쳐 **같은 프로그램 안의 보조 비교**로 분리했다. 구조·정량값을 확인한 210개 중 기존 모분자와 겹친 37개, 중복 연결성 6개를 제외한 167개는 **모두 0.40 이상**이었다. 이 특허로 경계 양쪽의 오차를 비교할 수 없다. 별도로 검토한 사람 세포 문헌의 표준물질은 같은 분자의 다른 실험값과 기존 모델 분자 중복을 추적했다. 한 문헌이 여러 데이터베이스에 등재되거나, 두 논문이 같은 표준물질을 측정한 경우 이를 새 모분자로 중복 집계하지 않는다. [특허 측정표](supplement/patent_uptake.csv) · [특허 모델 결과](supplement/summary.json) · [참고 문헌의 실측값](supplement/reference_uptake.csv) · [자료 출처와 선정](supplement/README.md)

2025년 Li 등의 HEK293F 실험에서는 이클레르틴의 모분자가 기존 305개와 겹쳤다. 겹치지 않은 사르코신의 학습 유사도는 0.167이었고 실측 IC₅₀는 96.81 µM였다. 2003년 JAR 세포 연구에서도 기존 구조를 제외하면 사르코신 한 개였고 실측값은 37.5 µM였다. 두 연구는 동일 분자를 서로 다른 조건에서 측정했다. 인접 두 구간에 추가된 고유 분자는 0개다. [Li 등 문헌 원장](supplement/Li2025/eligibility.csv) · [JAR 문헌 원장](supplement/JAR2003/eligibility.csv) · [Li 등, 2025](https://doi.org/10.1038/s41467-025-57613-z) · [JAR 측정 원문](https://pubmed.ncbi.nlm.nih.gov/12963052/)

### 재현

프로젝트 루트에서 원래 모델의 [분석 환경](../requirements.txt)으로 실행한다. 선별 수치와 후보 순위는 이 평가의 입력이다. 실측값과 성능을 확인한 후 모델이나 기존 문턱을 조정하지 않았다.

```powershell
python -X utf8 experiment/independent_glyt1_boundary/analyze.py
python -X utf8 experiment/independent_glyt1_boundary/analyze.py --supplement experiment/independent_glyt1_boundary/supplement/patent_uptake.csv
python -X utf8 experiment/independent_glyt1_boundary/analyze.py --reference
```

보관 자료의 평가 구간을 정한 파일의 SHA-256은 `ddb3a328c61f3686a37d1eabef2ff1052747b1f8bddf710e934e449289783f64`다. [표준물질 별도 점검 규칙](reference_addendum.json)은 보관 자료의 결과 확인 후, 해당 문헌의 모델 예측 전에 기록했다. 원문 식별자는 2026-12-07에 받은 EBI 응답 바이트를 보존했으며 파일의 SHA-256은 `0a1d3b7a106bfff3e04cba9da2708eacebd757c45f1115c425e8b1e559b3297f`다. [ChEMBL 문헌 레코드 19개](https://www.ebi.ac.uk/chembl/api/data/document/set/CHEMBL1137132;CHEMBL1139036;CHEMBL1139093;CHEMBL1139759;CHEMBL1141019;CHEMBL1146043;CHEMBL1154006;CHEMBL1208781;CHEMBL1938298;CHEMBL2321762;CHEMBL3638740;CHEMBL3638939;CHEMBL4190397;CHEMBL4219040;CHEMBL4219104;CHEMBL4428077;CHEMBL4622900;CHEMBL5723379;CHEMBL5726247.json)
