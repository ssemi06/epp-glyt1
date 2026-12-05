# 두 후보의 사람 GlyT1 글리신 흡수 실측 대조

**CHEMBL4575765와 CHEMBL4545680의 실측 활성 순서는 미정이다.** 2026년 12월 3일 확인한 공개 기록과 과제 원자료에서 두 후보의 사람 GlyT1 글리신 흡수 IC₅₀를 찾지 못했다. 두 모델의 예측은 서로 반대다. pIC₅₀ 값이 클수록 더 강한 억제를 예측한다. [후보별 결과와 실측 입력표](두_후보_GlyT1_실측대조.xlsx) · [구조·측정 출처별 대조 결과](measurement_review.json)

| 후보 | RF 예측 pIC₅₀ | Chemprop 예측 pIC₅₀ | 해당 구조의 공개 실험 |
|---|---:|---:|---|
| CHEMBL4575765 · PubChem 53523837 | 7.770 | 7.151 | 미생물 관련 백분율 측정 6건 |
| CHEMBL4545680 · PubChem 244559 | 7.034 | 8.016 | DNA2 효소 실험 2건. 원특허 표 1의 C10(NSC 55521)은 두 DNA2 지표 모두 음성 표기 |

ChEMBL과 PubChem은 위 실험을 각각 같은 분자와 같은 실험명으로 수록했다. 두 데이터베이스의 중복을 제거한 수다. CHEMBL4545680의 ChEMBL 구조는 입체중심 하나가 미지정이다. PubChem의 별도 R·S 구조(CID 92159348·11253560)에서도 등록된 실험을 찾지 못했다. 실제 측정값에는 사용한 시료 로트의 입체형이나 조성을 함께 기록해야 한다. [첫 후보의 공개 실험](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/53523837/assaysummary/JSON) · [두 번째 후보의 공개 실험](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/244559/assaysummary/JSON) · [원특허 표 1, C10](https://patents.google.com/patent/US9932310B2/en)

**직접 조회·검산한 범위.** ChEMBL 37의 분자 및 모분자별 활성, PubChem 구조·실험, BindingDB의 사람 GlyT1(P48067) 응답 1,987행, Europe PMC의 후보 별칭·표적 검색을 확인했다. 과제에 보존된 측정 자료 8종에서도 그래프의 연결성과 표준화한 모분자의 InChIKey를 대조했다. 실제 GlyT1 기록이 있는 대조 분자 CHEMBL213394는 ChEMBL과 BindingDB 양쪽에서 같은 구조로 검출됐다. 공개 응답에서 판정에 사용한 필드, URL, 응답 해시를 보관했다. [조회 기록](public_sources_2026-12-03.json.gz) · [출처별 구조 일치 수와 대조 분자](measurement_review.json)

## 모델이 반대로 예측한 기존 실측쌍

골격 기준 시험 세트 46분자에 대해 저장된 RF·Chemprop 점수를 사용했다. 사람 GlyT1 글리신 흡수로 검토된 ChEMBL 원기록에서 등호가 붙은 IC₅₀(nM)를 읽고 분자별 pIC₅₀를 다시 계산했다. 같은 분자의 반복 기록은 원래 분석과 같이 로그 척도의 중앙값으로 합쳤다. 같은 실험 ID와 문헌 안에서만 분자를 짝지었다. 시험 분자가 들어 있는 실험 9개 중 6개에 두 분자 이상이 있었다. [실험 판독 방식](../../../data/assay_audit.csv) · [ChEMBL 측정행](../../../data/raw/glyt1_activities.json.gz) · [저장된 시험 예측](../../../model_results/predictions.csv)

| 동일 실험 기록 내 분자쌍 | 쌍 수 |
|---|---:|
| 전체 비교 | 183 |
| RF와 Chemprop이 반대 순서를 예측 | 76 |
| 이 중 RF 순서가 실측과 일치 | 40 |
| 이 중 Chemprop 순서가 실측과 일치 | 36 |
| 반대 순서이면서 두 모델의 예측 격차가 각각 이번 두 후보 이상 | 0 |

한 실험(CHEMBL862962)이 불일치 76쌍 중 54쌍을 차지했고, 이 실험에서는 Chemprop 32쌍, RF 22쌍이 맞았다. 나머지 실험에서는 RF 18쌍, Chemprop 4쌍이 맞았다. 분자쌍이 있는 실험 6개를 하나씩 제외해 다시 세면 2번은 Chemprop의 적중 수가 더 많아진다. CHEMBL4221489를 제외하면 RF 31쌍·Chemprop 35쌍, CHEMBL4429876을 제외하면 35쌍·36쌍이다. 한 분자가 여러 쌍에 반복되고 실험별 결과도 달랐다. 두 후보에서 보인 RF 0.736·Chemprop 0.865 pIC₅₀의 반대 방향 격차를 모두 충족한 대조쌍은 없어서, 이 집계로 두 후보의 실측 순서를 결정할 수 없다. [183쌍의 원측정값·activity ID·예측 차이](same_assay_pairs.csv) · [실험별 집계](measurement_review.json) · [CHEMBL862962의 원논문](https://doi.org/10.1016/j.bmcl.2006.05.017)

이번에 직접 실행한 항목은 공개 자료 조회, 구조 일치 검색, 같은 실험 안의 순위 검산이다. 모델 점수와 기존 분자의 실측값은 보존된 자료에서 읽었다. 두 후보에 대한 새 실험은 대기 상태다. 같은 조건의 농도–반응 결과가 확보되면 워크북의 **실측 입력** 시트에 시료 로트·입체형, 실험·조건 ID, 원자료 파일과 농도를 기록할 수 있다. 수식은 두 값의 보고 관계(등호 또는 상·하한)에서 식별되는 관측 순서를 표시한다. [비교 워크북](두_후보_GlyT1_실측대조.xlsx)

이 폴더에서 아래 명령으로 보관된 조회 결과와 과제 원자료를 다시 대조할 수 있다. 두 번째 명령은 새 이름으로 입력용 워크북을 만든다.

```powershell
python -B -X utf8 review.py --check
python -B -X utf8 workbook.py --output 작업용_두_후보.xlsx
```
