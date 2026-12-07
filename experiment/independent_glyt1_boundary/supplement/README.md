**사람 GlyT1의 글리신 흡수 억제를 측정한 두 논문에서 기존 자료와 겹치지 않는 모분자는 사르코신 1개였고, 별도 특허에서 추가한 모분자 167개는 모두 학습 구조와의 유사도가 0.51을 넘었다. 이들 출처에는 유사도 0.30 바로 양쪽을 비교할 표본이 없었다.**

## 사람 GlyT1 실측 대조

Li 등은 HEK-293F 세포에 사람 GlyT1을 발현시켜 방사성 글리신 흡수를 측정했다. 그림 2g와 3f에서 야생형의 결과만 추출했다. Williams 등은 사람 JAR 세포가 원래 발현하는 GlyT1a의 방사성 글리신 흡수 억제를 측정했다. 같은 화합물이 두 문헌에 있어도 실험 조건별 값을 보존했다. [Li 등, 원문 그림 2·3](https://doi.org/10.1038/s41467-025-57613-z) · [Williams 등, 원논문](https://pubmed.ncbi.nlm.nih.gov/12963052/) · [다섯 측정과 구조](reference_uptake.csv)

| 문헌·측정 물질 | 야생형 IC₅₀ | 최근접 학습 유사도 | 평가에 사용한 방법 |
|---|---:|---:|---|
| Li 등(2025), 사르코신 | 96.81 µM | 0.167 | 신규 구조. 수송 기질이기도 한 경쟁 물질이다. |
| Li 등(2025), 이클레퍼틴 | 161.8 nM | 1.000 | 개발 자료의 CHEMBL5314576과 같은 모분자. 외부 오차 집계에서 제외했다. |
| Williams 등(2003), 사르코신 | 37.5 µM | 0.167 | 같은 모분자의 별도 측정. 독립 구조 수는 여전히 1개다. |
| Williams 등(2003), ALX-5407 | 2.8 nM | 0.403 | 선행 자료에 같은 연결성이 있어 제외했다. |
| Williams 등(2003), Org-24598 | 6.9 nM | 0.351 | 개발 자료에 같은 연결성이 있어 제외했다. |

사르코신은 두 실험 모두에서 활성 기준인 316 nM보다 높은 농도가 필요했다. 고정 RF는 같은 구조의 pIC₅₀를 7.080으로 예측했고 관측값은 4.014와 4.426이었다. 이 한 물질은 먼 구조에서 큰 예측 오차가 생길 수 있음을 보여준다. 두 측정의 2.58배 차이에는 세포·수송체 발현·측정 조건이 함께 달라진 영향이 있을 수 있다. [2025년 측정과 모델 대조](Li2025/scored.csv) · [2003년 측정과 모델 대조](JAR2003/scored.csv) · [연결성 제외 판정](JAR2003/eligibility.csv)

## Albany 특허의 같은 연구 계열에서 추가한 구조

US9045445B2의 표 1에는 화합물 번호·화학명·구조 그림·분석 결과가, 표 2에는 같은 번호의 GlyT1·GlyT2 IC₅₀가 있다. GlyT1 열은 사람 JAR 세포에서 [¹⁴C]글리신 흡수를 9개 농도의 반응곡선으로 측정한 값이다. 번호로 두 표를 연결해 정확한 GlyT1 IC₅₀만 대조했다. 특허 발명가들이 같은 계열을 2013년과 2016년에 논문으로 발표했고, 그 두 논문은 기존 모델 개발에 각각 24개와 31개 구조를 제공했다. 이 특허는 **같은 연구 계열 안에서의 보조 평가**다. [미국 특허 표 1~2](https://patents.google.com/patent/US9045445B2/en#TABLE-US-00001) · [국제공개 WO2011153359A1](https://patents.google.com/patent/WO2011153359A1/en) · [2013년 연구](https://pubmed.ncbi.nlm.nih.gov/23380375/) · [2016년 연구](https://pubmed.ncbi.nlm.nih.gov/27559615/)

| 문헌 확인·중복 처리 | 남은 구조 기록 | 확인 내용 |
|---|---:|---|
| 표 1 구조 예시 | 285 | 284·285번은 표 2의 흡수 측정값이 없다. |
| 표 2에 정확한 GlyT1 IC₅₀가 있는 예시 | 283 | 1~283번 모두 nM로 기록됐다. |
| 화학명 변환·보고된 질량까지 일치 | 210 | OPSIN이 구조명을 해석하지 못한 11개, 확인 가능한 양이온 질량이 없는 5개, [M+H]⁺의 계산값과 0.55 Da 넘게 차이 난 57개를 제외했다. |
| 이번에 평가한 고유 모분자 | 167 | 기존 자료와 연결성이 겹치는 37행, 남은 집합 안에서 중복되는 6행을 제외했다. |

구조 확인에는 원문의 화학명에서 줄바꿈용 공백과 염산염 접미사만 제거하고 OPSIN 2.10.0으로 변환한 구조를 사용했다. 정수 단위로 보고한 양이온 질량과 자유형에서 계산한 단일동위원소 [M+H]⁺가 일치하는 예시에 한정했다. 이 검사는 위치·입체 이성질체를 구별하지 못하고, 다른 동위원소 피크를 보고한 올바른 구조도 제외할 수 있다. 원문 그림 주소, 이름, OPSIN 출력, 계산·보고 질량, 제외 사유는 모든 예시에 남겼다. [구조·측정 감사표](patent_example_audit.csv) · [검증된 210건](patent_uptake.csv) · [OPSIN 배포판](https://github.com/dan2097/opsin/releases/tag/opsin-2.10.0)

167개 모분자의 최근접 학습 지문 유사도는 **0.518~1.000**이었고 Murcko 골격은 26개였다. 이 범위에서 RF와 Chemprop의 MAE는 각각 0.547, 0.592 pIC₅₀였다. 0.20 이상 0.40 미만의 구조는 없었다. [구간별 모분자 수와 오차](by_source_and_band.csv)

## 원자료와 재현

저장한 파일의 원본 바이트는 [Google Patents 원문 HTML](US9045445B2.html.gz), [PMC BioC 원문](li_2025_bioc.json.gz), [PubMed 메타데이터·초록](jar_2003_pubmed.xml.gz), [PubChem CID별 구조](reference_pubchem.json)에서 확인할 수 있다. 다음 명령은 프로젝트 루트에서 실행하며, 원자료의 SHA-256을 확인한 뒤 결과 CSV를 다시 만든다.

```powershell
python -X utf8 experiment/independent_glyt1_boundary/supplement/curate_references.py
python -X utf8 experiment/independent_glyt1_boundary/supplement/curate_patent.py
```

특허의 구조명 변환까지 반복하려면 두 번째 명령에 `--opsin-jar <opsin-cli-2.10.0-jar-with-dependencies.jar>`를 추가한다. 기본 실행은 저장된 [OPSIN 변환 결과](opsin_structures.csv)를 읽어 예시별 입력 이름을 다시 확인한다. [PMC 원자료 서비스](https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/PMC11897355/unicode) · [PubMed 원자료 서비스](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12963052&retmode=xml) · [PubChem 구조 원자료](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/1088,6604909,5311285,155259577/property/SMILES,InChIKey/JSON)
