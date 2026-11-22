# 기존 사람 GlyT1 측정 기록의 표적 교차점검

후보의 출처를 확인하는 과정에서 ChEMBL 표적 ID가 다른 단백질로 지정된 사람 GlyT1 실험을 발견했다. 예를 들어 CHEMBL5731811의 표적 주석은 CHEMBL2375207이지만, 실험 설명과 원 특허는 사람 GlyT1c를 발현한 CHO 세포막에서의 방사성 리간드 결합을 기술한다. [ChEMBL 실험 기록](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL5731811.json) · [원 특허](https://patents.google.com/patent/US9656955B2/en)

ChEMBL 37의 모든 표적을 대상으로 실험 설명에서 GlyT1·SLC6A9 표기 변형, UniProt 번호, glycine과 transport·uptake의 근접 표현을 검색했다. 원본 327개 설명과 검색식·주소는 `assay_search.csv.gz`, `assay_search_manifest.json`에 있다. CHEMBL2337 외의 표적에 연결된 240개 실험의 판정과 근거는 `reviewed_assays.csv`에 있다. 사람 표적을 직접 측정했거나 해당 화합물의 사람 GlyT1 실측 활성을 사용한 비율이 있는 11개 실험을 확인했다. 다른 생물종·표적·측정 항목은 225개였고, 단백질 아형이나 종을 확인할 수 없는 4개는 판정을 유보했다. 설명에 단서가 없는 실험과 ChEMBL 미수록 연구는 이 검색의 범위 밖이다.

후보 선발 시 `extra_glyt1_activities.csv.gz`의 화합물 ID와 표준화한 구조를 기존 측정 목록에 추가한다. 파일에는 2,685건의 측정 기록과 고유 화합물 ID 935개가 있으며 이 중 888개 ID가 원래 표적 ID 조회에 없었다. 실험별 집계는 `confirmed_assay_counts.csv`에 있다. 결합·수송·파생 비율을 모두 선행 측정의 근거로만 쓰고, 기존 pIC₅₀ 학습 자료와 모델은 별도로 유지한다.

동봉된 스냅샷의 판정표·집계표는 이 폴더에서 다음 명령으로 재생성한다.

```sh
python classify_assays.py
python fetch_review.py summarize
```

동일 릴리스에서 원천 데이터를 다시 조회할 때는 `python fetch_review.py assays`, `python classify_assays.py`, `python fetch_review.py activities`, `python fetch_review.py summarize` 순으로 실행한다. 문헌 ID·DOI·특허 번호는 `supporting_documents.json`에 저장했다.
