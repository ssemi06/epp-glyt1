# FECH 결핍형 EPP의 후보 단백질 두 개

이 과제는 페로킬라테이스(FECH) 기능 저하로 적혈구계에 유리 프로토포르피린 IX(PPIX)가 축적되는 적혈구생성 프로토포르피린증(EPP)을 대상으로 한다. 같은 축적 현상을 줄이는 방법으로 글리신 공급을 줄이는 경로와 PPIX가 헴으로 전환되는 기능을 회복하는 경로를 비교했다. [환자 유전학 연구](https://pubmed.ncbi.nlm.nih.gov/9585598/) · [사람 FECH의 기능](https://www.uniprot.org/uniprotkb/P22830/entry)

| 질병·하위유형 | 사람 단백질·역할 | 조절 방향 | 근거 종류와 원문 | 구조 ID·상태 |
|---|---|---|---|---|
| FECH 결핍형 EPP | **GlyT1 (SLC6A9)** · 적혈구 전구세포로 헴 합성에 필요한 글리신을 수송 | **글리신 흡수 억제** → PPIX 생성 감소 | [환자 유래 적혈모세포에서 비토퍼틴으로 PPIX 감소](https://pubmed.ncbi.nlm.nih.gov/40663422/) · [EPP 환자 무작위 위약 대조 2상 AURORA](https://pubmed.ncbi.nlm.nih.gov/41390126/) | 야생형, 안쪽을 향한 구조, 억제제 ALX-5407 결합, cryo-EM 3.35 Å. [PDB 8WFJ](https://www.rcsb.org/structure/8WFJ) |
| FECH 결핍형 EPP | **페로킬라테이스 (FECH)** · 미토콘드리아에서 PPIX에 Fe²⁺를 넣어 헴을 합성 | **기능성 FECH 발현·효소 기능 회복** → 축적된 PPIX의 헴 전환 촉진 | [환자의 FECH 유전적 결함 분석](https://pubmed.ncbi.nlm.nih.gov/9585598/) · [환자 유래 적혈모세포의 스플라이싱 교정과 PPIX 감소](https://pubmed.ncbi.nlm.nih.gov/24680888/) | E343K 변이, 기질 PPIX 결합, X선 결정구조 2.50 Å. [PDB 2HRE](https://www.rcsb.org/structure/2HRE) |

**GlyT1을 선별 표적으로 정한 이유.** 비토퍼틴은 AURORA에서 121일째 전혈 유리 PPIX의 기저치 대비 변화율을 위약 대비 낮췄다. 과제에서 정제한 ChEMBL 자료에는 사람 GlyT1 글리신 흡수 억제 IC₅₀가 있는 분자 305개가 있어, 같은 작용 방향을 pIC₅₀로 학습하고 후보의 측정 순서를 정할 수 있다. 이 모델이 예측하는 범위는 수송 억제까지다. 개별 후보가 적혈구계 PPIX를 낮추는지는 별도 측정이 필요하다. [AURORA의 평가변수와 결과](https://pubmed.ncbi.nlm.nih.gov/41390126/) · [ChEMBL 정제 집계](../data/curation_summary.json)

**FECH를 대안으로 둔 이유.** 특정 저발현 대립유전자를 가진 환자의 적혈모세포에서는 스플라이싱 교정으로 기능성 FECH mRNA가 증가하고 PPIX가 감소했다. 이는 발현 회복을 지지하는 세포 근거다. 2HRE는 기질 결합을 보여 주므로, 저분자에 의한 효소 활성 증가를 평가하려면 별도의 기능성 측정값이 필요하다. [환자 세포 연구](https://pubmed.ncbi.nlm.nih.gov/24680888/) · [2HRE 구조 기록](https://www.rcsb.org/structure/2HRE)

## 데이터베이스 대조

Open Targets 26.09에서 위 두 유전자만 지정하고 하위 질환의 간접 근거를 끈 채 직접 연관을 조회했다. 상염색체성 EPP 항목에서는 FECH에 유전 근거가 있었고, 상위 EPP 항목에서는 FECH와 SLC6A9가 모두 조회됐다. 상위 항목의 SLC6A9 근거 유형은 임상 약물 연구다. 질환 항목, 대상 유전자, 질의문과 응답을 함께 보관했다. [상염색체성 EPP](https://platform.opentargets.org/disease/MONDO_0019263/associations) · [상위 EPP](https://platform.opentargets.org/disease/MONDO_0001676/associations) · [실제 조회 기록](opentargets_associations.json)

UniProt의 사람 단백질 기록으로 수송체와 효소의 기능을 확인했다. NCI Thesaurus에서는 비토퍼틴의 물질 식별자와 FECH의 헴 합성 반응을 대조했다. [GlyT1 P48067](https://www.uniprot.org/uniprotkb/P48067/entry) · [FECH P22830](https://www.uniprot.org/uniprotkb/P22830/entry) · [NCI 비토퍼틴 C174879](https://api-evsrest.nci.nih.gov/api/v1/concept/ncit/C174879) · [NCI FECH C216134](https://api-evsrest.nci.nih.gov/api/v1/concept/ncit/C216134)
