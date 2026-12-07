**최종 후보 3개와 용해도 조건에서 제외된 특허 활성체 5개 모두, 확인한 공개 자료에서 실측 수용해도를 찾지 못했다.** 특허 활성체 5개는 사람 GlyT1 글리신 흡수 IC₅₀가 모두 100 nM 미만으로 보고됐다. 프로젝트가 용해도 하한을 10 µM로 정하면서 낮은 농도에서 작용하는 알려진 분자도 제외한 사례다. [분자별 예측값과 조회 결과](evidence.csv) · [원래 특허 실측 행](../retrospective_enrichment/heldout_replay.csv)

| 비교 대상 | 분자 수 | ESOL 예측 수용해도 | 실측 수용해도 | 사람 GlyT1 흡수 IC₅₀ |
|---|---:|---|---|---|
| 고정 ADMET 최종 후보 | 3 | 90.4~999 µM | 두 출처에서 확인 불가 | 조회한 ChEMBL 활동 기록에서 확인 불가 |
| 다른 물성 조건을 통과하고 ESOL만 미달한 외부 특허 활성체 | 5 | 0.195~2.31 µM | 두 출처에서 확인 불가 | 5개 모두 < 0.100 µM |

따라서 두 번째 집단에서 **10 µM 용해도 문턱의 선별 효과**는 실측 활성 자료와 비교할 수 있다. 반면 IC₅₀에는 상한만 있고 같은 배지에서 실제로 녹은 농도도 없어, 개별 분자의 용해도 예측 오차를 계산할 수 없다. 약물의 물성을 측정할 때는 실제 GlyT1 활성 시험에 쓰는 배지, pH, 화합물의 염 형태와 노출 시간을 함께 기록해야 두 값을 해석할 수 있다.

**공개 자료로 추가 검증한 결과.** Biogen pH 6.8 자료에서 10 µM 이상으로 보고된 1,826개 중 ESOL 단독은 81.4%, ADMET-AI 단독은 89.9%, 두 모델을 함께 요구하면 77.8%를 보존했다. 프로젝트 선별군에 속한 4개에는 같은 구조의 Biogen 측정값이 있었다. 최종 세 후보는 두 모델 모두 통과로 예측했고, 이들의 용해도를 직접 보고한 Biogen 기록은 없었다. [외부 자료 비교와 재현 방법](external_gate/README.md) · [결과 그림](external_gate/gate_comparison.png) · [후보별 최근접 측정 분자](analog_context/README.md)

ChEMBL 본 선별군에도 같은 질문을 적용했다. ESOL 단독 미달 16,888개 중 54개가 ADMET-AI의 용해도와 네 독성·대사 조건을 함께 통과했다. 골격 제한 후에는 순증 36개 분자와 23개 골격을 확보했고, 최종 세 후보와 순서는 유지됐다. [고정 RF 경로 재평가](chembl_rescue/README.md) · [추가 분자별 판정](chembl_rescue/additional_shortlist.csv)

### 대조한 자료

- Harvard Dataverse의 AqSolDB V1 원본 CSV 9,982행 전체를 프로젝트의 RDKit 모분자 표준화로 처리했다. 염을 제거하고 입체를 무시한 연결성으로도 8개에 일치하는 행은 0개였다. SMILES 표준화 실패 시 같은 행의 InChI를 확인했고, 연결성을 정하지 못한 행은 0개였다. 선별표에 있는 ADMET-AI의 `Solubility_AqSolDB`는 모델 예측이다. [실측 자료 원본](https://dataverse.harvard.edu/api/access/datafile/3407241?format=original) · [자료 구축 논문](https://doi.org/10.1038/s41597-019-0151-1)
- 2026-12-07 ChEMBL API에서 8개의 parent ID에 연결된 활동 행 전부를 받아 종말점·실험 설명을 확인했다. 최종 후보 3개에 10행, 특허 활성체 5개에 7행이 있었고, 수용해도를 정량한 행은 0개였다. 다른 표적의 EC₅₀나 검사액에 넣은 명목 농도는 용해도 측정값으로 취급할 수 없다. [실제 ChEMBL 질의](https://www.ebi.ac.uk/chembl/api/data/activity.json?parent_molecule_chembl_id__in=CHEMBL4575765%2CCHEMBL4931612%2CCHEMBL3717903%2CCHEMBL3643454%2CCHEMBL3643474%2CCHEMBL3643488%2CCHEMBL3646006%2CCHEMBL3668280&limit=1000) · [보관된 응답](source/chembl_activities.json)

프로젝트 루트에서 `python -X utf8 experiment/solubility_evidence/check.py`를 실행하면 저장한 두 원본의 SHA-256을 검증한 뒤 분자별 표와 집계를 다시 만든다. [원본 체크섬·집계](summary.json)
