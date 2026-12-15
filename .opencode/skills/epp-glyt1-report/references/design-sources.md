# 설계에 참고한 자료

| 자료 | 이 과제에 반영한 판단 |
|---|---|
| W13 교수님 예시 `W13_학생실습_보고서예시포함/skill/screening-report/SKILL.md`, 수업 자료 `과제 설명/딥러닝.txt`와 W13 실습 슬라이드 | 먼저 단계별 수와 실제 후보 행을 대조한다. 필수 원자료가 부족하면 경로를 밝힌다. 새 Solar 세션에서 수치·ID를 다시 얻고 문체 피드백은 스킬에 반영한다. 수업 배포 폴더는 설계 시 참고 자료이며 이 스킬은 프로젝트 안의 실험 파일만으로 검산할 수 있다. |
| AAAlab [Research Manuscript Protocol](https://github.com/phdgil/AAAlab/blob/5ee2f39935f2dd619f772755d8fa3a3a5476749f/harnesses/research-manuscript-harness/skills/research-manuscript/SKILL.md) | 본문의 주장마다 근거를 정하고, 수치가 달라지면 그 수치를 쓰는 표·캡션·결론을 함께 점검한다. |
| K-Dense [Scientific Writing](https://github.com/K-Dense-AI/claude-scientific-writer/blob/9820740d252800ecf0b8fc066ffb5bf9659f4a51/skills/scientific-writing/SKILL.md) | 집필 전에 분모·평가변수·단위를 정리하고 작성 후에 인용 논문이 같은 대상과 결과를 다루는지 확인한다. |
| K-Dense [Peer Review](https://github.com/K-Dense-AI/scientific-agent-skills/blob/c21d13b3cc2894680229ba9959a53281acb9200e/skills/peer-review/SKILL.md) 및 [Scientific Visualization](https://github.com/K-Dense-AI/scientific-agent-skills/blob/c21d13b3cc2894680229ba9959a53281acb9200e/skills/scientific-visualization/SKILL.md) | 최종 결론을 원자료와 한계에 비추어 다시 읽고, 완성 문서의 실제 크기에서 구조·축·범례를 점검한다. 비교군은 색과 함께 글자나 기호로도 식별되게 한다. |

각 공개 자료의 해당 버전을 링크했다. 교수님 실습 예시의 질환, 후보, 수치와 원고는 이 프로젝트의 실험 증거로 쓰지 않는다.

반례 검토에는 K-Dense의 [Scientific Critical Thinking](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-critical-thinking/SKILL.md)과 [Peer Review](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/peer-review/SKILL.md)를 참고했다. 순위가 적용되는 모집단, 기준선의 분모, 문헌 중복, 사후 민감도 조건을 각 도표와 대조했다.

## Word 검토 메모

12월 3일 검토본의 메모 번호와 선택한 텍스트를 기준으로 다음 집필에 반영한다.

| ID | Word에서 선택한 위치 | 다음 집필에서 확인할 내용 |
|---:|---|---|
| 0 | 1절의 ‘사람 글리신 수송체’에서 ‘글리신’ | 메모의 철자 ‘glysin’을 확인해 첫 등장에 글리신(glycine)으로 쓴다. |
| 1 | 1절의 ‘헴 합성’에서 ‘헴’ | 헴(heme)을 처음 한 번 병기한다. |
| 2 | ‘비토퍼틴이 환자 유래 적혈모세포에서 PPIX’ | ‘영어’라는 메모가 걸린 구절의 약물명과 바이오마커를 첫 등장에 풀고, 이후에는 비토퍼틴과 PPIX로 줄인다. |
| 3 | 3절의 ‘ChEMBL 전수 선별과 두 경로의 남은 분자’ | 단계별로 몇 개가 왜 남았는지 보여 준다. 24,962개를 출발점으로 삼은 구조 대표성 도킹과 고정 ADMET 최종 후보 선발의 목적·분모를 표시한다. |
| 4 | 6절의 ‘CHEMBL4575765의 선택성 예측과 해석’ | 수송체별 측정값을 나란히 놓은 원저 그림을 참고한다. 우리 후보에는 모델별 예측차와 0선을 쓰고, 문헌 대조군 패널에는 실측 분자의 수와 방향을 표시한다. |

## 12월 10일 제출본 검토 의견

제출본(9개 절 · 그림 10 · 표 4 · 12쪽)을 읽은 검토 의견을 다음 집필에 반영한다. 각 항목의 수치는 [절별 실험 근거](evidence.md)에 넣었다.

| 항목 | 검토에서 지적한 것 | 다음 집필에서 지킬 것 |
|---|---|---|
| 1 | 그림 2에만 나오고 결과가 사라진 모델 — ChemBERTa-2, AttentiveFP, LightGBM, SCScore·RAscore, AutoDock Vina | 2절에서 대조 모델 세 종의 검증·시험 MAE와 최종 후보 순위, 합성 접근성 통과 수와 후보 세 개의 점수, Vina·GNINA의 같은 대조군 AUROC를 각각 한 문장으로 결산한다. |
| 2 | 4절에서 넓힌 화학 공간과 5절 후보(모두 기존 ChEMBL 분자) 사이의 끊김 | 4절 끝에 2차 확장 풀과 1차 실측 패널의 결정 논리를 한두 문장으로 쓰고, 신규 골격 상위 예시의 예측값을 곁들인다. |
| 3 | 1절이 CHEMBL4575765로 시작해 EPP·GlyT1 설명이 뒤로 밀림 | 첫 문장 안에서 후보가 무엇을 하려는 분자인지 잇고, 질환과 표적의 뜻을 첫 문단에서 푼다. |
| 3 | 3절의 비토퍼틴 비교 문장이 주어·비교 대상 불명 | 비토퍼틴과 후보를 비교하는 문장에는 주어·항목·방향을 명시한다. 결합·선택성의 우열은 실측이 없어 쓰지 않는다. |
| 3 | 7절 CHEMBL4545680이 소개 없이 한 번 등장 | 첫 등장에 "Chemprop으로 정렬했을 때의 고정 ADMET 1위"를 한 구절로 붙인다. |
| 3 | 8절의 "예측구간 16개"와 "빈 지문 6.798"의 뜻이 빠짐 | 16개의 구성(후보 4개 × 방법 2종 × 모델 2종)과 6.798의 함의(특징이 없어도 6.5 초과)를 같이 쓴다. |
| 3 | 9절 A~E 등급 기준이 한눈에 없음 | 그림 10 캡션이나 본문에 A~E 정의를 한 줄로 묶는다. |
| 4 | 자기비판 뒤 결론이 열려 있어 후보 선정 이유가 흐려짐 | 8절 끝 또는 9절 끝에 1차 가설 검증 패널로 세 후보를 제안하는 2~3문장을 둔다. |
| 5 | 표 4의 Albany 특허 행이 대시 두 줄 | 모분자가 있는 구간만 표에 남기거나 특허 분포를 각주로 돌린다. 본문이 인용한 [0.40, 1] 167개는 표에도 보인다. |
| 5 | 그림 9 패널 ②에서 0.881·0.730 라벨이 0.776 점선과 겹침 | 처리함. `null_panel`의 `value_sides`로 두 라벨을 기준선 반대쪽으로 5pt씩 밀고 PNG·PDF를 다시 렌더링했다. |
| 5 | 그림 6만 원자료를 `report/표/...`로 가리킴 | 모든 도표의 원자료 경로를 `experiment/`로 통일한다. |
| 5 | 그림 2의 선택성 항목만 소요 시간 미기록 | 처리함. 두 실행을 다시 돌려 67.969초·16.603초를 실측하고 `execution.csv`와 두 그림을 다시 만들었다. 재실행 결과물은 이전과 동일하다. |
| 5 | 형식 요건 | 본문 11pt가 표·캡션까지 예외 없는지, 표지·그림을 포함한 전체 분량이 20쪽 이내인지 제출 전에 다시 확인한다. |

두 설계 사례를 확인했다. 대규모 도킹 연구의 그림 3a–c는 실험에 투입한 549개, 그중 서로 다른 골격의 활성 분자 6개, 대표 결합 자세에 서로 다른 패널을 썼다. 본 과제에서도 ‘계산 대상으로 뽑힘’, ‘계산에 성공함’, ‘활성이 측정됨’을 각각 해당 분모로 설명한다. [Lyu 등, Nature, 그림 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6383769/#F3)

GlyT1·GlyT2 비교 연구의 그림 1은 억제제 2개의 구조와 수송체별 글리신 흡수 pIC₅₀를 함께 제시한다. 본 과제의 그림 7에서는 모델별 예측차의 방향을 읽을 수 있게 하고, 실제 두 수송체를 측정한 문헌 분자와 이번 실험 후보를 구별한다. [GlyT2 억제제의 가역성과 선택성, 그림 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3949653/)
