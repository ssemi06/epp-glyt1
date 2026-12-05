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

두 설계 사례를 확인했다. 대규모 도킹 연구의 그림 3a–c는 실험에 투입한 549개, 그중 서로 다른 골격의 활성 분자 6개, 대표 결합 자세에 서로 다른 패널을 썼다. 본 과제에서도 ‘계산 대상으로 뽑힘’, ‘계산에 성공함’, ‘활성이 측정됨’을 각각 해당 분모로 설명한다. [Lyu 등, Nature, 그림 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6383769/#F3)

GlyT1·GlyT2 비교 연구의 그림 1은 억제제 2개의 구조와 수송체별 글리신 흡수 pIC₅₀를 함께 제시한다. 본 과제의 그림 7에서는 모델별 예측차의 방향을 읽을 수 있게 하고, 실제 두 수송체를 측정한 문헌 분자와 이번 실험 후보를 구별한다. [GlyT2 억제제의 가역성과 선택성, 그림 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3949653/)
