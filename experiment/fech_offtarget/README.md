**GlyT1 최종 후보 3개 모두 두 공개 자료에서 동일 모분자의 FECH 시험 기록이나 기준을 충족한 양성 유사체를 찾지 못해 E등급(근거 부족 · 측정 필요)으로 판정했다.**

## 최종 후보별 판단

FECH 결핍형 EPP에서는 프로토포르피린 IX(PPIX)를 헴으로 전환하는 능력이 저하돼 있다. GlyT1을 억제해 PPIX 생성을 줄이려는 후보가 남아 있는 사람 FECH까지 억제하는지 별도로 점검했다. 아래 순위는 고정 ADMET 조건을 통과한 뒤 RF로 매긴 기존 순위이며, pIC₅₀는 GlyT1에 대한 예측값이다. [질환·표적 선정 근거](../target_selection/README.md) · [FECH 비의도적 결합에 관한 선행 연구](https://pubmed.ncbi.nlm.nih.gov/26863403/) · [원래 후보 순위](../selection_audit/finalist_decisions.csv)

| 원래 순위·후보 | GlyT1 선발 근거 | FECH 실측 근거와 판정 | 다음에 측정할 항목 |
|---|---|---|---|
| 1 · CHEMBL4931612 | 고정 ADMET 통과, RF pIC₅₀ 7.777 | 동일 모분자 기록 0건, 양성 유사체 Tc ≥ 0.70 없음. **E · 근거 부족** | 사람 FECH 효소 활성의 농도별 변화 |
| 2 · CHEMBL4575765 | RF pIC₅₀ 7.770. 중앙값 ADMET 조건에서도 RF 1위 | 동일 모분자 기록 0건, 양성 유사체 Tc ≥ 0.70 없음. **E · 근거 부족** | 첫 기능시험 후보이므로 GlyT1 흡수 억제와 사람 FECH 효소 활성을 함께 측정 |
| 3 · CHEMBL3717903 | 고정 ADMET 통과, RF pIC₅₀ 7.754 | 동일 모분자 기록 0건, 양성 유사체 Tc ≥ 0.70 없음. **E · 근거 부족** | 사람 FECH 효소 활성의 농도별 변화 |

세 후보에는 참고 구간인 0.50 ≤ Tc < 0.70의 양성 유사체도 없었다. 따라서 사람 FECH가 이 분자들에 노출됐을 때 활성을 유지하는지는 아직 모른다. [후보별 증거와 원래 순위](candidate_fech_evidence.csv)

## 세 집합의 결과

| 집합 | 분모 | A · 억제 확증 | B · 1차 양성 | C · 시험에서 비활성 | D · 양성 유사체 | E · 근거 부족 |
|---|---:|---:|---:|---:|---:|---:|
| 고정 ADMET 최종 후보 | 3 | 0 | 0 | 0 | 0 | **3** |
| 8WFJ 도킹 후보 | 629 | 0 | 0 | 0 | 0 | **629** |
| 두 활성 모델의 적격 모분자 합집합 | 25,407 | 0 | **1** | **31** | **3** | **25,372** |

25,407개 중 **32개**가 동일 모분자로 시험된 적이 있었다. **CHEMBL1443385**는 PubChem CID 16022906과 일치했고, 10 µM 단일 농도 FECH 시험에서 양성이었다. 농도별 재시험이 필요한 B등급이다. C등급 31개는 해당 시험 조건에서 비활성이 명시된 분자로, PubChem에서 26개, ChEMBL에서 5개를 확인했다. [PubChem의 해당 측정 물질](https://pubchem.ncbi.nlm.nih.gov/substance/443958425) · [분자별 등급과 출처](candidate_fech_evidence.csv)

D등급 3개의 근거는 모두 **유사체의 B등급 1차 신호**였다. CHEMBL2132360은 CID 46344532와 Tc 0.7143, CHEMBL3458499와 CHEMBL3481949는 CID 50958674와 각각 0.7000과 0.7755였다. CHEMBL3458499의 유사도는 반올림 전에도 0.70으로 경계값을 충족했다. 세 후보 자체의 FECH 억제 효능은 측정해야 한다. [CID 46344532의 1차 시험 물질](https://pubchem.ncbi.nlm.nih.gov/substance/443961921) · [CID 50958674의 1차 시험 물질](https://pubchem.ncbi.nlm.nih.gov/substance/443975428)

0.50 ≤ Tc < 0.70인 양성 유사체가 있었던 분자는 최종 후보 0개, 도킹 후보 7개, 전체 모분자 144개였다. 이 수는 등급과 겹칠 수 있다. CSV의 `reference_050_to_070_` 열에 기록했다. 세 집합도 서로 겹쳐서 분자별 CSV의 26,039행은 고유 후보 25,407개에 해당한다. [집합별 검산](summary.json)

## 사전 기준과 원자료

2026년 12월 6일 07시 36분 06초(한국시간)에 대상 집합·등급·문턱을 JSON에 저장했다. **원자료 다운로드 전** 기록한 SHA-256은 `ff05b58bceebf2ecf8a2c2d24f253d63fb173db873329586c5381ce1606b5570`이다. 선행 논문의 요약과 사용자가 제시한 자료 설명은 동결 전에 알려져 있었다. 원본 GlyT1 선발 순위를 보존하고 FECH 판정을 별도 열에 붙였다. [사전 판정 기준](decision_protocol.json) · [동결 시점의 체크섬](decision_protocol.sha256) · [GlyT1 선별 프로토콜](../screening/protocol.json)

| 원자료 | 수록 범위와 해석 | 받은 파일 |
|---|---|---|
| PubChem AID 1671448 | 20,231개 SID·CID 전수, 10 µM 단일 농도. 등록된 양성 662개는 B, 비활성 19,569개는 C. `TRUE/FALSE`는 1차 시험 문턱 통과 여부를 뜻한다. | [실험 설명](source/pubchem/description.json) · [원본 CSV·SID 목록·SHA-256](source/pubchem/manifest.json) · [공개 시험](https://pubchem.ncbi.nlm.nih.gov/bioassay/1671448) |
| ChEMBL 37 · CHEMBL3879831 | 사람 FECH(P22830) 활성 기록 657건, 분자 ID 645개. 직접 효소 1차 시험에서 B 1건, C 399건. 결합·열안정성 등 나머지 257건은 효소 억제 여부를 정할 수 없었다. | [표적 기록](source/chembl/target.json) · [활성 기록 전체](source/chembl/activity_000.json) · [원본 파일·SHA-256](source/chembl/manifest.json) · [EBI 표적 API](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL3879831.json) |

두 자료에서 구조 대조가 가능했던 FECH 모분자는 연결성 기준 **20,872개**다. ChEMBL의 RDEA-436(CHEMBL4084193) 한 건은 결합 측정만 있고 공인 식별자로 구조를 확정할 수 없어 구조 대조에서 제외했다. 내려받은 원본 응답 20개와 원본 목록 파일의 해시는 별도 목록에서도 검산할 수 있다. [ChEMBL 구조 확인 기록](source/chembl/manifest.json) · [원본 체크섬 전체](source/SHA256SUMS)

양쪽 구조에 RDKit 2026.03.6의 FragmentParent와 Uncharger를 적용하고 입체를 무시한 정규 SMILES를 비교했다. 염·입체형을 합친 모분자 일치이므로 특정 입체형의 FECH 효능은 따로 확인해야 한다. 유사도는 Morgan 지문(반경 2, 2,048비트, 입체 구분 끔)의 Tanimoto 계수(Tc)다. 동일 모분자가 없고 A 또는 B 근거가 있는 유사체의 Tc가 0.70 이상일 때만 D를 부여했다. 동일 구조의 결합 자료만 있을 경우에는 ‘시험됨·억제 여부 판정 불가’를 표시할 수 있도록 했다. 이번 후보군에서 그런 사례는 0개였다. [계산 코드](match.py) · [기존 지문 설정](../full_library/select_features.py)

## 오프라인 재현

저장소 루트에서 아래 순서로 실행한다. 고정 버전 RDKit과 requests가 설치된 Python을 사용한다. 앞의 두 명령은 보관된 응답에서 중간 표를 재생성하며, 마지막 명령은 원본·후보 목록 해시를 검증하고 두 결과 파일을 다시 만든다.

```powershell
python -B experiment/fech_offtarget/pubchem_source.py --offline
python -B experiment/fech_offtarget/chembl_source.py
python -B experiment/fech_offtarget/match.py --workers 4
```

병렬 작업자 수를 4개에서 6개로 바꾼 재실행에서 결과 CSV와 집계 JSON의 SHA-256이 각각 일치했다. 별도 검산에서도 원본 응답 20개, 집합·분자별 26,039행의 등급과 동일 구조·유사체 판정이 일치했다.
