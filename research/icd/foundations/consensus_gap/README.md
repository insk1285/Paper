# 다중 방식 매칭 기반 동료 비교 gap 스크리닝 (2026-12-13)

파이프라인: `01 G6 mapping sensitivity` → `02 Consensus mapping` ([run 49130486567](https://github.com/insk1285/Paper/actions/runs/49130486567)) → `03 Consensus gap screen` ([run 49134239892](https://github.com/insk1285/Paper/actions/runs/49134239892))
코드: `src/icd_consensus_mapping.py`, `src/icd_consensus_gap.py` (테스트 포함). validated novelty 0.

## 1. 매칭 (02)
질병 카테고리 1,298개마다 세 방식으로 2021–2025년 PubMed를 셌다: crosswalk MeSH, PubMed 자동 용어 매핑(ATM, MeSH 연결이 있을 때만 인정), 정제 라벨 [tiab]. 두 방식 이상이 3배 이내로 일치하면 robust로 판정했다.

| 판정 | n |
| --- | --- |
| robust_multi_method | 254 |
| discordant_methods | 172 |
| single_method | 164 |
| unmapped | 290 |
| 상위 개념만 측정(잔여범주 346, 타 질환 발현 72), gap 순위에서 제외 | 418 |

불일치는 주로 철자·표기 차이 때문이다(예: Tularaemia는 tiab 41 vs ATM 513). 매핑 실패는 II장 67, XV 32, XVI 31, XVII 28에 몰려 있다.

## 2. 동료 비교 스크리닝 (03)
- 대상은 robust 254개이고, 질병 쿼리는 일치한 방식들의 OR이다. 지표·기술 필터와 동료 매칭 로직은 기존 `icd_literature_screen.TECH`, `icd_precision_gap_live.analyze`를 그대로 썼다. 매칭 축은 총량·최근량·성장률·임상시험 비중이고, 캘리퍼는 2배/3배, 동료는 3–10개다.
- PubMed의 "No items found." 중 무시되거나 찾지 못한 문구가 없는 경우는 실제 0으로 인정했다. 그 밖의 경고는 결측으로 두었다.
- 기술 비교 2,032건 중 candidate_gap은 92건이다. **전체 동료 + 같은 장 동료 + leave-one-out을 모두 통과한 robust 후보는 16건**이다.

## 3. robust 후보 16건과 1차 판정(수작업, 미검증)

| 코드 | 질환 | 기술 | 관측 | 기대 | 비율 | 1차 판정 |
| --- | --- | --- | --- | --- | --- | --- |
| L03 | Cellulitis | single-cell | 0 | 11.7 | 0.00 | **유망**: 흔한 급성 연조직 감염, 숙주 반응 세포 지도가 비어 있음 |
| L03 | Cellulitis | transcriptomics | 1 | 66.8 | 0.01 | **유망**: 위와 같은 축(혈액·피부 전사체로 중증도·재발 예측) |
| L03 | Cellulitis | proteomics | 2 | 20.7 | 0.10 | 유망(같은 질환 묶음) |
| I46 | Cardiac arrest | GWAS | 20 | 326 | 0.06 | **유망하나 난이도 높음**: 표현형 정의·생존 편향 문제. 기존 SCA GWAS 컨소시엄 확인 필요 |
| I46 | Cardiac arrest | single-cell | 15 | 118 | 0.13 | 검토: 소생 후 뇌·심근 손상 연구 축 |
| I26 | Pulmonary embolism | transcriptomics | 32 | 415 | 0.08 | **유망**: VTE 전체와 구분된 PE 특이 전사체(혈전 해소·CTEPH 진행) |
| I26 | Pulmonary embolism | single-cell | 8 | 98 | 0.08 | **유망**: 혈전·폐혈관 세포 수준 연구 희소 |
| E84 | Cystic fibrosis | MR | 6 | 82 | 0.07 | **구조적 설명**: 단일유전 질환이라 MR 설계가 맞지 않음. gap 아님 |
| L29 | Pruritus | MR | 7 | 70 | 0.10 | 검토: 증상 개념이라 노출-결과 정의가 어려움 |
| L29 | Pruritus | GWAS | 11 | 64 | 0.17 | 검토: 만성 가려움 표현형 GWAS 가능성 있음(바이오뱅크 자가보고) |
| B05 | Measles | metabolomics | 2 | 19.8 | 0.10 | 검토: 홍역 면역기억 소실(immune amnesia) 대사 기전으로 연결 가능 |
| Q36 | Cleft lip | metabolomics | 2 | 13.6 | 0.15 | 검토: 산모 대사체·엽산 경로. 표본 확보가 어려움 |
| M41 | Scoliosis | metabolomics | 7 | 45.7 | 0.15 | 검토: 특발성 측만증 대사 표지 |
| M41 | Scoliosis | multiomics | 4 | 23.9 | 0.17 | 검토(위와 같은 축) |
| K02 | Dental caries | single-cell | 11 | 56.9 | 0.19 | **구조적 설명 가능**: 법랑질은 무세포. 치수·미생물 쪽은 별도 개념 |
| M86 | Osteomyelitis | metabolomics | 4 | 18.8 | 0.21 | 검토: 감염-골 대사 상호작용 |

## 4. 다음 단계
1. **유망** 후보(L03 cellulitis 오믹스, I26 PE 전사체/단일세포, I46 GWAS)에 대해 기존 파이프라인 규칙대로 질문 단위 선행연구 확인(E1→E2)과 공개 데이터 존재 여부(GEO/CELLxGENE/GWAS Catalog)를 점검한다.
2. 불일치 172개는 철자 변형·MeSH 진입어 보강으로 재매칭해 robust 범위를 넓힌다(II·XV·XVI·XVII장 우선).
3. 구조적으로 설명되는 후보(단일유전 질환의 MR, 무세포 조직의 단일세포)를 자동으로 거르는 규칙을 추가한다.

## 5. 유망 후보 선행연구 1차 확인 (PubMed, 2026-12-14, E1 제목 수준)

| 후보 | 넓은 검색(전체 기간) | 확인 내용 | 판정 |
| --- | --- | --- | --- |
| L03 봉와직염 오믹스 | `cellulitis AND (transcriptome OR RNA-seq OR single-cell OR proteomic)` 23건 | 상위 20건 제목 전수 확인. 사람 봉와직염 숙주반응 오믹스는 사실상 없다. 대부분 동물·병원체 유전체·증례이고, 관련 있는 것은 진단검사 필요성 논의(PMID 27656884, 2016), 피지 지질과 연쇄상구균 중증도(42690049, 2026), 프로테옴 MR(41799426, 2026) 정도다 | **유지(상)**. 질문 예: 봉와직염과 유사질환(pseudocellulitis)을 구분하는 숙주 전사체 신호, 재발 예측. 임상 오진이 흔해 실용적 가치가 있다 |
| I26 폐색전증 단일세포·전사체 | `pulmonary embolism AND (single-cell OR transcriptomic OR RNA-seq)` 78건 | 상위 20건 중 단일세포 연구는 대부분 **CTEPH(만성 혈전색전성 폐고혈압, 후유증)** 대상이고, 급성 PE 자체는 드물다(36624378 등 일부) | **유지(상), 질문 구체화**: "급성 PE의 혈전 해소 실패 → CTEPH 전이"를 급성기 세포 수준에서 추적하는 연구(V2.0의 Disease Transition 유형) |
| I46 심정지 GWAS | `sudden cardiac arrest GWAS` 138건 | 돌연심장사(MeSH "Death, Sudden, Cardiac") 쪽에 GWAS 문헌이 많다. I46 쿼리는 "cardiac/heart arrest" 표현만 잡아 **개념이 갈라진 매핑 산물**이다 | **강등**: 매핑 분할(I46 ↔ 돌연심장사) 사례로 기록 |
