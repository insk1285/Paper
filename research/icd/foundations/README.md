# ICD 체계 기초 학습 & 연구 빈틈 서베이 (2026-12-13)

목적: ICD(International Classification of Diseases) **분류 체계 자체**를 이해하고, ICD를 다루는 연구(코딩 정확도, ICD-11 전환, 매핑, 자동 코딩, 연구량-부담 정렬)에서 논문화 가능한 빈틈을 찾는다.
기존 `research/icd/` 파이프라인(ICD 카테고리별 PubMed 연구량 → 질병 단위 gap)과 달리, 이 폴더는 **ICD를 "연구 대상"으로 보는 메타 수준**의 기초 자료다. 두 축은 6번 gap(연구량 측정 자체의 ICD 버전 의존성)에서 만난다.

## 기존 파이프라인과의 연결

기존 작업(`research_work_registry_v2.json`, `evidence/integrated_gap_atlas_20261213`)은 **WHO ICD-10 2019 3자리 카테고리 1,298개 질병 범위**를 단위로 PubMed 문헌·임상시험·데이터셋을 매핑해 질병 단위 과학적 빈틈을 찾는다(검증된 novelty 0, 질문 43개). 이 파이프라인의 방법론적 약점은 스스로 기록해 두었듯 **ICD↔MeSH/MONDO 매핑 정밀도**(`icd_ontology_crosswalk.py`, ICD05 gate), **제목 기반 쿼리의 과소집계**, **ICD 코드 간 중복집계**다.

이 폴더의 문헌은 그 약점에 직접 쓰인다:

| 기존 태스크 | 관련 digest | 쓰임 |
| --- | --- | --- |
| A01 ICD scope / ICD05 crosswalk | C (매핑), A (ICD-11 구조) | ICD-10 → ICD-11 / SNOMED / phecode 매핑의 커버리지·정밀도 기준값, ICD-11 전환 시 scope 재정의 근거 |
| B04 Indication ↔ ICD subtype mapping | C, D | 코드 단위 정의의 PPV/민감도 편차 → 매핑 신뢰도 가중치 근거 |
| C03/C04 gap 발견·novelty | F (연구량-부담) | "연구가 적다 ≠ gap" 원칙을 부담(DALY) 정렬 문헌으로 보강 |
| D01 데이터 실행 가능성 | D, E | 행정자료/EHR 기반 검증 연구 설계 시 표준 지표·벤치마크 |

또한 **기존 파이프라인은 ICD-11을 전혀 다루지 않는다**(src 내 ICD-11 참조 없음). ICD-11 전환은 그 자체로 이 저장소의 scope 정의를 흔드는 변수이자 논문 주제다(research_gaps.md G1, G6).

## 폴더 구성

| 경로 | 내용 |
| --- | --- |
| [corpus_manifest.json](corpus_manifest.json) | 선정 28편 목록 (PMID/PMCID/DOI/라이선스/PDF 경로) |
| [papers/](papers/) | 오픈액세스 PDF 20편 (PMC OA 서브셋, CC 라이선스, `PMID_저자연도.pdf`) |
| [digests/](digests/) | 주제별 한국어 digest 6개 |
| [research_gaps.md](research_gaps.md) | 연구 빈틈 후보 8개 + 우선순위 + 실행 가능성 + 확인 검색 기록 |

PDF가 없는 8편(Reed 2019, Lee & Kim 2023·Lee 2025 한국 코딩 연구, Fung 2024, Quan 2005, Soroush 2024, Klang 2024, Lee 2023 ICD2Vec)은 PMC 오픈액세스 서브셋에 없어서 초록 기반으로만 digest했다. 기관 구독으로 받아 `papers/`에 넣으면 된다.

## ICD 체계 한 장 요약

**0. 한국 상황.** 한국은 ICD-10 기반 KCD를 쓰고, 국내 ICD-11 연구는 아직 코딩 시나리오 시험 단계다(B2, B6). 심평원에 ICD-11 국내 도입 부서가 있다(B7 저자 소속). 공식 도입 일정은 이 문서에서 확인하지 않았다.

**1. 무엇인가.** WHO가 관리하는 질병·사망원인 국제 표준 분류. 사망통계(underlying cause of death), 이환통계, 보험청구, 역학연구, 연구 코호트 정의의 공통 언어다.

**2. 버전 계보.**
- ICD-9 (1975) → 미국은 임상수정판 ICD-9-CM을 2015-09-30까지 사용.
- ICD-10 (1990 승인, 대부분 국가 1990년대 도입): 영문자+숫자 3자리 카테고리(A00–Z99), 22개 장. 국가별 임상수정판이 갈라짐: ICD-10-CM(미국, ~7만 코드), ICD-10-CA(캐나다), ICD-10-GM(독일), ICD-10-AM(호주), **KCD(한국표준질병·사인분류, 통계청 고시, ICD-10 기반)**.
- ICD-11 (2019 WHA 승인, 2022-01-01 발효): 완전히 새로운 디지털 구조.

**3. ICD-11에서 바뀐 핵심** (Harrison 2021, Mabon 2022)
- **Foundation**(의미 지식베이스, 온톨로지 수준의 개체 집합) ↔ **MMS**(Mortality and Morbidity Statistics, 통계용 선형화 분류) 이원 구조. 한 개체가 여러 부모를 가질 수 있음(예: 뇌졸중이 신경계 장에 있고 순환기 장에도 참조).
- 코드 형식: `1A00`, `BA41.0` 식 영숫자. 약 17,000개 진단 카테고리.
- **Stem code + Extension code(X로 시작) = postcoordination 클러스터** (`&`, `/` 로 연결). 중증도·부위·좌우·조직병리·발생시점 등을 덧붙임 → ICD-10의 "한 코드에 다 우겨넣기" 문제 해소.
- 새 장: 면역계(4), 수면-각성장애(7), 성건강 관련 상태(17), 전통의학(26), 기능평가 보충(V), Extension codes(X).
- 온라인 Coding Tool·API로 인덱스 대체, 다국어 내장.

**4. 연구자가 ICD를 쓰는 방식.**
- **Case definition / 알고리즘**: 행정자료(청구·퇴원요약·사망진단서)에서 ICD 코드 조합으로 질환 정의 → 정확도(민감도/PPV) 검증 연구가 하나의 장르.
- **동반질환 지수**: Charlson / Elixhauser의 ICD-10 코딩 알고리즘(Quan 2005)이 사실상 표준.
- **Phecode**: ICD를 임상적으로 의미 있는 표현형 단위로 묶어 PheWAS·바이오뱅크 연구에 사용(Wu 2019).
- **사망원인 통계**: 불명확한 사인 코드("garbage code", R코드 등)를 GBD 방식으로 재분배.
- **자동 코딩**: 임상노트 → ICD 다중라벨 분류(MIMIC-III 벤치마크), 최근 LLM/RAG.

**5. 버전 전환이 연구에 주는 충격.** 코드 체계가 바뀌면 같은 질환의 시계열에 인위적 단절(level shift)이 생긴다(Yang 2021: 미국 ICD-9-CM→10-CM 전환 시 약물과다복용 지표 불연속). ICD-11 전환은 이보다 구조 변화가 크므로 같은 문제가 더 크게 나타날 것으로 예상된다.

## 읽는 순서 추천
1. [digests/A_icd11_structure.md](digests/A_icd11_structure.md) — 체계 이해
2. [digests/D_coding_accuracy.md](digests/D_coding_accuracy.md) — ICD 자료로 연구할 때 가장 큰 위협
3. [digests/C_mapping_interoperability.md](digests/C_mapping_interoperability.md) — 버전 간/용어 간 연결
4. [digests/B_icd11_transition.md](digests/B_icd11_transition.md), [digests/E_automated_coding_ai.md](digests/E_automated_coding_ai.md), [digests/F_research_priority_burden.md](digests/F_research_priority_burden.md)
5. [research_gaps.md](research_gaps.md)
6. [digests/G_candidate_deep_dive.md](digests/G_candidate_deep_dive.md) — 질환 후보(봉와직염, 급성 PE→CTEPH) 원문 정독, E2

## 출처 및 한계
- 검색: PubMed (2026-12-13). 선정은 주제 대표성 기준 수작업이며 체계적 문헌고찰이 아니다.
- PDF: PMC Open Access 데이터셋(AWS `pmc-oa-opendata`)에서 수집. 라이선스는 manifest에 기록.
- digest는 초록 + 본문 limitation/discussion 발췌 기반. 수치 인용 전 원문 재확인 필요.

## Integrated V2.0 정렬

- **근거 수준**: `corpus_manifest.json`의 모든 문헌은 현재 **E1**(초록·주요 결과 확인)이다. PDF 20편은 limitation/discussion 발췌까지 읽었지만 방법·통계 검토는 하지 않았으므로 E2로 올리지 않았다. 전문이 저장소에 있어 E2 승격이 가능하다.
- **연구 질문 등록**: 빈틈 후보 8개는 [gap_candidates.json](gap_candidates.json)에 `ICDSYS_` 접두 고유 ID와 `question_inventory.json` 호환 필드로 기록했다. 질병 기전 질문과 구분하기 위해 `track: classification_methodology`. **공유 원장(question_inventory)에는 아직 병합하지 않았다**: 원장 소유 Worker와의 합의 후 병합.
- **역할 분담상 위치**: 현재 Worker의 "학술 근거 수집·검증"과 "공개 데이터 확보" 축의 기반 작업이며, 특히 G6·G1은 전체 ICD 범위 정의(공동 업무)의 robustness 검증에 해당한다.
- **중복 방지**: PMID·DOI 기준. 07에서 현재 아카이브(44,401 PMID)와 대조한 결과 코퍼스 36편 중 1편만 겹친다([archive_link/README.md](archive_link/README.md)).
