# 08. 전체 아카이브 digestion: 저자가 직접 쓴 공백 문장

실행: Actions "08 Whole-archive digestion (author-stated gaps)", v2(`gap-statements-v2`).
원천: 07과 같은 destination checkpoint(run 49186435968)의 44,401 PMID → PubMed efetch로 초록 재수집.
초록 원문은 Actions artifact `icd-archive-abstracts`(90일)에만 두고 저장소에는 추출 문장과 집계만 커밋했다.

## 규모
- 받아온 레코드 43,451 (950건은 efetch에서 반환 안 됨: 책·삭제 레코드 등), 초록 있음 38,945.
- 공백 문장(정규식 선택, 문장 단위): unknown 6,089 / call_for_research 2,795 / lack_of_data 1,042 / not_yet_studied 819 / first_claim 780 / knowledge_gap 312.
- **남은 공백**은 결론·본문 위치의 공백 문장으로 정의했다. 배경 위치의 "unknown"은 그 논문이 스스로 답하려는 질문이라 제외.
- ICD 코드 563개, 초록 30편 이상 코드 317개, 남은 공백 문장이 있는 논문 비율의 중앙값 0.11.

## 저자들이 "모른다/더 필요하다"고 쓴 주제 (전체)
treatment 1,139, mechanism 1,035, prognosis 393, genetic 238, biomarker 221, trial 211, epidemiology 203, pediatric 139.
오믹스를 콕 집어 요구한 문장은 드물다(transcriptomics 31, GWAS 27, single-cell 17, MR 6, spatial 3). 저자들은 "기전이 불명"이라고 쓰지 "단일세포가 필요"라고 쓰지 않는다. 그래서 이 방법은 **어떤 질환에서 기전·치료가 열려 있는지**를 보는 데 쓰고, 어떤 기술을 쓸지는 03·05의 건수 기반 화면이 정한다.

## 두 방법이 겹치는 곳 (건수 기반 robust 후보 × 저자 진술 공백)

| 코드 | 03/05 공백 기술 | 남은 공백 비율 (중앙값 0.11) | 주된 주제 |
|---|---|---|---|
| **L29 소양증** | MR, GWAS | **0.187** (198편 중 37) | mechanism 13, treatment 12 (기전 공백 비율 상위 9위) |
| **K02 치아우식** | single-cell | **0.183** (219편 중 40) | mechanism 6, treatment 4 |
| M41 척추측만 | metabolomics | 0.171 | treatment 8, mechanism 7 |
| M86 골수염 | metabolomics | 0.152 | treatment 11, mechanism 9 |
| L03 봉와직염 | sc, transcriptomics, proteomics | 0.136 | treatment 7, mechanism 3. 29219814 리뷰가 "knowledge gaps" 명시 |
| I26 폐색전증 | transcriptomics | 0.129 | treatment 11 (치료 공백 위주) |
| J93 기흉 | proteomics 등 | 0.098 | treatment 6, prognosis 3. 기전 공백 진술은 1976년 1건뿐 |
| A80, B05, D46, E84, I46, Q36 | 각종 | 0.06~0.12 | 중앙값 근처 이하 |

해석: L29와 K02는 두 방법이 모두 공백을 가리키는 수렴 후보다. 기흉은 연구가 적어서 저자들이 공백이라고 쓴 문장조차 적다. "아무도 묻지 않은 질문" 유형이다.

## 저자 진술 공백이 큰데 건수 화면에는 안 잡힌 코드
남은 공백 비율 상위: L42 장미색비강진 0.26, F50 섭식장애 0.25, J21 세기관지염 0.25, I40 급성 심근염 0.24, L12 유천포창 0.22, E55 비타민 D 결핍 0.21, L64 안드로겐성 탈모 0.21.
기전 공백 비율 상위: L12 유천포창, L88 괴저농피증, I02 류마티스 무도병, E29 고환 기능장애, N97 여성 불임, K30 기능성 소화불량, L10 천포창.
이 코드들은 다음 단계에서 03/05와 같은 기술 × peer 화면에 넣어 볼 수 있다.

## 한계
- 정규식 문장 선택이라 오탐·누락이 있다(테스트로 대표 패턴만 확인). 수치를 쓰기 전에 문장을 읽어야 한다.
- 아카이브는 코드마다 쿼리 상위 일부만 모은 표본이다. 비율은 코드끼리 비교할 수 있지만 절대 건수는 대표성이 없다.
- 증거 수준 E1 (초록 문장).
