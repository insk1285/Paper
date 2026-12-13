# G6 결과: ICD 카테고리 연구량 순위의 쿼리 매핑 민감도 (2026-12-13)

코드: `src/icd_mapping_sensitivity.py` · 테스트: `tests/test_icd_mapping_sensitivity.py` · 실행: [Actions run 49128046382](https://github.com/insk1285/Paper/actions/runs/49128046382)
근거 수준: 집계 재현 수준(E4에 준하는 실제 쿼리 재수집), 과학적 결론 아님. validated novelty 0.

## 1. 오프라인: 기존 라벨 쿼리의 구조적 0건 (`offline_label_query_structure.json`)
대상은 ICD-10 2019 질병 카테고리 1,298개, 2021–2025년 `"WHO 라벨"[tiab]` 쿼리다.

| 상태 | n | % |
| --- | --- | --- |
| clean | 542 | 41.8 |
| phrase_not_found (PubMed가 문구 자체를 못 찾음 → 표에는 0으로 기록됨) | 492 | 37.9 |
| missing_or_error | 162 | 12.5 |
| no_hits_notice | 102 | 7.9 |

- 잔여범주 라벨(other/unspecified/NEC 등, n=434)은 phrase_not_found 58.5%, 구체적 라벨(n=864)은 27.6%다.
- 장별 phrase_not_found: XVI 66%, XVII 56%, VIII 50%, II 49%, XIV 48% vs I 26%, XII 26%.
- MeSH 매핑이 있는 230개 중 clean은 204개(89%)다. 매핑 가능한 카테고리 자체가 "잘 명명된" 쪽으로 편향되어 있다.

## 2. 실측: 같은 날, 같은 기간, 세 방식 (`sensitivity_summary.json`, `live_counts.jsonl`)
대상은 MeSH 후보가 있는 질병 카테고리 230개이고, 그중 228개를 분석했다(라벨 쿼리 경고 2개는 보류).

| 비교 | Spearman | 하위 10% Jaccard | 하위 25% Jaccard |
| --- | --- | --- | --- |
| 라벨 tiab vs MeSH | 0.737 | **0.314** | 0.443 |
| 라벨 tiab vs 합집합 | 0.855 | 0.394 | 0.520 |
| MeSH vs 합집합 | 0.963 | 0.769 | 0.781 |

- **"연구가 가장 적은 10%" 목록은 방식에 따라 3분의 1 정도만 겹친다.** 매핑이 비교적 잘 되는 230개에서도 이 정도다.
- 장별 중앙 log(MeSH+1 / label+1)는 대부분 음수다(MeSH < 라벨). 2021–2025 신규 문헌의 MeSH 색인 지연과 MeSH 범위가 좁은 사례가 섞여 있는 것으로 보이며, 확인이 필요하다.
- 극단 사례
  - 라벨이 과소집계한 경우: C50 "Malignant neoplasm of breast" 라벨 14건 vs MeSH 72,547건. I02 류마티스 무도병 5 vs 2,543. D57 겸상적혈구 35 vs 4,526. F25 조현정동장애 92 vs 8,451.
  - MeSH가 과소집계한 경우: O15 자간증 4,902 vs 350. C81 호지킨 림프종 9,202 vs 1,978. I95 저혈압 13,913 vs 3,110.

## 3. 해석과 다음 단계
- 질병 단위 "연구량 gap" 순위는 측정 방식의 산물일 가능성이 크다. 기존 matched-gap 후보는 최소 두 가지 방식에서 일관될 때만 유지하는 규칙을 제안한다.
- 논문화 방향: "Classification-dependent measurement of disease research volume" 성격의 방법론 논문. 추가 필요 항목은 (a) 1,298개 전체로 확장(MeSH 매핑 없는 1,068개는 MONDO 동의어와 수작업 표본으로 보완), (b) MeSH 색인 지연 보정(색인 완료 연도로 제한한 민감도 분석), (c) 수작업 정밀도 표본(방식별 상위 PMID 50개를 판정), (d) GBD DALY와 결합했을 때 부담-연구량 불일치 순위의 안정성.
