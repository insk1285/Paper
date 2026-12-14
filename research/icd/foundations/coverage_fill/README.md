# 09 Coverage fill (미커버 ICD 채우기)

기존 2방법 합의 매핑(254) + 보수 매핑(24) = 278개 질병 범주만 공백 화면에 들어갔다. 나머지 1,020개 범주를 이 폴더에서 채운다.

- `curated_*.txt`: 범주별 전문가 개념 검색식. 형식 `code|MeSH 표제어(;)|제목·초록 구(;)` 또는 `code|SKIP:이유`.
  - SKIP(149개): 다른 곳에 분류된 질환의 발현(manifestation), 분만 방식·사망 등 행정 코드, 상세불명·잔여 범주, 태아가 영향받은 노출 범주.
- 두 방법(MeSH vs tiab)이 각각 0보다 크고 3배 이내면 `robust_curated` (기존 합의 규칙과 동일). PubMed가 찾지 못한 용어는 핵심 검색식에서 뺀다.
- robust 범주는 기존과 같은 기간·기술 지표를 수집하고, 원래 254 + 보수 24 + 신규 범주를 함께 matched-peer 화면에 넣는다 (`src/icd_coverage_fill.py`, 워크플로 "09 Coverage fill mapping and screen").
- 결과: `mapping.json`, `gap_plan.json`, `gap_screen.json`, 원시 카운트 `map_counts.jsonl.gz`, `gap_counts.jsonl.gz`.
- 한계: 검색식은 연구자 큐레이션이며 검증 매핑이 아니다. validated_novelty는 0으로 유지.

## 결과 (run 49201092047)

- 매핑: robust_curated 424, discordant 382, query_failed 65 (phrasesignored 경고), skipped 149.
- 화면 모집단 278 → 702 범주, 비교 5,616, 후보 286, robust 후보 108건 / 61범주 (신규 43범주).
- 해석은 `../PROGRESS.md`의 "09에서 새로 나온 robust 후보" 표 참고.
