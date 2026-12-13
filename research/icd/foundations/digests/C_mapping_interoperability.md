# C. 버전 간·용어 간 매핑과 시계열 단절

## C1. Xu et al. 2022 — Sequential Mapping: ICD-10-CM → ICD-11
Stud Health Technol Inform · PMID [35672978](https://pubmed.ncbi.nlm.nih.gov/35672978/) · doi:10.3233/SHTI220039 · PDF: [papers/35672978_Xu2022.pdf](../papers/35672978_Xu2022.pdf)

- **설계**: ICD-10-CM에서 ICD-11로 가는 자동 초안 맵을 (a) ICD-10 경유 순차 매핑, (b) SNOMED CT 경유 매핑으로 만들고, 자주 쓰는 ICD-10-CM 943개 코드 참조 표준으로 비교.
- **결과**: ICD-10 경유가 커버리지·정확도 모두 우수. 방법별로 커버리지/재현율/정밀도 trade-off. 오류 예: F05(섬망)가 6D70.Z(원인 미상)로 잘못 매핑 → 6D70.Y가 맞음.
- **한계**: 943개 코드만 참조, 실패 분석은 1인 수행.
- **시사점**: 국가 수정판(ICD-10-CM, KCD) → ICD-11 맵은 아직 수작업 큐레이션 의존. **KCD → ICD-11 맵에 같은 방법을 적용한 연구는 찾지 못함.**

## C2. Fung et al. 2024 — SNOMED CT ↔ ICD-11 Foundation 매핑 파일럿
JAMIA 31(8) · PMID [38867279](https://pubmed.ncbi.nlm.nih.gov/38867279/) · doi:10.1093/jamia/ocae143 · PDF 없음(PMC11258399에서 열람 가능, OA 재배포 서브셋 아님)

- **결과**: 1단계 ICD-11 Foundation 637개 개체 중 59%가 SNOMED CT에 exact match. 2단계 SNOMED CT 1,893개 개념 중 32%만 exact match, postcoordination으로 15%p 추가.
- **난점**: 동의어가 사실은 동의어가 아님, 세분도 불일치, 복합 상태, 잔여 범주("기타", "상세불명").
- **권고**: 두 기관이 매핑의 목표·용도를 명확히 하고 자원·로드맵을 마련해야.
- **시사점**: EHR(SNOMED) → 통계(ICD-11) 자동 변환은 아직 멀었다. B3(아르헨티나)과 같은 문제.

## C3. Wu et al. 2019 — Mapping ICD-10 and ICD-10-CM codes to phecodes
JMIR Med Inform 7(4):e14325 · PMID [31553307](https://pubmed.ncbi.nlm.nih.gov/31553307/) · doi:10.2196/14325 · PDF: [papers/31553307_Wu2019.pdf](../papers/31553307_Wu2019.pdf)

- **설계**: CMS GEMs, UMLS, OHDSI, SNOMED CT, NLM 자원을 이용해 ICD-10/ICD-10-CM을 phecode에 매핑. UK Biobank(ICD-10)와 VUMC(ICD-10-CM)에서 커버리지·재현성 평가, Lp(a) 변이 rs10455872로 PheWAS 재현.
- **결과**: 코드 체계의 75% 이상 매핑, 실제 사용 코드의 90% 이상 매핑. 만성질환 표현형 재현성 70–75%, **급성질환은 10% 미만**. PheWAS 효과크기는 ICD-9-CM과 유사(관상동맥경화 OR 1.60 vs 1.60).
- **한계**: phecode의 84%만 최소 1개 ICD-10 코드에 연결. 단일 기관.
- **시사점**: 바이오뱅크·EHR 유전체 연구의 표현형 정의가 ICD 버전에 의존. **ICD-11 → phecode 맵은 아직 공개된 표준이 없다**(검색 기준).

## C4. Yang et al. 2021 — ICD-9-CM → ICD-10-CM 전환에서 약물과다복용 지표의 불연속 (ITS)
Inj Prev · PMID [33674331](https://pubmed.ncbi.nlm.nih.gov/33674331/) · doi:10.1136/injuryprev-2019-043522 · PDF: [papers/33674331_Yang2021.pdf](../papers/33674331_Yang2021.pdf)

- **설계**: 미국 6개 주 응급실·입원 자료, 2010년 1월부터 월별 비율. 2015-10 전환 시점에 level/slope 변화를 둔 단절 시계열(계절성·자기상관 보정).
- **결과**: 대부분 주에서 ICD-10-CM 이후 포착이 같거나 증가. ICD-9-CM 정의를 넓히면 level change가 줄지만 사라지지 않음.
- **결론**: 전환에 걸친 추세는 실제 변화가 아닐 수 있다.
- **시사점**: ICD-11 전환 때 반드시 반복될 문제. **비교비(comparability ratio)·브리지 코딩 방법론**이 다시 필요해진다.

## C5. Quan et al. 2005 — Coding algorithms for defining comorbidities in ICD-9-CM and ICD-10 administrative data
Med Care 43(11):1130–9 · PMID [16224307](https://pubmed.ncbi.nlm.nih.gov/16224307/) · doi:10.1097/01.mlr.0000182534.19832.83 · PDF 없음(구독)

- **무엇**: Charlson(17개)·Elixhauser(30개) 동반질환의 ICD-10 코딩 알고리즘. 행정자료 연구에서 가장 많이 인용되는 방법론 논문 중 하나.
- **결과**: 캐나다 앨버타 ICD-9-CM 56,585명, ICD-10 58,805명. 원내사망 예측 C-statistic: Charlson Deyo ICD-9-CM 0.842 vs ICD-10 0.860, Elixhauser 0.868 vs 0.870.
- **시사점**: 버전 전환 때마다 이런 "표준 알고리즘 재구성 + 성능 동등성 검증" 논문이 필요해진다. ICD-11판 코드 목록은 Nikiema 2024(C6)가 매핑 기반으로 처음 만들었지만, **실제 ICD-11 코딩 자료에서 사망 예측력을 검증한 연구는 이번 검색 범위에서 찾지 못했다**.

## C6. Nikiema et al. 2024 — Impact of transitioning to ICD-11 on comorbidity indices
JAMIA 31(7) · PMID [38489540](https://pubmed.ncbi.nlm.nih.gov/38489540/) · doi:10.1093/jamia/ocae046 · PDF: [papers/38489540_Nikiema2024.pdf](../papers/38489540_Nikiema2024.pdf)

- **설계**: MIMIC-IV + ICD-9-CM/ICD-10-CM → ICD-11-MMS 매핑 표로, ICD-11로 표현 가능한 인구를 구성하고 버전별 Charlson(CCI)·Elixhauser(ECI) 분포와 가중치 재추정을 비교.
- **결과**: ICD 버전에 따라 (1) 인구의 지수 분포가 달라지고 (2) 재가중 시 동반질환 범주 가중치가 바뀐다. 부산물로 **CCI/ECI 각 구성요소의 ICD-11-MMS 코드 목록**을 만들었다.
- **한계(저자)**: 매핑 표 기반 시뮬레이션이라 실제 코더의 코드 선택(지침, 시간, 사용자)은 반영 못 함. **종단(longitudinal) 분석 영향은 다루지 않음**.
- **C5와의 관계**: Quan 2005의 ICD-11판 첫 시도. 그러나 실제 ICD-11 코딩 자료로의 예측력(C-statistic) 검증은 아직 없다.
