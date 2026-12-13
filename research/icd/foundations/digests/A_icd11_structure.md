# A. ICD-11 구조와 새 기능

## A1. Harrison et al. 2021 — ICD-11: an international classification of diseases for the twenty-first century
BMC Med Inform Decis Mak 21(Suppl 6):206 · PMID [34753471](https://pubmed.ncbi.nlm.nih.gov/34753471/) · doi:10.1186/s12911-021-01534-6 · PDF: [papers/34753471_Harrison2021.pdf](../papers/34753471_Harrison2021.pdf)

- **무엇**: ICD-11의 설계 철학과 ICD-10 대비 변화를 정리한 WHO 측 개관 논문. ICD를 처음 공부할 때 1순위.
- **핵심 내용**
  - 정보 프레임워크 3층: **Foundation**(의미 지식베이스) – 연결된 생의학 온톨로지 – Foundation에서 파생된 **분류(MMS 등 linearization)**.
  - 다중 부모(polyhierarchy): 뇌졸중은 MMS에서 신경계 장에 주 위치, 순환기 장(ICD-10 위치)에도 참조.
  - 새 장: 면역계, 수면-각성, 성건강 관련 상태, 전통의학, 기능평가(V), 확장코드(X).
  - 온라인 Coding Tool·API·다국어 지원으로 "디지털 시대용" 분류. ICD-10은 120개국 이상, 43개 언어에서 사용 중.
  - 장 구성과 순서는 ICD-10과 비슷하게 유지 → 큰 틀의 비교 가능성은 남김.
- **연구에 주는 시사점**: 구조가 달라졌기 때문에 ICD-10 기반 시계열/코호트 정의는 그대로 옮겨지지 않는다. Foundation이 온톨로지 역할을 하므로 MeSH·SNOMED·MONDO와의 연결 방식도 바뀐다.

## A2. Mabon et al. 2022 — Postcoordination of codes in ICD-11
BMC Med Inform Decis Mak · PMID [35581649](https://pubmed.ncbi.nlm.nih.gov/35581649/) · doi:10.1186/s12911-022-01876-9 · PDF: [papers/35581649_Mabon2022.pdf](../papers/35581649_Mabon2022.pdf)

- **무엇**: ICD-11 최대 신기능인 postcoordination(코드 클러스터링)의 원리·도구·예시.
- **핵심 내용**
  - Stem code에 extension code(중증도, 해부학 부위, 좌우, 조직병리, 진단 시점 등)나 다른 stem code를 `&`/`/`로 연결해 하나의 임상 개념을 표현. 클러스터는 보고 시 묶여서 유지됨.
  - 한계: 일부 stem code에 필요한 축이 없음(예: 심도 난청 AB51.Z에 중증도 축 없음) → 수동 결합 또는 유지보수 플랫폼에 제안.
- **시사점**: 같은 질환이 클러스터 형태에 따라 여러 방식으로 기록될 수 있다 → **분석 단위(stem만? 클러스터 전체?)를 어떻게 정할지**가 향후 ICD-11 자료 분석의 핵심 방법론 문제.

## A3. Reed et al. 2019 — Innovations and changes in the ICD-11 classification of mental, behavioural and neurodevelopmental disorders
World Psychiatry 18(1):3–19 · PMID [30600616](https://pubmed.ncbi.nlm.nih.gov/30600616/) · doi:10.1002/wps.20611 · PDF 없음(PMC OA 재배포 데이터셋 미포함, PMC6313247에서 무료 열람 가능)

- **무엇**: 정신·행동·신경발달 장애 장의 변화. 임상 유용성과 전 세계 적용성을 원칙으로 한, 가장 광범위하게 국제적·다언어로 진행된 개정.
- **핵심 내용**: 차원(dimensional) 접근 도입(예: 성격장애를 유형 대신 중증도 + 특성 영역으로), 신설 진단(복합 PTSD, 지속적 비탄장애, 게임이용장애 등), 임상기술 및 진단지침(CDDG) 발행.
- **시사점**: 장별로 변화 폭이 매우 다르다. 정신건강 장은 "같은 이름, 다른 정의"가 많아 ICD-10↔11 비교 연구에서 특히 주의 필요. 한국에서는 게임이용장애의 KCD 반영 여부가 정책 이슈.

## A4. Southern et al. 2025 — New ICD-11 features for coding late sequelae and chronic post-procedural conditions
BMC Med Inform Decis Mak · PMID [40883716](https://pubmed.ncbi.nlm.nih.gov/40883716/) · doi:10.1186/s12911-025-03121-5 · PDF: [papers/40883716_Southern2025.pdf](../papers/40883716_Southern2025.pdf)

- **무엇**: 후유증(late effects)·시술 후 만성 상태를 ICD-11에서 어떻게 코딩하는지 예시와 함께 설명.
- **핵심 내용**: ICD-10은 현재 상태 코드 + T90–T98 등 후유증 코드를 따로 붙이는 방식이라 인과 연결이 약했다. ICD-11은 precoordinated 코드 또는 postcoordination 클러스터로 "원인 → 현재 상태"를 연결하고, 좌우·진단 시점 extension(예: XK8G 왼쪽)으로 보강.
- **시사점**: 장기 후유증(롱코비드, 뇌졸중 후 장애, 암 생존자 합병증) 연구에서 ICD-11이 ICD-10보다 정보량이 많을 수 있다. 실제 코딩 현장에서 이 기능이 얼마나 쓰이는지는 아직 데이터가 거의 없다.

## A5. Quan et al. 2025 — Coding mechanisms for main condition in ICD-11
BMC Med Inform Decis Mak 25(Suppl 6):387 · PMID [40640794](https://pubmed.ncbi.nlm.nih.gov/40640794/) · doi:10.1186/s12911-025-03069-6 · PDF: [papers/40640794_Quan2025.pdf](../papers/40640794_Quan2025.pdf)

- **무엇**: 입원 1건마다 붙는 "주진단(main condition)"의 정의가 나라마다 달랐다: (1) 입원 당시 사유, (2) 퇴원 시점에 파악된 입원 사유, (3) 자원·재원일을 가장 많이 쓴 상태. ICD-11은 주진단 코딩 규칙을 표준화했다.
- **시사점**: 국가 간 입원 통계 비교 가능성이 높아질 수 있지만, **기존 국가 기준에서 ICD-11 기준으로 바뀌는 순간 주진단 분포 자체가 이동**한다. 한국 건강보험 청구의 주상병 규칙과 ICD-11 규칙의 차이를 정량화한 연구는 찾지 못함.
