# E. 자동 ICD 코딩과 질병 표현(AI/LLM)

## E1. Khalid et al. 2026 — Recent advances in AI for automated ICD coding: a systematic literature review
J Med Syst · PMID [42461368](https://pubmed.ncbi.nlm.nih.gov/42461368/) · doi:10.1007/s10916-026-02429-7 · PDF: [papers/42461368_Khalid2026.pdf](../papers/42461368_Khalid2026.pdf)

- **설계**: PRISMA, 6개 DB, 2019–2024년, 4,280편 → 54편.
- **결과**: 퇴원요약·EHR·간호기록·병리보고서 대상. **MIMIC-III가 40편에서 주 벤치마크**(ICD-9 약 8,929개 코드), 다수가 Top-50/Top-100 코드로 축소해 평가. 모델 계열: CNN/RNN+attention → 트랜스포머/PLM → 그래프·계층 구조 활용.
- **남은 문제(저자)**: 희귀 코드(<1% 출현) 예측 불량, attention은 설명이 아님, 대부분 영어·ICD-9·미국 ICU 자료.
- **시사점**: **ICD-10/ICD-11, 비영어(한국어 의무기록) 벤치마크가 공백**.

## E2. Soroush et al. 2024 — Large language models are poor medical coders
NEJM AI 1(5) · PMID [42932751](https://pubmed.ncbi.nlm.nih.gov/42932751/) · doi:10.1056/AIdbp2300040 · PDF 없음(구독)

- **설계**: GPT-3.5/4, Gemini Pro, Llama2-70b에 코드 설명을 주고 코드를 맞히게 함(code querying). ICD-9-CM 7,697개, ICD-10-CM 15,950개, CPT 3,673개.
- **결과**: 최고 GPT-4도 정확 일치 ICD-9-CM 45.9%, **ICD-10-CM 33.9%**, CPT 49.8%. 자주 쓰이는 코드·짧은 코드·짧은 설명일수록 정확.
- **결론**: LLM 단독은 코딩에 부적합, 존재하지 않는 코드를 만들어내기도 함.

## E3. Klang et al. 2024 — RAG-enhanced LLMs vs provider-assigned codes for ED ICD-10-CM coding
medRxiv 프리프린트 · PMID [39484238](https://pubmed.ncbi.nlm.nih.gov/39484238/) · doi:10.1101/2024.10.15.24315526 · PDF 없음(PMC OA 재배포 서브셋 아님)

- **설계**: Mount Sinai 응급실 방문 500건(2024년 1–4월), 과거 응급실 방문 1,038,066건(2021–2023)을 검색 자료로 붙인 RAG, 상용·오픈 LLM 9종. 의사 4명 + LLM 2개 패널이 맹검으로 LLM 코드와 **진료 제공자가 부여한 코드**를 비교.
- **결과**: 불일치 200건에서 정확도 선호 GPT-4 447 vs 제공자 277, 특이도 509 vs 181(p<0.001). Llama-3.1-70B도 RAG로 218 vs 90.
- **E2와의 대비**: "LLM 단독은 코드 조회에 약하지만 과거 코딩 사례를 검색해 붙이면 제공자 코드보다 선호된다"는 그림. 단, 비교 대상이 전문 코더가 아니라 제공자 코드이고, 정확 일치율이 아닌 선호 판정 방식이며, 동료 심사 전 프리프린트.
- **시사점**: **ICD-11 Coding Tool/API(공식 코드 사전)를 retrieval 백엔드로 쓰는 LLM 코더**는 자연스러운 다음 단계인데, 관련 평가 연구는 이번 검색에서 찾지 못함.

## E4. Lee et al. 2023 — ICD2Vec: mathematical representation of diseases
J Biomed Inform 141:104361 · PMID [37054960](https://pubmed.ncbi.nlm.nih.gov/37054960/) · doi:10.1016/j.jbi.2023.104361 · PDF 없음(구독)

- **무엇**: ICD-10 코드를 벡터로 임베딩(증상 설명과의 의미 합성성 확인). 개인 질병 이력을 합친 위험점수 IRIS를 만들어 8개 질환 발생 위험 예측.
- **결과**: COVID-19와 가장 가까운 질환이 감기(J00), 바이러스성 출혈열(A99), 두창(B03). 관상동맥질환 IRIS HR 2.15(95% CI 2.02–2.28), AUROC 0.587. 코사인 유사도가 생물학적 관계와 유의하게 연관.
- **시사점**: 한국 저자 연구로, ICD 코드 자체를 "학습 가능한 표현"으로 본 관점. **ICD-11 Foundation 그래프 구조를 이용한 임베딩**은 확장 방향.
