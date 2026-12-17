# D. ICD 코딩 정확도(행정자료 검증)

## D1. Campbell et al. 2026 — Accuracy of administrative data in ascertaining health conditions: a systematic review
JAMIA Open · PMID [42369823](https://pubmed.ncbi.nlm.nih.gov/42369823/) · doi:10.1093/jamiaopen/ooag109 · PDF: [papers/42369823_Campbell2026.pdf](../papers/42369823_Campbell2026.pdf)

- **무엇**: ICD·DSM 코드의 진단 정확도를 **모든 ICD 장에 걸쳐** 종합한 첫 체계적 고찰(저자 주장). 이 저장소의 "ICD 장 단위" 관점과 가장 잘 맞는 논문.
- **결과**: 280편. **LMIC 연구는 2편뿐**. 자료원은 병원기록 52.1%, 검증은 차트 리뷰 53.6%. 연구 간 IQR: 민감도 44.0–91.4, 특이도 90.0–99.6, PPV 59.4–91.1, NPV 90.0–99.5. 민감도 편차는 내분비·대사(IV), 소화기(XI), 감염(I) 장에서 컸다.
- **한계(저자)**: 단일 코드만 평가, 정교한 알고리즘(다중 코드·약물·검사 결합)의 정확도는 다루지 못함.
- **시사점**: "고소득국 병원자료 외에는 정확도를 모른다"는 결론 → **아시아(한국 건보 청구자료 포함) 장 단위 정확도 근거가 빈틈**.

## D2. Jolley et al. 2015 — Validity of administrative data in recording sepsis
Crit Care 19:139 · PMID [25887596](https://pubmed.ncbi.nlm.nih.gov/25887596/) · doi:10.1186/s13054-015-0847-3 · PDF: [papers/25887596_Jolley2015.pdf](../papers/25887596_Jolley2015.pdf)

- **결과**: 12편, 38개 패혈증 정의, 130개 이상 ICD 코드. PPV 5.6–100%(중앙값 50%), 민감도 5.9–82.3%. 코드가 주진단 위치냐 부진단 위치냐에 따라 PPV 크게 변동.
- **결론**: 퇴원요약 자료만으로 패혈증 발생률을 정확히 추정하기 어렵다.
- **시사점**: 정의가 바뀌는 질환(Sepsis-3)은 코드 정확도가 시점에 따라 흔들림. ICD-11의 sepsis 코딩 변화와 결합하면 재검증 필요.

## D3. McCormick et al. 2015 — Validity of diagnostic codes for acute stroke in administrative databases
PLoS One · PMID [26292280](https://pubmed.ncbi.nlm.nih.gov/26292280/) · doi:10.1371/journal.pone.0135834 · PDF: [papers/26292280_McCormick2015.pdf](../papers/26292280_McCormick2015.pdf)

- **결과**: 77편(1976–2015). 뇌혈관질환 전체(I60–I69) 민감도 대부분 ≥82%, PPV ≥81%. 그러나 **급성 뇌졸중 PPV는 ≤68%**. 아형별 PPV: SAH ≥93%, ICH 89%, 허혈성 82%. 사망진단서 민감도 ≤71%.
- **시사점**: 코드 묶음 수준에서는 좋아도 "급성 사건"을 잡을 땐 정확도가 떨어진다 → 코드 범위 선택이 연구 결과를 좌우. ICD-11에서 뇌졸중이 신경계 장으로 옮겨간 영향 연구 없음.

## D4. Swallow et al. 2024 — ICD-10 coding accuracy for PSP and CBS (Scotland)
J Neurol · PMID [38609666](https://pubmed.ncbi.nlm.nih.gov/38609666/) · doi:10.1007/s00415-024-12280-w · PDF: [papers/38609666_Swallow2024.pdf](../papers/38609666_Swallow2024.pdf)

- **결과**: 기존 검증연구 0편(체계적 고찰). G23.1의 PSP PPV 1.00 그러나 민감도 0.52. CBS는 전용 코드가 없어 PPV 0.20, 민감도 0.17. 사망진단서에는 G23.1 입원 환자 중 38.1%만 동일 코드, 49.0%는 G12.2(운동신경원질환)로 잘못 기록.
- **시사점**: **전용 코드가 없는 희귀 신경퇴행 질환은 ICD 기반 역학이 사실상 불가**. 같은 패턴의 질환을 체계적으로 목록화하는 것이 연구 기회.

## D5. Scohy et al. 2025 — Redistribution of ill-defined deaths (garbage codes) in national mortality databases
Arch Public Health · PMID [40646646](https://pubmed.ncbi.nlm.nih.gov/40646646/) · doi:10.1186/s13690-025-01652-x · PDF: [papers/40646646_Scohy2025.pdf](../papers/40646646_Scohy2025.pdf)

- **무엇**: 벨기에 BeBOD 4단계 확률적 재분배(사전 정의 ICD 코드 → 다중사인 자료 패키지 재분배 → 내부 재분배 → 전체 재분배)를 벨기에·프랑스·슬로베니아에 적용.
- **결과**: 2017년 불명확 사인 비율 34%(BE), 36%(FR), 20%(SI). 대부분 사전 정의 코드(14%)와 MCOD 패키지(11%)로 재분배.
- **한계·제안**: 국가 간 불명확 사인 차이의 원인(코딩 관행) 미분석, 다른 방법과 비교 없음. EU 공통 garbage code 목록 태스크포스 제안.
- **시사점**: ICD-11에서는 garbage code 목록이 새로 정의돼야 한다. 한국 사망원인통계(R코드 비중)에 같은 방법을 적용한 비교 연구는 소수.
