# F60 성격장애: 혈장 단백질 → 경계성 성격장애 MR 설계 (2026-12-15)

## 질문
어떤 혈장 단백질이 경계성 성격장애(BPD) 위험에 인과적으로 관여하는가? 약물 표적이 될 만한 것이 있는가?

## 데이터 (모두 계정 없이 받을 수 있는지 13번 워크플로로 확인 중)

| 데이터 | 내용 | 접근 |
|---|---|---|
| BPD GWAS (PGC bpd2025) | 유럽계 12,339 사례, 11개 좌위 ([medRxiv](https://www.medrxiv.org/content/10.1101/2024.11.12.24316957.full.pdf), Nat Genet) | 공개, figshare 10.6084/m9.figshare.30777305 ([PGC](https://pgc.unc.edu/forresearchers/download-results/)) |
| UKB-PPP pQTL | Olink 약 2,900개 단백질, 54,000명 ([Sun 2023](https://doi.org/10.1038/s41586-023-06592-6)) | 전체 요약통계는 Synapse 등록 필요 ([AWS 등록부](https://registry.opendata.aws/ukbppp/)). 논문 보충표의 cis-pQTL 선두 변이는 공개 |
| FinnGen F5_PERSO 등 | 재현용 | 공개 요약통계 |

## 분석
1. 보충표의 cis-pQTL 선두 변이를 도구변수로 쓰는 단백질별 Wald ratio MR (Bonferroni 보정)
2. 의미 있는 단백질은 Steiger 방향성 검정, 좌위 주변 공동국재(전체 pQTL이 필요하면 Synapse 등록)
3. FinnGen 성격장애 엔드포인트로 재현
4. 약물 표적 데이터베이스(DGIdb/ChEMBL) 연결

## 선행연구 확인
PubMed "BPD + MR + 단백질/pQTL/약물표적" 0건 (2026-12-15). 원 GWAS는 유전자 수준 약물 표적 분석만 했고 단백질 MR은 하지 않음 (medRxiv 본문 기준).

## 위험
- BPD 사례가 1만 2천 명으로 정신질환 GWAS 중 작은 편이라 검정력이 제한적.
- 원 GWAS 저자 그룹이 후속으로 같은 분석을 할 가능성이 높음. 빨리 해야 의미 있음.
