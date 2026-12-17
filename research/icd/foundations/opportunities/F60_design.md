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

## 1차 결과 (14번 워크플로, 2026-12-15)

- cis-pQTL이 있는 단백질 1,974개 중 BPD GWAS에서 도구변수를 찾은 1,246개를 검정 (rsID 미일치·회문 변이 제외).
- **Bonferroni 유의 0개** (주 분석: UKB 제외 버전, 표본 중복 없음). p<1e-3은 10개로, 무작위 기대치 약 1.2개보다 많지만 MHC(BTN3A2, BTN2A1)와 AMY2A/B처럼 같은 좌위가 겹침.
- 상위 명목 신호: CD300LG(OR 0.87/SD), SCG3(1.10), TWF2, BTN3A2, DNM1(0.82), HAVCR1. 세 가지 결과 버전에서 방향과 크기가 일관됨. SCG3(세크레토그라닌 III)와 DNM1(다이나민 1)은 신경 분비·시냅스 단백질이라 생물학적으로 그럴듯함.
- 결과 파일: `f60_mr/mr_results.json`.

## 판정
신규성은 있지만 **결과가 음성(null)**. BPD 사례 1만 2천 명으로는 검정력이 부족함. 단독 논문 가치는 낮고, (a) 다음 BPD GWAS 확장 때 다시 돌리거나 (b) 정신질환 여러 개를 묶은 단백체 MR 논문의 한 부분으로 쓰는 게 현실적. 유력에서 **조건부**로 내림.
