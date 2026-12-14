# 05 재스크리닝 결과 (재매칭 후 robust 278개, 2026-12-14)

실행: [05 Consensus gap rescreen after repair, run 49188740585](https://github.com/insk1285/Paper/actions/runs/49188740585). 재매칭(04)으로 robust가 된 24개(주로 II장 암)를 기존 254개와 합쳐 같은 규칙으로 다시 스크리닝했다.

- robust 후보: 03에서 16건 → 05에서 20건
- **두 스크리닝 모두에서 유지(안정 후보) 14건**: 동료 풀이 바뀌어도 살아남은 후보이며 우선 검토 대상이다
- 03에만 있음 2건, 05에서 새로 나옴 6건: 동료 풀 구성에 민감하므로 보조 후보로 둔다

| 구분 | 코드 | 질환 | 기술 |
| --- | --- | --- | --- |
| 안정 | B05 | Measles | metabolomics |
| 안정 | E84 | Cystic fibrosis | mr |
| 안정 | I26 | Pulmonary embolism | transcriptomics |
| 안정 | I46 | Cardiac arrest | gwas |
| 안정 | I46 | Cardiac arrest | single_cell |
| 안정 | K02 | Dental caries | single_cell |
| 안정 | L03 | Cellulitis | proteomics |
| 안정 | L03 | Cellulitis | single_cell |
| 안정 | L03 | Cellulitis | transcriptomics |
| 안정 | L29 | Pruritus | gwas |
| 안정 | L29 | Pruritus | mr |
| 안정 | M41 | Scoliosis | metabolomics |
| 안정 | M86 | Osteomyelitis | metabolomics |
| 안정 | Q36 | Cleft lip | metabolomics |
| 03만 | I26 | Pulmonary embolism | single_cell |
| 03만 | M41 | Scoliosis | multiomics |
| 05 신규 | A80 | Acute poliomyelitis | transcriptomics |
| 05 신규 | D46 | Myelodysplastic syndromes | mr |
| 05 신규 | J93 | Pneumothorax | gwas |
| 05 신규 | J93 | Pneumothorax | metabolomics |
| 05 신규 | J93 | Pneumothorax | proteomics |
| 05 신규 | J93 | Pneumothorax | transcriptomics |

해석 메모
- 05에서 새로 나온 J93 기흉(GWAS·전사체·프로테옴·대사체)과 D46 골수이형성증후군(MR)은 신규 매칭 코드가 아니다. 동료 풀이 바뀌면서 드러났다. 기흉은 원발성 자연기흉의 유전·분자 기전 연구가 적은 영역일 수 있어 추가로 확인할 가치가 있다.
- I46 심정지 GWAS는 1차 확인에서 매핑 분할(돌연심장사) 산물로 강등했다(consensus_gap/README.md §5).
- E84 MR, K02 단일세포는 구조적 설명이 가능한 후보로, 그대로 제외한다.
