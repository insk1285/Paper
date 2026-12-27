# 원고 수치 대조 기록 (2026-12-27)

대조 대상: atlas216st.json, power.txt, chd_rep.txt, t2d_steiger.txt, t2d_rep.txt, atlas_sens.txt, manuscript/tables/table1_instruments.csv

## 일치 확인
- 216쌍, 명목 유의 47, Bonferroni 7(p<2.3e-4), 질병 54개 중 27개 명목 신호 없음
- 전해질별 도구변수 158/165/146/171, 사례 수 1,106~154,630
- 최소검출 OR 중앙값 1.19, 162/216, 14쌍(OR 1.11)
- K-고혈압 OR 0.69 (0.60-0.80) p=9.9e-7, Steiger 후 0.74, 가지치기 0.64, MVMR 0.63(원본 0.635/0.628)
- K-CKD OR 1.32, 가중중앙값 1.08(p=0.36), eGFR 제거 1.13(p=0.073)
- 염소-관상동맥 Aragam: 0.906(0.838-0.980) p=0.013, 중앙값 p=0.098, 지질 제거 0.960 p=0.30, MVMR 0.996 p=0.92
- 염소-T2D Xue: 0.648 p=0.0027, Q 2049(108 df), Steiger 후 0.831, Q 419
- 나트륨-T2D 0.744 p=0.0013 → 0.931 p=0.14

## 수정한 값
| 위치 | 이전 | 수정 | 이유 |
|---|---|---|---|
| 토론, 이질성 문단 K-심부전 | OR 0.89 | OR 0.90 | atlas216st.json 값 0.896 |
| 3.5절 염소-T2D FinnGen 원값 | OR 0.640 | OR 0.638 | 같은 문단의 Steiger 값(0.828, Q 721)과 동일 분석(k=147, t2d_steiger.txt) |
| 초록 결과 | "none survived replication" | "apart from the potassium positive control, none survived both Steiger filtering and replication" | 염소-T2D는 복제됐으나 Steiger에서 탈락, 원 문장은 본문과 어긋남 |

## 남은 불일치(수정하지 않음, Kim 확인 필요)
- 염소-T2D FinnGen은 두 분석이 약간 다름: 전용 분석(k=147) Steiger 후 0.828/Q 721, 아틀라스 일괄(k=146) 0.832/Q 712. 원고는 전용 분석 값을 쓴다. 아틀라스 표(Table 2/3, 보충표)는 0.832 쪽이라 표와 본문이 0.004 차이남.

## 2차 수정 (코디네이터 지적 반영)
| 위치 | 전 | 후 | 이유 |
|---|---|---|---|
| 초록 복제 문장 | 염소-당뇨가 탈락했다는 뜻으로 읽힘 | 염소-당뇨는 Steiger 후에도 두 코호트에서 명목 유의(FinnGen p=5.7e-4, Xue p=0.006)이나 Bonferroni 미충족, Xue 가중 중앙값 null(p=0.064), 잔여 Q 712로 "약해졌지만 남은 미해결 신호"로 기술 | atlas216st.json st_p 5.7e-4 > 2.3e-4, st_med/st_clean/st_mvmr p=0.0076/0.0104/0.0063 |
| 3.1절 | "after Steiger filtering, two" | 세 쌍을 명시하고 탈락 기준(Bonferroni)을 밝힘 | 기준 불명확 |
| 3.5절 | "Steiger removed exactly these variants" | FinnGen에서 5개 중 4개(THADA 제외)와 2개 추가, Xue에서 3개 | t2d_steiger.txt와 steiger_dropped_rs |
| 3.5절 | 0.828 / Q 721 | 0.832 / Q 712 (아틀라스 기본), Xue 0.831/Q 419는 전용 분석으로 표기 | 일괄 분석 값으로 통일 |
| 표 2 | p=0.000 표기 | 과학적 표기(예 5.7e-09), 염소-당뇨 복제 칸 상세화 | 반올림 오류 |

## 3차 대조: 초록 남은 숫자, 그림 5개, 해석 일관성
확인함
- 초록 Methods/Results: n 412,513~421,503, 도구변수 146~171, 사례 1,106~154,630 (표 1과 결과 파일 일치)
- 그림 1: 2,720쌍=40x68, 파란 점 4개 전해질+회색 36개 (gap_beyond_albumin_scan.csv 구조와 일치)
- 그림 2: 이중 별표 7칸은 Bonferroni 7쌍과 일치, 별표 합계는 코드로 확인(아래 보고)
- 그림 3: Aragam 0.91/0.96/0.94와 k=159/133/92 일치, FinnGen 7개 endpoint OR 0.81~0.85 일치, 사례 17,428~56,650 일치
- 그림 5: 24/21/25/24%, 24/16/24/22% 일치
수정함
- 그림 4: 범례와 CCND2 주석이 겹쳐 있어 위치를 옮김. 제목을 "가장 강한 당뇨 좌위를 제거하면 효과가 약 절반으로 줄지만 약한 신호는 남는다"로 변경
- 그림 3/4 설명에 전용 분석 값과 아틀라스 값의 차이를 명시
- 결론 문단에 염소-당뇨 "미해결 신호"를 반영
확인 못 함
- 그림 2 각 칸의 색이 실제 OR과 맞는지는 눈으로 대표 칸만 확인
- 그림 4의 개별 점 위치는 원본 행 데이터와 대조하지 않음

## Continuous eGFR supplement (section 3.7)
Table values copied from `egfr_atlas.json` / `egfr_atlas.py` output (k, IVW, median, drop eGFR p<5e-8, drop BP/BMI/HbA1c loci, Steiger, MVMR). K reverse (beta -0.84, p 9.0e-5) and K pilot IVW (-0.0139, 1.8e-4, 247 instruments) are quoted from branch claude/project-thread-o86n7u (k_egfr_mr_pilot.md), not re-run here. Instrument loss 34-42% computed as 1 - matched/instruments (160/244, 154/251, 151/261, 169/263). Unit confirmed: Wuttke 2019 Methods state models were fitted to log(eGFR) (PMC6698888). Reverse table copied from egfr_rev.json (202 instruments, 193 usable; K IVW -0.875 vs pilot -0.84 with 197 instruments, consistent).
