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
