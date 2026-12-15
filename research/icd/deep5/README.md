# 15 흔한 질병 5개 전체 논문 검토 (PC 실행)

대상: 고혈압(HTN), 2형 당뇨(T2D), 만성 콩팥병(CKD), 골관절염(OA), 우울장애(DEP).
범위: PubMed, 해당 질병이 주요 주제(MeSH major)인 2016~2025년 논문 전체 (약 27만 편).

## PC에서 실행

```bash
git fetch origin claude/project-thread-i3xzvp
git checkout claude/project-thread-i3xzvp
git pull
python --version            # 3.9 이상, 추가 패키지 필요 없음
set NCBI_EMAIL=본인메일      # Windows (macOS/Linux는 export NCBI_EMAIL=...)
set NCBI_API_KEY=키          # 선택. 있으면 3배 빠름 (NCBI 계정 설정에서 무료 발급)
python src/deep5.py all     # 수집 + 분석
```

- 수집은 NCBI 권고 시간(미국 동부 밤 9시~새벽 5시 = 한국 오전 11시~오후 7시, 주말은 종일)에만 진행되고, 그 밖의 시간에는 10분마다 확인하며 기다려요. 중간에 꺼도 다시 실행하면 이어서 받아요.
- 원본은 `data/deep5/*.jsonl`에 저장되고 Git에 올라가지 않아요 (약 1~2GB).
- 분석 결과만 `research/icd/deep5/<질병>/summary.json`에 생겨요. 끝나면 아래처럼 올려 주세요.

```bash
git add research/icd/deep5
git commit -m "deep5 results"
git push origin claude/project-thread-i3xzvp
```

## 분석 내용 (summary.json)

- `holes_subheading_x_method`: 질병의 하위 주제(유전, 약물치료, 역학 등) × 연구 방법 표에서 기대치의 25% 이하인 빈 칸
- `holes_context_x_method`: 함께 다룬 주요 주제(비만, 심부전 등 상위 60개) × 방법의 빈 칸
- `holes_population_x_method`: 소아·노인·임신 × 방법의 빈 칸
- `method_growth`: 방법별 2016~2020 대비 2021~2025 증가
- `author_gap_by_facet`: 저자가 결론에 "아직 모른다/더 연구 필요"를 쓴 논문 비율이 높은 주제와 예시 문장
