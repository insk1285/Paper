# G. 유망 후보 관련 원문 정독 (E2)

작성일 2026-12-14. 대상은 consensus gap screen(03·05)에서 안정적으로 남은 두 후보
`CG_L03_cellulitis_host_response_omics`, `CG_I26_acute_pe_to_cteph_transition_single_cell`.
아래 8편은 PMC Open Access 원문 전체(방법·결과·한계)를 읽었다. PDF는 `../papers/`에 라이선스와 함께 보관.

증거 수준: 방법과 수치를 원문에서 직접 확인한 항목만 E2. 다른 데이터베이스(Embase, KCI)
완결성 검색은 아직 안 했으므로 두 후보 모두 `validated_novelty=false` 유지.

---

## G1. 봉와직염(L03) 숙주 반응 오믹스

### G1-1. Pallin 2016, PLoS One (PMID 27656884, PMC5033594, CC BY)
"Toward an Objective Diagnostic Test for Bacterial Cellulitis"
- 설계: 보스턴 응급실 파일럿. 28명(임상적 봉와직염 15, 비감염성 피부염 6, 정상 7).
- 확진: 생검 배양·16S·조직병리로 세균 확인된 것은 15명 중 **3명(20%)뿐**.
- 측정: NanoString GX Immunology V2(594 유전자), 피부 생검과 PAXgene 혈액.
- 결과: 확진군에서 HLA-DQA1이 34배 높음, p≤0.01 유전자 25개. 프로칼시토닌은 확진군 전원 검출 한계 미만.
- 한계: 파일럿, 표본 극소, 다중검정 보정 없음, 진단 기업(bioMérieux) 후원. 저자 스스로 "더 큰 표본에서 면역 시그니처 탐색 필요"라고 결론.
- 시사점: 10년이 지난 지금도 이 연구가 사실상 유일한 인간 숙주 반응 전사체 시도다. 핵심 난제는 **기준 진단(reference standard)이 없다**는 점. 임상 진단의 80%가 미생물학적으로 확인되지 않는다.

### G1-2. Yan 2026, proteome-wide MR, Clin Cosmet Investig Dermatol (PMID 41799426, PMC12966800, CC BY-NC)
- 설계: deCODE pQTL(아이슬란드인 35,559명, 단백질 4,907개) → FinnGen R12 결과변수(단독, 봉와직염, 농양).
- 검증: SMR/HEIDI(eQTLGen), colocalization PPH4≥0.8.
- 결과: 봉와직염에 CSK, ULK3(SMR에서 METAP1 추가). 피부 세균감염 전반 후보로 FN1, ULK3, CSK, ARHGAP25, ENTPD6.
- 한계: 유럽계 단일, 결과변수가 등록부 ICD 코드(오분류 가능), 조직 수준 검증 없음.
- 시사점: "봉와직염 MR이 0건"은 아니다. 이 MR이 첫 신호를 줬으니 **조직·혈액 단백체로 CSK/ULK3/FN1을 확인하는 연구**가 자연스러운 다음 단계.

### G1-3. LaRock 2026, mBio (PMID 42690049, PMC13712856, CC BY)
- 인간 피지의 sapienic acid가 A군 연쇄상구균의 streptolysin S를 유도해 중증도를 높인다는 연구. 세균 RNA-seq와 마우스 모델.
- **병원체 쪽** 연구로, 인간 숙주 반응 오믹스 공백을 채우지 않는다.

### G1 결론: 후보 유지, 질문을 좁힘
- 공백 확인: 인간 숙주(피부·혈액) 전사체/단백체로 봉와직염을 진단하거나 재발을 예측한 연구는 파일럿 1편뿐.
- 다듬은 질문: "미생물학적으로 확진된 봉와직염과 유사질환(pseudocellulitis: 정체성 피부염, 지방피부경화증 등)을 구분하는 숙주 반응 시그니처, 그리고 MR이 지목한 CSK·ULK3·FN1의 조직 수준 검증."
- 설계상 주의: 기준 진단 부재가 최대 난관. 확진 정의(배양/16S/항생제 반응/전문가 판정 복합)를 먼저 정해야 한다.

---

## G2. 급성 폐색전증(I26) → CTEPH(I27.2) 전이

### G2-1. Chen M 2026 (교신 Deng), J Transl Med (PMID 42210291, PMC13411968, CC BY-NC-ND)
"The MCP-1/CCR2–CD16⁺ monocyte axis drives thrombus fibrosis in CTEPH"
- **급성 PE 혈전 단일세포 분석이 이미 있다.** 카테터 흡인 혈전 5명, 24,399개 세포. CD16⁺ 단핵구가 섬유화 프로그램을 띠고 CCL 신호망의 허브.
- 다기관 코호트: CTEPH 32, 급성 PE 30, 정상 20. 혈장 MCP-1은 급성 PE > CTEPH > 정상.
- CD16⁺ 단핵구는 CTEPH에서 증가하고 중증도와 상관. IVC 결찰 마우스에서 CCR2 억제제(RS102895)가 M2 대식세포와 섬유화를 줄임.
- 한계(저자 기술): 급성 PE군은 단핵구 면역표현형 분석 불가(MCP-1만 측정). 단면 연구. **"급성 PE 환자를 추적하는 전향적 종단 코호트가 필요하다"**고 명시.
- 데이터: 요청 시 제공(공개 저장소 없음).

### G2-2. Chen M 등 2024, Front Immunol (PMID 39192976, PMC11347785, CC BY)
- CTEPH PBMC scRNA(미치료 3, 치료 2, 정상 3) + PEA 조직 3명, 77,501개 세포. 유세포로 CTEPD 15 vs 정상 15 검증. 쥐 모델.
- CD16⁺ 단핵구 증가. **GEO GSE274381** 공개. 외부 데이터 GSE224143(PEA 조직) 활용.

### G2-3. Kitano 2025, JAHA (PMID 41025474, PMC12684505, CC BY-NC)
- 뇌혈전(혈전제거술) 3쌍 RNA-seq, 면역염색 66예. SPP1⁺ 단핵구/대식세포가 세포외기질 형성 핵심.
- CTEPH 혈전 scRNA 공개자료 **PRJNA929967**(Viswanathan 등)와 GSE216009 재분석.

### G2-4. Jafari 등 2025, Nat Cardiovasc Res (PMID 40615581, PMC12259468, CC BY)
- CTEPH 환자 PEA 전후 우심실 생검 RNA-seq(탐색 14, 확증 71~88). 세포외기질 전사 변화가 우심실 리모델링과 회복을 좌우.
- 폐혈관이 아닌 **우심실** 연구로, 전이 질문과는 직접 겹치지 않음.

### G2-5. Gromadziński 2023, BMC Genomics (PMID 36624378, PMC9830730, CC BY)
- 돼지 실험적 PE 모델의 폐동맥 RNA-seq(DEG 473, lncRNA 46, ASE). 동물 모델, 인간 데이터 아님.

### G2 결론: 후보 유지, 질문을 다시 좁힘
- 수정: "급성 PE 단일세포 연구가 없다"는 03·05 화면의 전제는 **틀렸다**(Chen 2026, n=5).
- 남는 공백: 급성 PE 직후 혈액/혈전의 세포 상태를 측정하고 **수개월 뒤 CTEPH 발생 여부까지 추적한 종단 연구는 없다.** 저자들도 이를 다음 과제로 명시했다.
- 다듬은 질문: "급성 PE 진단 시점의 CD16⁺/SPP1⁺ 단핵구 프로그램과 MCP-1이 3~6개월 뒤 혈전 미해소·CTEPD/CTEPH를 예측하는가."
- 재사용 가능한 공개 데이터: GSE274381(CTEPH PBMC+PEA), GSE224143(PEA 조직), PRJNA929967(CTEPH 혈전), GSE216009. 급성 PE 종단 데이터는 없음.

---

## 다음 단계
1. GEO/CELLxGENE 데이터 가용성 체크(워크플로 "06") — 봉와직염 피부·혈액, 급성 PE 혈액 데이터셋 유무.
2. 기흉(J93) 선행연구 확인.
3. 최종 후보에 한해 Embase/KCI 완결성 검색.

---

## 추가 (06 공개 데이터·선행연구 확인 반영)
- L03: 2021 리뷰(Goldenberg, PMID 34263717)도 "기준 진단이 없고 바이오마커가 필요하다"고 결론. 공백 판정 유지.
- I26: 급성 PE 이후 CTEPH를 예측하는 **단백질**(SUNSET sPE 2차분석, PMID 37353154: CCL2·CXCL10·PTX3 등 진단·퇴원·3개월) 및 **miRNA**(GSE247365, miR-let7a) 종단 연구가 이미 있다. 남은 공백은 세포 상태 수준의 종단 추적으로 더 좁아짐.
- J93 기흉: 신규 후보 추가. 상세는 [../candidate_data_check/README.md](../candidate_data_check/README.md).
