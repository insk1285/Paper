# Research style of Prof. Hong-Hee Won (SAIHST, SKKU / Samsung Medical Center)

Sources: his 2026-11 lecture slides "Integrative analysis of multiomics data" (121 slides, owner's Downloads folder),
and PubMed: `(Won HH[au]) AND (Sungkyunkwan OR Samsung OR SAIHST OR Broad OR Massachusetts OR Harvard)[ad]`,
188 papers 2007-2026 (fetched 2026-12-16). Authorship position read from the PubMed author list.

## Output

- 188 papers; strong growth since 2021: 18, 19, 15, 20, 31 (2025), 22 (2026 so far).
- Position: last author 40, first 8, second 16, middle 124 (large consortia: GWAS, biobanks).
- Journals as first/last author: Nat Commun 5, Nat Hum Behav 3, Nat Genet 2, Am J Psychiatry 2; also Cell Metab, Cell Rep Med,
  Eur Heart J, BMC Med, EBioMedicine, Alzheimers Dement.

## Methods (keyword counts over title+abstract; all papers / first-or-last-author papers)

| Method | all | lead |
|---|---:|---:|
| GWAS (incl. meta-analysis) | 65 | 27 |
| Multi-ancestry / East Asian / Korean | 68 | 19 |
| Mendelian randomization | 21 | 16 |
| Polygenic score | 35 | 13 |
| eQTL / pQTL / TWAS / colocalization | 22 | 8 |
| Genetic correlation / Genomic SEM / LDSC | 12 | 8 |
| Single-cell | 13 | 6 |
| Drug target prioritization | 11 | 3 |

MR is the method he leads most often relative to how often he uses it (16 of 21 papers as first or last author).

## Diseases (all / lead)

Psychiatric 46/11 (alcohol use, depression, schizophrenia, well-being, irritability, creativity), diabetes-obesity-metabolic 36/10,
dementia/Alzheimer 28/10, coronary/CVD 37/6, cancer 31/7, lipids 18/4, hypertension 9/3, liver 7/3, kidney 5/1.

## Recurring paper templates

1. **Genetic architecture of trait X, cross-ancestry**: East Asian (Korean cohorts) vs European GWAS, shared and specific loci.
   Examples: subjective well-being (Nat Hum Behav 2022), educational attainment (Nat Hum Behav 2024), serum urate (Nat Commun 2024),
   amyloid PET GWAS finding a SORL1 locus 10x more common in East Asians (Nat Commun 2025).
2. **Shared components across many traits**: Genomic SEM / multivariate GWAS. Examples: metabolic syndrome in 5 million people
   (Nat Genet 2024), 11 obesity endotypes / metabolically healthy vs unhealthy obesity (medRxiv 2025; in revision at Nat Metab).
3. **MR atlas, one exposure x many outcomes**: 14 micronutrients x 22 cancers (BMC Med 2023), adiposity x 19 GI diseases
   (Obesity 2023), lipids x 97 diseases, leisure and social activities x CVD (Nat Cardiovasc Res 2025), alcohol use x psychiatric
   disorders (Am J Psychiatry 2025).
4. **GWAS -> multi-omics -> drug targets**: eQTL/pQTL MR plus colocalization to prioritize genes, using "genetic support raises
   drug success 2.6x". Examples: dyslipidemia targets (Cell Rep Med 2023), problematic alcohol use targets (EBioMedicine 2025),
   psoriasis GWAS + single-cell (Nat Commun 2026).
5. **Polygenic scores in practice**: genetic risk x lifestyle (Cell Metab 2024), PGS-personalized BMI thresholds in European and
   East Asian biobanks (Am J Prev Cardiol 2026), AD PRS transferability across populations (JAMA Netw Open 2022).

Data he relies on: UK Biobank, All of Us, GTEx, FinnGen/BBJ-type summary statistics, Korean cohorts (K-ROAD, Samsung Medical
Center), single-cell eQTL resources. Closing message of the lecture: triangulate several lines of evidence, DNA -> RNA -> protein
-> endophenotype -> disease.

## Fit with the deep5 candidates (to check against the 10-year results)

- **Candidate A (kidney function -> CAD / mortality MR, East Asian)**: same template as 1 + 3; strong fit.
- **Candidate B (antihypertensive class comparison, NHIS)**: a claims-data design, not his style as is. The genetic version,
  drug-target MR of antihypertensive classes (he cites the JAMA Psychiatry 2021 antihypertensive-target MR in his lecture),
  in East Asians and against kidney, cardiovascular and depression outcomes, would fit templates 3 + 4. Prior work not yet checked.
- **Air pollution -> T2D / CKD (2023-2025 evidence-gap signal)**: weak fit. Pollution exposure has no strong genetic instruments,
  so MR here is hard to defend; a cohort or quasi-experimental design would be needed.
- **Gut microbiome demand (depression, CKD)**: outside his lead areas.
- **Shared genetics of the five diseases (HTN, T2D, CKD, OA, depression)**: template 2 (Genomic SEM). Overlap with existing
  cross-trait work not yet checked.
