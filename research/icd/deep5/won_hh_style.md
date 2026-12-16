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

## Method, evidence-gap and scale style (the owner's focus, 2026-12-16)

Read from the gap sentences in the abstracts of his 44 first/last-author papers.

### The evidence gaps he fills (six types)

| Gap he states | What he does | Examples |
|---|---|---|
| G1 association seen in observational studies, causality unknown | two-sample MR, often one exposure x many outcomes | leisure activity -> CVD, adiposity -> 19 GI diseases, Abeta/tau -> AD, 14 micronutrients -> 22 cancers |
| G2 genetics studied only in Europeans | East Asian / cross-ancestry GWAS, PRS transferability | serum urate (1.03 M), well-being, educational attainment, amyloid PET (SORL1), AD PRS |
| G3 components studied one by one, shared architecture unknown | Genomic SEM, multivariate GWAS, bivariate mixture models | metabolic syndrome (5 M), obesity endotypes (2 M), alcohol use x 11 psychiatric disorders |
| G4 loci known, causal genes or proteins unknown | eQTL/pQTL MR + colocalization + single-cell | dyslipidemia targets, alcohol-use targets, psoriasis cell subtypes, SORL1 in microglia |
| G5 how far lifestyle offsets genetic risk is unknown | PRS x lifestyle in UK Biobank | obesity and obesity-related morbidity (Cell Metab 2024) |
| G6 a new phenotype has no genetic architecture yet | GWAS of a new or ML-derived phenotype | occupational attainment, creativity, TLCPD, plasma pTau217 |

Never: RCTs, primary prospective data collection, claims-based drug comparisons, wet-lab-first studies.

### Scale

- Mostly secondary analysis of public GWAS summary statistics and UK Biobank: hundreds of thousands to millions of people
  (psoriasis 1.13 M, urate 1.03 M, micronutrients 0.94 M, obesity 2 M, metabolic syndrome 5 M).
- Korean in-house cohorts are small (K-ROAD 3.4 k, pTau217 2 k, WGS 1.6 k, NTM 1.9 k) and are used as the East Asian
  discovery or replication arm next to large European data.
- Breadth: many exposures x many outcomes in one paper (11, 16, 19, 22 or 97 outcomes); phenome-wide scans.
- Standard package: discovery -> replication -> MR sensitivity analyses -> colocalization -> PheWAS / triangulation.
- Small core team (1-2 students) with Broad Institute collaborators; little cost beyond compute.

### What this means for deep5 gap screening

- Keep evidence gaps of type G1 only when the exposure has genetic instruments (biomarkers, body traits, behaviours, drug
  targets, protein/gene expression). Drop exposures without instruments (air pollution, healthcare access, registries).
- Turn the region angle into "MR or GWAS exists in Europeans but not in East Asians" (G2), counted on genetic papers only,
  rather than the share of all papers.
- Score G3 when several of our five diseases share a facet but no multi-trait genetic paper exists.
- Expected size of a fitting project: public summary statistics (+ BBJ / KoGES / UK Biobank), N exposures x M outcomes,
  no new data collection.
