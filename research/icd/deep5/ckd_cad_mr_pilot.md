# East Asian kidney function -> coronary artery disease (CAD): MR pilot (2026-12-17)

Chosen by Kim on 2026-12-17 after the albumin <-> kidney function pilot came out null.

## Data (all public summary statistics)
| Role | GWAS | N | Source |
|---|---|---|---|
| Exposure (clean) | Taiwan Biobank serum creatinine, GCST90278624 | 92,615 Taiwanese | GWAS Catalog FTP, md5 checked |
| Kidney filter | Taiwan Biobank blood urea nitrogen (BUN), GCST90278623 | 92,615 | GWAS Catalog FTP, md5 checked |
| Exposure (check) | BBJ eGFR, hum0197.v5 (instruments from the albumin pilot) | 154,633 Japanese | humandbs |
| Outcome | BBJ CAD, hum0197.v5.gwas.CAD.v1 (SAIGE) | 32,512 cases / 146,214 controls | humandbs (pheweb.jp link) |

Taiwan and Japan samples do not overlap. BBJ eGFR and BBJ CAD come from the same cohort (overlap).

## Instruments
Creatinine: 5,912 SNVs at p<5e-8 -> 81 after EAS 1000G clumping (r2<0.001, 10 Mb); mean F 59.1, min F 30.0.
75 matched to the CAD file (10 recovered by position), 1 palindromic dropped.
Direction: creatinine-raising allele = lower kidney function, so OR > 1 means lower kidney function raises CAD risk.

## Results: Taiwan creatinine -> BBJ CAD (two-sample, no overlap)
| Set | SNPs | IVW OR (95% CI) | p | Weighted median p | Egger p (intercept p) |
|---|---|---|---|---|---|
| All | 75 | 1.107 (0.889-1.380) | 0.36 | 0.25 | 0.85 (0.62) |
| BUN-supported (same direction, p<0.05) | 40 | 1.233 (0.865-1.755) | 0.25 | 0.15 | 0.43 (0.21) |
| Not BUN-supported | 35 | 0.933 (0.766-1.137) | 0.49 | 0.16 | 0.20 |
| Drop SNPs with CAD p<5e-8 (12q24) | 74 | 1.033 (0.901-1.184) | 0.64 | 0.33 | 0.96 |
| All, Q outliers removed (-4) | 71 | 1.054 (0.935-1.188) | 0.39 | 0.24 | 0.92 |
| BUN-supported, Q outliers removed (-4) | 36 | 1.157 (0.985-1.359) | 0.075 | 0.12 | 0.56 |

Heterogeneity is large (Q p<1e-10 in most sets); 12q24 (rs11066132, CAD p=1e-69) dominates.

## Check: BBJ eGFR -> BBJ CAD (same cohort, overlapping samples)
| Set | SNPs | IVW beta (per GWAS unit of eGFR) | p | Weighted median p |
|---|---|---|---|---|
| All | 45 | -0.691 | 0.015 | 0.040 |
| Drop CAD p<5e-8 | 43 | -0.298 | 0.10 | 0.051 |
| Q outliers removed (-9: 12q24, HLA, 4q21, 20q13 and others) | 36 | -0.364 | 0.0015 | 0.045 |

Negative = higher eGFR, lower CAD risk. Overlap bias is limited with F~58, but this is not a clean two-sample result.

## Reading
- Direction is consistent with the European literature (lower kidney function -> more CAD), and stronger than the albumin pilot.
- In the clean Taiwan -> Japan design the signal is weak and not significant (best p=0.075 after kidney filter and outlier removal).
- Significant only within BBJ (overlap) and after outlier removal, so this is a borderline candidate, not a sure positive.
- No non-Japanese East Asian CAD GWAS with open full summary statistics was found in the GWAS Catalog (only BBJ-based or trans-ancestry meta-analyses).

## Caveats
- Creatinine instruments carry muscle-mass and secretion loci; BUN filter is a partial fix. No East Asian cystatin C GWAS used.
- Units: TWB and BBJ betas are on the GWAS scale; OR per SD not computed.
- Outlier removal by Q contribution can favour significance; MR-PRESSO and colocalization not run.
- Linear MR; European work (Gaziano 2022) suggests the effect sits mainly below eGFR 60 (non-linear).
