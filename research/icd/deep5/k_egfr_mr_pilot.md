# Serum potassium -> kidney function: MR pilot, European (2026-12-17)

Third pilot, chosen by Kim on 2026-12-17. The gap screen found no prior MR of serum potassium on eGFR, CKD or
kidney failure (only urinary potassium -> CVD and thiazide-proxy -> stones).

## Data (all public summary statistics, no overlap)
| Role | GWAS | N | Source | Build |
|---|---|---|---|---|
| Exposure | Serum potassium (mean, inverse-normal), GCST90476307, Million Veteran Program | 421,503 European | GWAS Catalog FTP, md5 checked | GRCh38 |
| Outcome | CKDGen 2019 eGFR, European discovery (Wuttke, PMID 31152163), 42 studies, no UK Biobank | up to 567,460 | ckdgen.imbi.uni-freiburg.de | GRCh37 |
| Outcome | CKDGen 2019 CKD, European, 23 studies | up to 480,698 | same | GRCh37 |

MVP is not among the 42 CKDGen discovery studies (README study list), so the two samples do not overlap.
Matching was done on rs id, so the build difference does not matter.

## Instruments
26,049 potassium SNVs at p<5e-8; 24,565 carried a GRCh37 position; 256 left after EUR 1000G clumping
(r2<0.001, 10 Mb). Mean F 66.6, min F 29.7. 247 matched the eGFR file, 9 palindromic dropped.
Direction: the potassium-raising allele; a negative beta means higher potassium, lower eGFR.

## Results: potassium -> eGFR
| Set | SNPs | IVW beta (SE) | p | Weighted median p | Egger p (intercept p) |
|---|---|---|---|---|---|
| All | 247 | -0.0139 (0.0037) | 1.8e-04 | 0.011 | 0.48 (0.44) |
| Drop SNVs with eGFR p<5e-8 | 224 | -0.0099 (0.0022) | 9.7e-06 | 0.058 | 0.72 (0.14) |
| Drop SNVs with eGFR p<1e-5 | 215 | -0.0068 (0.0021) | 1.0e-03 | 0.18 | 0.91 (0.22) |
| Q outliers removed (-39) | 208 | -0.0072 (0.0019) | 1.8e-04 | 0.14 | 0.88 (0.16) |
| Steiger-correct SNVs only (240/247) | 240 | -0.0144 (0.0030) | 2.2e-06 | 0.012 | - |

## Results: potassium -> CKD
| Set | SNPs | IVW log-OR (SE) | p | Weighted median p | Egger intercept p |
|---|---|---|---|---|---|
| All | 245 | +0.236 (0.055) | 1.8e-05 | 0.17 | 0.27 |
| Drop SNVs with CKD p<5e-8 | 240 | +0.137 (0.048) | 4.0e-03 | 0.40 | 0.01 |
| Q outliers removed (-13) | 232 | +0.102 (0.042) | 0.016 | 0.54 | 0.01 |

## Reverse direction: eGFR -> potassium
CKDGen European eGFR instruments (202, mean F 73.5) against MVP potassium:
IVW -0.840 (SE 0.215), p=9.0e-05; weighted median -0.532, p=2.2e-04; Egger intercept p=0.17.
After Steiger filtering (184/197): IVW -0.603, p=5.3e-04.
So higher eGFR lowers potassium as well: the relationship is bidirectional, which fits renal excretion.

## Reading
- The forward direction is the strongest signal of the three pilots: IVW p from 1e-6 to 1e-3 across every set,
  weighted median in the same direction throughout, no Egger intercept evidence for the eGFR outcome.
- Both directions are significant and survive Steiger filtering, so the paper has to be explicitly bidirectional
  and cannot claim a one-way effect from the forward estimate alone.
- CKD as an outcome is weaker: the weighted median is null and the Egger intercept is significant (p=0.01) once the
  strongest SNVs are removed, so eGFR is the better primary outcome.
- Heterogeneity is large everywhere (Q p<1e-14), as expected for a trait with hundreds of loci.

## Data availability for the cross-ancestry arm
- MVP also has potassium in African American (118,506) and Hispanic (57,434) participants, both with summary statistics,
  and CKDGen has a trans-ethnic eGFR meta-analysis (61 studies). A South Asian potassium GWAS (38,000) exists.
- No East Asian serum potassium GWAS with open full summary statistics was found (BBJ Kanai 2018 has no file in the
  catalogue, the BBJ download page lists no potassium, JENGER was unreachable). A Korean study exists at N=9,372, too small.

## Caveats
- The potassium exposure is inverse-normal transformed, so betas are per SD and not per mmol/L.
- Potassium loci include kidney-expressed transporters; colocalization and a multivariable MR with eGFR, diuretic use
  proxies and blood pressure were not run.
- Outcome units are log(eGFR) from CKDGen; no non-linear or clinical-threshold analysis.
