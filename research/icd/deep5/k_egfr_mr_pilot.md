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

---

# Cross-ancestry check (2026-12-17, same day)

Kim asked for the other-ancestry check before deciding on the topic.

## Data added
| Role | GWAS | N | md5 |
|---|---|---|---|
| Exposure | MVP serum potassium, African American, GCST90476306 | 118,506 | checked |
| Exposure | MVP serum potassium, Hispanic/Latin American, GCST90476305 | 57,434 | checked |
| Outcome | CKDGen 2019 eGFR, trans-ethnic, 61 studies (567,460 European, 165,726 East Asian, 13,842 African American, 13,120 Hispanic) | up to 765,348 | - |

The trans-ethnic outcome is still mostly European, so this checks the instruments' ancestry, not the outcome's.
MVP is not in CKDGen, so there is no overlap either way.

## Instruments
| Ancestry | Significant SNVs | With a GRCh37 position | Instruments after clumping | Mean F | Min F |
|---|---|---|---|---|---|
| European | 26,049 | 24,565 | 256 | 66.6 | 29.7 |
| African American (AFR panel) | 845 | 503 | 34 | 44.4 | 30.1 |
| Hispanic (AMR panel) | 501 | 483 | 10 | 41.1 | 29.7 |

## Results against the same trans-ethnic eGFR outcome
| Instrument set | SNPs | All: IVW (p) | Drop outcome p<5e-8: IVW (p) | Q outliers removed: IVW (p) | Weighted median after outlier removal (p) |
|---|---|---|---|---|---|
| European | 247 | -0.0137 (1.4e-04) | -0.0082 (7.9e-05) | -0.0046 (0.009) | +0.0000 (1.00) |
| African American | 33 | -0.0078 (0.33) | +0.0002 (0.95) | +0.0035 (0.16) | +0.0066 (0.027) |
| Hispanic | 9 | -0.0211 (0.21) | +0.0070 (0.24) | +0.0140 (2.1e-04) | +0.0152 (7.2e-04) |

## Leave-one-out within Europeans (trans-ethnic outcome)
No single locus carries the European result: dropping any one instrument leaves p between 8.6e-06 and 4.4e-04,
and dropping the five biggest movers (rs2270114, rs10265221, rs963837, rs716877, rs12509595) still gives
-0.0127 (SE 0.0031), p=3.6e-05.

## Reading
- The European result is robust to leave-one-out but is **not reproduced in the other two ancestries**. Once variants
  directly associated with eGFR are removed, both other ancestries point the other way, and in the Hispanic set the
  reversal is itself significant (+0.0140, p=2.1e-04; weighted median p=7.2e-04).
- Low power alone does not explain it: the African American outlier-removed estimate (+0.0035, SE 0.0025) and the
  Hispanic one (+0.0140, SE 0.0038) both exclude the European estimate of -0.0072.
- Within Europeans, the estimate also shrinks from -0.0137 to -0.0046 (p=0.009) after outlier removal, and the
  weighted median falls to zero, so the European effect sits mostly in the heterogeneous, strongly associated loci.
- Most likely reading: shared pleiotropic loci rather than a potassium effect, with blood pressure and diuretic use as
  the obvious candidate paths. The two ancestries have far fewer potassium loci (34 and 10), so they also sample
  different biology.
- Before this becomes a research plan, the pleiotropy question has to be settled, for example by excluding
  blood-pressure loci, multivariable MR with blood pressure, and colocalization at the driver loci.
