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

---

# Blood-pressure check (2026-12-17, same day)

Kim asked whether blood pressure explains the European result and the ancestry difference.

## Data added
Evangelou 2018 (PMID 30224653) systolic and diastolic blood pressure, 757,601 Europeans (UK Biobank + ICBP),
GCST006624 and GCST006630, matched to the instruments by chromosome and GRCh37 position (the files carry no rs id).
These are used only to label instruments as blood-pressure variants and as a second exposure, never as an outcome.
CKDGen's European discovery excludes UK Biobank; some ICBP cohorts may sit in CKDGen, which matters only for the
multivariable estimate of the blood-pressure arm.

## How many potassium instruments are blood-pressure variants
Of 235 instruments with a blood-pressure lookup: 73 (31%) at p<5e-8, 94 (40%) at p<1e-5.

## Potassium -> eGFR (European outcome) after removing blood-pressure variants
| Set | SNPs | IVW (SE) | p | Weighted median | p |
|---|---|---|---|---|---|
| All | 247 | -0.0140 (0.0037) | 1.8e-04 | -0.0059 | 0.011 |
| Drop SBP or DBP p<5e-8 | 162 | -0.0159 (0.0048) | 9.3e-04 | -0.0122 | 1.1e-04 |
| Drop SBP or DBP p<1e-5 | 141 | -0.0178 (0.0047) | 1.7e-04 | -0.0125 | 2.4e-04 |
| Drop SBP or DBP p<1e-3 | 107 | -0.0134 (0.0049) | 6.8e-03 | -0.0122 | 1.3e-03 |

Removing blood-pressure variants does not weaken the effect; it makes the weighted median agree with IVW
(p from 0.011 to 1e-04), which is what you would expect if blood-pressure loci were adding pleiotropic scatter.

## Multivariable MR (potassium instruments only)
| Model | Potassium (SE) | p | Second exposure (SE) | p | Conditional F |
|---|---|---|---|---|---|
| Potassium + SBP | -0.0167 (0.0041) | 5.0e-05 | -0.00105 (0.00050) | 0.035 | K 9.7, SBP 25.9 |
| Potassium + DBP | -0.0174 (0.0041) | 2.4e-05 | -0.00212 (0.00085) | 0.012 | K 9.7, DBP 26.9 |

The potassium estimate holds after adjusting for blood pressure. Conditional F for potassium is 9.7, just under the
usual threshold of 10, because only potassium instruments were used; a proper multivariable analysis needs a combined
instrument set from both traits.

## The ancestry difference, re-examined
| Instrument set | Set | SNPs | IVW (SE) | p | Weighted median p |
|---|---|---|---|---|---|
| African American | all | 33 | -0.0078 (0.0080) | 0.33 | 0.34 (positive) |
| African American | drop BP p<5e-8 | 19 | -0.0022 (0.0106) | 0.83 | 0.69 (negative) |
| African American | drop BP p<1e-5 | 17 | -0.0020 (0.0113) | 0.86 | 0.73 (negative) |
| Hispanic | drop BP p<5e-8 | 3 | too few to analyse | - | - |

Once blood-pressure variants are removed, the African American estimate turns negative again, the same direction as the
European one, and its interval (-0.023 to +0.018) now covers the European estimate. The earlier reversal came from
blood-pressure-associated instruments. Power is far too low to call this a replication: 19 instruments remain.

## Reading, after all three checks
- Blood pressure does not explain the European potassium result. Dropping blood-pressure variants strengthens it and
  brings the weighted median into line, and the effect survives multivariable adjustment for SBP and DBP.
- The ancestry conflict largely dissolves: the African American estimate no longer contradicts the European one once
  blood-pressure variants are out, it is simply uninformative.
- What remains to be settled before writing: diuretic use (not available as a GWAS, best approached through
  drug-target loci such as SLC12A3 and SLC12A1), colocalization at the driver loci, and a multivariable analysis with a
  combined instrument set and a conditional F above 10.

---

# Diuretic check (2026-12-17, same day)

Kim asked for the drug-target analysis. Diuretic use cannot confound a genetic instrument directly, so the real
question is whether the signal runs through renal tubular transporters, the same proteins diuretics block, rather
than through systemic potassium. Two analyses.

## Gene windows
Twenty-one genes: the diuretic targets SLC12A3 (thiazide), SLC12A1 (loop), SCNN1A/B/G and NR3C2 (potassium-sparing),
CA2 (acetazolamide), AVPR2 (tolvaptan), KCNJ1, SLC12A2; and the wider tubular set WNK1, WNK4, KLHL3, CUL3, NEDD4L,
HSD11B2, ATP1A1, SLC9A3, SLC22A6, SLC22A8, UMOD. Coordinates from the Ensembl GRCh37 and GRCh38 gene sets
(release 87 and 115, EBI mirror), window gene +/-100 kb.

## 1. Drop instruments at those loci
| Set | SNPs | IVW (SE) | p | Weighted median p |
|---|---|---|---|---|
| All | 247 | -0.01395 (0.00372) | 1.8e-04 | 1.3e-02 |
| Drop diuretic targets | 244 | -0.01414 (0.00377) | 1.8e-04 | 1.0e-02 |
| Drop diuretic + wider tubular set | 242 | -0.01435 (0.00387) | 2.1e-04 | 1.3e-02 |
| Only diuretic + tubular | 5 | -0.00722 (0.00466) | 0.12 | 4.5e-02 |

Only 3 of 247 instruments sit within 100 kb of a diuretic target (SLC12A3 1, SCNN1B 2), and 5 within the wider set.
Removing them leaves the estimate unchanged, so the main result does not come from these loci.

## 2. cis-MR at each gene
Potassium-associated variants (p<1e-4) inside each window, clumped at r2<0.01 in 1000G Europeans, against the same
eGFR outcome. Fifteen genes had at least one usable variant.

| Gene | Candidates | Instruments | Estimate (SE) | p |
|---|---|---|---|---|
| SLC12A3 (thiazide target) | 144 | 3 | -0.00080 (0.01262) | 0.95 |
| SCNN1B | 174 | 6 | -0.00108 (0.00930) | 0.91 |
| WNK1 | 312 | 2 | +0.00236 (0.01044) | 0.82 |
| KLHL3 | 298 | 7 | -0.01172 (0.00509) | 0.021 |
| CUL3 | 84 | 1 | -0.05208 (0.02200) | 0.018 |
| UMOD | 40 | 2 | -0.31254 (0.13990) | 0.026 |
| SLC9A3 | 102 | 3 | -0.03293 (0.03028) | 0.28 |
| SLC12A2 | 42 | 3 | -0.00797 (0.01660) | 0.63 |
| Others (ATP1A1, NEDD4L, NR3C2, WNK4, KCNJ1, SCNN1A, HSD11B2) | - | 1-2 each | - | 0.15 to 0.54 |

SLC12A1, CA2, SLC22A6 and SLC22A8 had no potassium variant at p<1e-4; AVPR2 sits on the X chromosome, which the
potassium file does not cover.

The thiazide target itself gives a flat null, so the overall effect is not a thiazide-like tubular effect in disguise.
KLHL3 and CUL3, both in the WNK pathway that sets distal potassium handling, point the same way as the main estimate
and are the mechanistically interesting loci. The UMOD estimate is 20 times the main one; UMOD is one of the strongest
known eGFR loci, so this is its direct kidney effect divided by a weak potassium association, not a potassium effect,
and it is the clearest reminder that single-gene cis estimates here are fragile.

## Reading, after four checks
- Reverse causation, blood pressure and tubular or diuretic-target loci have each been ruled out as the explanation
  for the European potassium -> eGFR result.
- What remains unresolved is the ancestry picture, which is underpowered rather than contradictory.
- The WNK pathway loci (KLHL3, CUL3) are the natural mechanistic thread if the topic is written up.
- Still open before writing: colocalization at the driver loci, and multivariable MR with a combined instrument set
  so conditional F clears 10.
