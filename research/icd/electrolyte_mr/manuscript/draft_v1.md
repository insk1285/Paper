# Serum electrolytes and 54 common diseases: a European-ancestry Mendelian randomization atlas, and an anatomy of observational-MR discordance

**Draft v2.1 — 2026-12-27. European-ancestry only. Not yet reviewed.**

---

## Abstract

**Background.** Serum sodium, potassium, chloride and bicarbonate are among the most frequently measured analytes in medicine and are associated with mortality and with a wide range of diseases in thousands of observational reports. Almost none of these associations has been tested for causality: in a systematic screen of 40 biomarkers against 68 diseases, serum sodium had the lowest ratio of Mendelian randomization (MR) to observational publications of any exposure examined.

**Methods.** We performed two-sample MR of four serum electrolytes against 54 diseases (216 exposure-outcome pairs). Instruments were derived from the Million Veteran Program (MVP) European-ancestry GWAS (n = 412,513 to 421,503), distance-clumped at 500 kb and then pruned on linkage disequilibrium computed directly from 1000 Genomes Europeans (r² < 0.001), yielding 146 to 171 harmonised instruments per electrolyte. Outcomes were FinnGen R12 endpoints (1,106 to 154,630 cases), a cohort with no overlap with MVP. All analyses are European-ancestry. Each pair was assessed with inverse-variance weighting, weighted median, MR-Egger, exclusion of instruments associated with candidate confounders, multivariable MR, and Steiger filtering. Pairs clearing multiple testing were taken forward to colocalization and to replication in independent outcome cohorts.

**Results.** The atlas had 80% power to detect an odds ratio of 1.19 or more extreme at the median pair, and 162 of 216 pairs could detect OR ≤ 0.80 or ≥ 1.25; it is therefore informative about moderate effects and not about small ones. Of 216 pairs, 7 cleared a Bonferroni threshold of p < 2.3 × 10⁻⁴; 27 of 54 diseases showed no nominal association with any electrolyte. Three pairs survived the weighted median, pleiotropy pruning and multivariable MR; two survived Steiger filtering; **apart from the potassium positive control, no pair kept a Bonferroni-significant, replicated and Steiger-robust association: chloride and angina failed replication, and chloride and diabetes weakened to a nominal signal that persisted in both cohorts after Steiger filtering.** Potassium lowered blood pressure (OR for hypertension 0.69, 95% CI 0.60-0.80, p = 9.9 × 10⁻⁷), reproducing an effect established in randomized trials and serving as a positive control. The apparent protective effect of chloride on coronary disease, consistent across seven coronary endpoints in FinnGen (OR 0.81-0.85), fell to OR 0.91 (p = 0.013) in Aragam et al. (181,522 cases) and to the null once lipid-associated instruments were removed (OR 0.96, p = 0.30), with no colocalization at any of the 12 strongest chloride loci. Potassium appeared to raise chronic kidney disease risk (OR 1.32) until instruments at eGFR loci were removed (OR 1.13, p = 0.073). The chloride-diabetes association, the only pair replicating in a non-overlapping cohort, was driven by canonical type 2 diabetes loci (TCF7L2, CCND2, CDKAL1, CDKN2A/B, THADA) that contributed 83% of its heterogeneity and that Steiger filtering flagged as acting primarily on diabetes (four of the five in FinnGen, three in the replication cohort); Steiger filtering moved the replication-cohort estimate from OR 0.65 to 0.83 and reduced Cochran's Q from 2,049 to 419, leaving a signal that stayed nominally significant in both cohorts (FinnGen OR 0.83, p = 5.7 × 10⁻⁴; replication cohort OR 0.83, p = 0.006) but that no longer met the Bonferroni threshold, had a null weighted median in the replication cohort (p = 0.064) and retained substantial heterogeneity, while the one locus showing colocalization (rs7193778, NFAT5/TonEBP, PP4 = 0.71) pointed in the opposite direction.

**Conclusions.** Across 216 electrolyte-disease pairs in European-ancestry data, we find no support for a causal effect beyond the already-known effect of potassium on blood pressure, which the same pipeline recovers. This statement has a limited range: 162 of the 216 pairs had 80% power to detect odds ratios of 0.80 or 1.25, whereas the other 54 pairs, mostly for rarer diseases, could not exclude effects of that size (minimum detectable OR up to 3.2), and small effects of about 1.1 were excluded in only 14 pairs. The discordance with the observational literature resolves into three identifiable layers: horizontal pleiotropy through blood pressure, lipids and kidney function; reverse causation entering the instruments because electrolytes are measured in patients, most clearly for diabetes, where removing the flagged loci roughly halves the chloride association without fully erasing it, leaving one unresolved signal; and insufficient power in single outcome cohorts, which can make a signal look consistent across endpoints that share patients. We suggest Steiger filtering and replication in a non-overlapping outcome cohort as a minimum standard for MR of clinically measured analytes.

---

## 1. Introduction

Serum electrolytes are measured more often than almost any other analyte. The observational literature linking them to disease is correspondingly vast: a structured search returned more than 60 observational reports each for dozens of electrolyte-disease pairs. Hyponatremia in particular is associated with mortality, fracture, cognitive decline, cardiovascular events and kidney disease, and these associations persist after adjustment in large cohorts.

Whether any of this is causal is almost entirely untested. We screened 40 circulating biomarkers against 68 diseases (2,720 pairs) by counting observational and MR publications for each. Serum sodium ranked lowest of all 40 exposures on MR density, with 2.0 MR publications per 1,000 observational ones; chloride and potassium followed at 6.2 and 12.4. For comparison, urate and lipoprotein(a) returned 131 and 247. Eighty-one pairs had at least 60 observational reports and no more than two MR studies.

The gap has an obvious explanation and a less obvious one. The obvious explanation is that electrolytes are tightly homeostatically regulated, so genetic variation in their circulating concentration is small and the instruments are weak. The less obvious one is that electrolytes are measured in clinical care, so a GWAS of a clinic-measured electrolyte captures the genetics of whoever is ill enough to be tested, and of whatever illness perturbs the analyte. Both make electrolytes hard exposures for MR, and both are testable.

We therefore built a systematic MR atlas of four serum electrolytes against 54 diseases, designed so that a null result would be interpretable: with a built-in positive control, with explicit tests for each of the mechanisms above, and with external replication for anything that survived.

## 2. Methods

### 2.1 Exposures
Serum sodium, potassium, chloride and bicarbonate from the MVP European-ancestry GWAS (Verma et al. 2024 [1]), downloaded from the GWAS Catalog (GCST90476395, GCST90476307, GCST90475194, GCST90475148; n = 421,240, 421,503, 412,569, 412,513). All are inverse-normal transformed means of repeated clinical measurements.

Genome build was verified rather than assumed: 67 of 69 potassium instruments matched 1000 Genomes on rsID and both alleles, confirming GRCh38 [6]. Allele frequencies agreed with 1000 Genomes Europeans to a median absolute difference of 0.010 across 776 instruments.

### 2.2 Instruments
Variants with p < 5 × 10⁻⁸ were distance-clumped at 500 kb, then pruned on r² computed directly from 1000 Genomes European dosages (503 samples, GRCh38 coordinates), dropping the weaker member of any pair with r² ≥ 0.001 within 10 Mb. Distance clumping alone left variants in near-perfect LD at long range (worst case r² = 1.0 at 673 kb), which is why the second step was necessary; it removed a third of the distance-clumped set (for example 377 to 251 for sodium). After harmonisation with each outcome, 158 (sodium), 165 (potassium), 146 (chloride) and 171 (bicarbonate) instruments remained. Per-instrument F statistics were at least 29.7 (median 39.9 to 45.7), and the instruments jointly explained 5.5 to 5.8% of the variance in each electrolyte before harmonisation. About 20% of instruments (for example 59 of 261 for chloride) were absent from FinnGen, mainly indels and variants it filters, so the harmonised sets are smaller than the pruned sets.

### 2.3 Outcomes
Fifty-four FinnGen R12 endpoints spanning cardiovascular, renal, metabolic, respiratory, neurological, immune, hepatic and dermatological disease (1,106 to 154,630 cases), selected to include the diseases the observational literature implicates and a broad set that it does not. FinnGen [5] does not overlap MVP. Rows were retrieved by HTTP byte-range from the tabix-indexed public files, so no full outcome file was stored.

### 2.4 Analysis
For each pair: inverse-variance weighting with multiplicative random effects [8]; weighted median [9]; MR-Egger intercept and slope [10]; leave-one-out; Cochran's Q. Then four further analyses.

1. **Pleiotropy pruning.** Instruments reaching p < 5 × 10⁻⁸ for systolic or diastolic blood pressure, BMI, eGFR or HbA1c in the same MVP cohort were removed and the analysis repeated.
2. **Multivariable MR** [7, 15]. Weighted least squares of outcome on exposure and the same five traits, with an over-dispersion factor.
3. **Steiger filtering.** Instruments explaining more variance in the outcome than in the exposure were removed (Steiger directionality [11]).
4. **Outcome-specific confounder sets.** A trait that is the outcome, or measures it, was never used as a confounder: blood pressure was not adjusted for when the outcome was hypertension, HbA1c when the outcome was diabetes, eGFR when the outcome was kidney disease. Doing so is circular and, in our first pass, erased the positive control.

Multiple testing was controlled at p < 0.05/216 = 2.3 × 10⁻⁴. Pairs clearing it were taken forward to colocalization (approximate Bayes factor [12], ±200 kb, priors 10⁻⁴/10⁻⁴/10⁻⁵) and to replication in an independent outcome cohort.

## 3. Results

### 3.1 The atlas
Of 216 pairs, 47 reached nominal significance (10.8 expected by chance), 7 cleared Bonferroni, and 27 of 54 diseases showed no nominal association with any of the four electrolytes (Figure 2). The seven are listed in Table 2. Three survived the weighted median, pleiotropy pruning and multivariable MR simultaneously (chloride with angina, potassium with hypertension, chloride with type 2 diabetes). After Steiger filtering, two still met the Bonferroni threshold; chloride with type 2 diabetes remained nominally significant in every sensitivity analysis (p = 0.006 to 0.010) but its main estimate (p = 5.7 × 10⁻⁴) no longer cleared 2.3 × 10⁻⁴.

Power was computed from the realised standard errors rather than assumed. At 80% power and alpha 0.05, the median pair could detect an odds ratio of 1.19; the best-powered pairs (pneumonia, 78,791 cases) reached 1.07 and the worst (type 1 diabetes against chloride, 4,721 cases) only 3.18. One hundred and sixty-two of 216 pairs could detect OR ≤ 0.80 or ≥ 1.25, but only 14 could detect 1.11. The nulls therefore exclude effects of the size the observational literature reports for hyponatremia, and do not exclude small ones.

### 3.2 The positive control works
Potassium lowered hypertension risk: OR 0.69 (0.60-0.80), p = 9.9 × 10⁻⁷, weighted median p = 7.2 × 10⁻⁸, strengthening rather than weakening under pleiotropy pruning (OR 0.64) and multivariable MR (OR 0.63), and robust to Steiger filtering (OR 0.74). Potassium supplementation lowers blood pressure in randomized trials, so this is a known causal effect recovered from the same pipeline that returns null elsewhere. Multivariable MR also recovered a strong effect of systolic blood pressure on heart failure (OR 1.84, p = 1.9 × 10⁻⁸) as a second positive control. The nulls are therefore not simply an absence of power.

### 3.3 Coronary disease: consistency is not replication
Chloride appeared protective against coronary heart disease and, in follow-up, against all seven coronary endpoints available in FinnGen (OR 0.81-0.85, Egger intercepts null throughout; Figure 3). Those endpoints share patients, so the agreement carries little independent information. In Aragam et al. 2022 [2] (181,522 European cases) the estimate attenuated to OR 0.906 (0.838-0.980), the weighted median was null (p = 0.098), removing lipid-associated instruments abolished it (OR 0.960, p = 0.30), and multivariable MR returned OR 0.996 (p = 0.92). That cohort includes MVP, so any sample-overlap bias would pull towards the confounded association; the null is therefore conservative. Colocalization at the 12 strongest chloride loci gave PP4 < 0.1 at every locus, with PP3 of 0.98 to 1.00 at three loci, indicating distinct causal variants.

### 3.4 Kidney disease: the instrument is kidney function
Potassium appeared to raise chronic kidney disease risk (OR 1.32, p = 5.4 × 10⁻⁵), surviving pleiotropy pruning and multivariable MR. The weighted median was null throughout (OR 1.08, p = 0.36), and removing instruments associated with eGFR left OR 1.13 (p = 0.073). Acute renal failure behaved identically. Serum potassium is set in part by tubular handling, so this is the expected signature of instruments tagging kidney function rather than potassium.

### 3.5 Diabetes: reverse causation inside the instrument
Chloride-diabetes was the only pair to replicate in a non-overlapping cohort (Xue et al. 2018 [3], 62,892 European cases; OR 0.648, p = 0.0027, versus 0.638 in FinnGen). It was also the pair with the most extreme heterogeneity (Q = 2,049 on 108 df) and a null weighted median.

Decomposing Q showed that five instruments contributed 83% of it, and all five are canonical type 2 diabetes loci: rs35198068 (TCF7L2), rs76895963 (CCND2), rs7756992 (CDKAL1), rs10811661 (CDKN2A/B) and rs17030855 (THADA). Their chloride associations are genuine (p = 1.3 × 10⁻²⁹ to 2.6 × 10⁻¹¹) but smaller than their diabetes effects; for TCF7L2 the variance explained in diabetes exceeded that in chloride eightfold. Hyperglycaemia lowers measured sodium and chloride by osmotic dilution, so the causal direction at these loci runs from diabetes to the electrolyte. Steiger filtering flagged four of the five in FinnGen (all but THADA) plus two further variants, and three of them in Xue (TCF7L2, CDKAL1, CDKN2A/B). The estimate moved to OR 0.832 (p = 5.7 × 10⁻⁴; atlas pipeline, 140 instruments) in FinnGen and 0.831 (p = 0.006; dedicated analysis, 106 instruments) in Xue, with Q falling to 712 and 419 (Figure 4). The weighted median, pleiotropy-pruned and multivariable estimates in FinnGen stayed at OR 0.86 to 0.87 (p = 0.006 to 0.010), whereas the Xue weighted median was null (OR 0.89, p = 0.064) and residual heterogeneity remained large (Q = 712 on 139 df).

The same mechanism appeared for sodium: sodium-diabetes went from OR 0.744 (p = 0.0013) to OR 0.931 (p = 0.14) under Steiger filtering alone.

Colocalization gave PP4 > 0.5 at exactly one of the 12 chloride loci: rs7193778 (PP4 = 0.71), an intronic variant mapping to **NFAT5** (TonEBP), the tonicity-responsive transcription factor, and CYB5B. This is the most biologically coherent locus a serum chloride instrument could implicate. At that locus, however, higher chloride predicts *higher* diabetes risk (ratio OR 1.54 in FinnGen, 2.08 in Xue), opposite to the aggregate estimate. We therefore do not regard chloride-diabetes as established.

Three follow-up analyses probed the residual chloride-diabetes signal (`chloride_t2d_followup.md`). First, a reverse analysis with 125 type 2 diabetes instruments from Xue et al. [3] showed that genetic liability to type 2 diabetes lowers measured chloride (-0.104 SD per log-odds, p = 1.9 × 10⁻³⁴; weighted median -0.105), confirming the direction of the reverse effect, although a significant Egger intercept (p = 4 × 10⁻¹⁵) indicates directional pleiotropy and the size should not be taken at face value. Second, in a post hoc sensitivity analysis that excluded the NFAT5 locus, whose direction opposed the aggregate estimate, the Steiger-filtered estimate was OR 0.810 (p = 8.7 × 10⁻⁵) in FinnGen and 0.798 (p = 6.9 × 10⁻⁴) in Xue; because the locus was excluded after its direction was known, this is reported as a sensitivity analysis and not as a primary result. Third, additionally adjusting for HbA1c removed the association (OR 0.93, p = 0.10 in FinnGen; 0.95, p = 0.28 in Xue), but HbA1c measures the outcome, so this adjustment is circular by construction and does not show that reverse causation explains the signal.

### 3.6 How often is reverse causation present?
Across all 216 pairs, 105 of 34,560 instrument-outcome tests failed Steiger (0.3%), affecting 55 pairs. The variants flagged most often were rs429358 (APOE), HLA-region variants and rs3184504 (SH2B3). The effect on conclusions was concentrated: Bonferroni-significant pairs fell from 7 to 6, nominal from 47 to 40, but the diabetes pairs moved by 0.19 to 0.23 on the log-odds scale (Table 3).

## 4. Discussion

Across four serum electrolytes and 54 diseases, no association survived internal sensitivity analysis, Bonferroni correction after Steiger filtering and external replication together, apart from the known effect of potassium on blood pressure. Chloride and type 2 diabetes is the one unresolved signal: weakened by Steiger filtering but nominally present in both cohorts. With a working positive control and the power reported above, these nulls argue against moderate causal effects (OR beyond 0.80 or 1.25) in the 162 adequately powered pairs and say little about the other 54; they do not establish that electrolytes are causally inert, and they speak only to European-ancestry populations and to linear effects within the normal range.

The value of the atlas is less the list of nulls than the anatomy of the discordance. Three layers account for it, and each leaves a distinct signature.

**Horizontal pleiotropy through measured intermediates.** More than half of the potassium instruments are genome-wide significant for blood pressure, BMI, eGFR or HbA1c in the same cohort. The apparent effect of potassium on heart failure (OR 0.90) vanished when these were removed (OR 0.99) and in multivariable MR (OR 1.05, with blood pressure taking the effect at OR 1.84). In the curated GWAS Catalog lead-variant sets (36 to 49 loci per electrolyte), 40 to 68% of loci lie within 250 kb of an eGFR locus.

**Reverse causation entering the instrument set.** This is specific to clinic-measured exposures. Its direction has been shown for diabetes in East Asians, where type 2 diabetes was found to raise potassium and lower chloride [13], but, to our knowledge, its effect on the composition of European instrument sets and on electrolyte-to-disease estimates has not been quantified. Because serum electrolytes are measured in patients, loci that cause disease appear as electrolyte loci through the disease's metabolic consequences. For diabetes the mechanism is textbook osmotic dilution, and the five loci involved are the best-known diabetes loci in the genome. Without Steiger filtering, both chloride and sodium would have been reported as protective against diabetes at p < 10⁻³. The same logic applies to observational associations of low sodium with mortality in dialysis and heart failure populations [16, 17], where the electrolyte is partly a marker of the disease state rather than its cause.

**Power masquerading as consistency.** Seven coronary endpoints agreeing within one biobank is a single observation, not seven. Only an outcome cohort of independent patients distinguished the two.

These are not exotic failure modes, and all three are detectable with public data. We suggest that MR of clinically measured analytes should report Steiger filtering, should treat agreement across endpoints within one cohort as a single result, and should not report a finding without replication in a non-overlapping outcome cohort.

## 5. Limitations

1. **European ancestry only.** No East Asian replication was possible. The only adequately powered East Asian electrolyte GWAS is BioBank Japan (Kanai et al. 2018 [4], n = 126,402-132,938), whose summary statistics are not publicly downloadable. European instruments cannot substitute: against 1000 Genomes East Asians, 21 to 25% of each electrolyte's instruments are monomorphic or below 1% minor allele frequency (14 to 19% absent entirely), carrying 16 to 24% of the instrument variance (Figure 5). Variants common in Europeans vanish in East Asians (rs62168795, MAF 0.497 to 0.000; rs3184504, 0.464 to 0.003). Notably rs3184504 is one of the variants Steiger flagged most often, so the pleiotropic structure that complicates European electrolyte MR is largely absent in East Asians, and results need not transfer in either direction.
2. **Linearity.** MR estimates a linear effect within the normal range, whereas electrolytes are clinically harmful when either high or low; for example, a Japanese cohort of over one million patients found a U-shaped potassium-survival relationship with a nadir near 4.0 mEq/L [18]. Non-linear MR requires individual-level data.
3. **Clinical measurement.** MVP values come from clinical records in a predominantly male veteran population and are affected by diuretics and renin-angiotensin blockade. No medication-stratified analysis was possible.
4. **Multivariable MR conditioning.** Exposures were instrumented by the electrolyte's own variants; conditional F statistics were not computed, and the six traits come from one cohort, so estimation errors are correlated.
5. **Chloride-diabetes remains unresolved.** Reverse causation demonstrably contributes, but the follow-up analyses could not apportion the residual association between a causal effect and reverse causation or pleiotropy; the HbA1c-adjusted analysis is circular, and the NFAT5-excluded analysis is post hoc. A third independent cohort was not analysed.
6. **Potassium positive control is not pure.** Loss-of-potassium alleles at aldosterone-pathway loci may raise blood pressure through hyperaldosteronism rather than through potassium itself [14]; the K to hypertension estimate is therefore a recovered known direction, not a clean test of the pipeline.
7. **Secondary signals.** Pruning at 500 kb plus r² is conservative and discards independent secondary signals within each window.
8. **Residual heterogeneity.** Even after Steiger filtering, Cochran's Q remains several-fold above its degrees of freedom for the diabetes pairs, indicating pleiotropy beyond the mechanisms characterised here.
9. **One outcome biobank for the atlas.** All 216 primary estimates use FinnGen; only the pairs clearing Bonferroni were taken to external cohorts.

## 6. Tables and figures (planned)

- **Table 1.** Exposures, sample sizes, instrument counts at each pruning stage, F statistics, median minimum detectable effect. `table1_instruments.csv`
- **Table 2.** The seven pairs clearing Bonferroni, with every sensitivity analysis and the replication outcome. `table2_bonferroni_pairs.csv`
- **Table 3.** Steiger-flagged variants and their effect on estimates. `table3_steiger.csv`
- **Figure 1.** The publication gap: observational versus MR counts, 2,720 biomarker-disease pairs, electrolytes highlighted. `fig1_gap.png`
- **Figure 2.** Atlas heatmap, 4 electrolytes × 54 diseases, effect size and significance. `fig2_atlas.png`
- **Figure 3.** Chloride-coronary disease: seven FinnGen endpoints versus Aragam 2022 [2]. Estimates come from the dedicated coronary analysis (145 instruments), so they differ in the second decimal from the atlas values in Table 2 (146 instruments). `fig3_coronary.png`
- **Figure 4.** Chloride-diabetes per instrument in both outcome cohorts, Steiger-flagged variants highlighted. Steiger filtering removes the strongest diabetes loci and roughly halves the effect, leaving a weaker, nominally significant signal in both cohorts. Estimates come from the dedicated diabetes analysis (FinnGen OR 0.64 to 0.83, Q 3,090 to 721; Xue OR 0.65 to 0.83, Q 2,049 to 419), whereas the text and Table 2 report the atlas-pipeline FinnGen values (0.64 to 0.83, Q 3,085 to 712). `fig4_t2d.png`
- **Figure 5.** Instrument transferability to East Asians. `fig5_transfer.png`
- **Supplementary.** All 216 pairs with full statistics, including per-pair minimum detectable effect. `supplementary_all_216_pairs.csv`

## 7. Data and code

GWAS Catalog (MVP, Verma 2024; Aragam 2022, doi:10.1038/s41588-022-01233-6; Xue 2018, doi:10.1038/s41467-018-04951-w), FinnGen R12, 1000 Genomes phase 3. Analysis code and intermediate files: `research/icd/electrolyte_mr/`.

## 8. References (verified against PubMed)

Entries below were each confirmed to exist in PubMed with the stated DOI. Observational and MR literature counts in the Introduction come from Europe PMC queries (`gap_beyond_albumin_scan.csv`), not from individual citations; individual papers for the Discussion still need to be selected and verified before submission.

1. Verma A, et al. Diversity and scale: genetic architecture of 2068 traits in the VA Million Veteran Program. *Science* 2024. PMID 39024449. doi:10.1126/science.adj1182
2. Aragam KG, et al. Discovery and systematic characterization of risk variants and genes for coronary artery disease in over a million participants. *Nat Genet* 2022. PMID 36474045. doi:10.1038/s41588-022-01233-6
3. Xue A, et al. Genome-wide association analyses identify 143 risk variants and putative regulatory mechanisms for type 2 diabetes. *Nat Commun* 2018;9:2941. PMID 30054458. doi:10.1038/s41467-018-04951-w
4. Kanai M, et al. Genetic analysis of quantitative traits in the Japanese population links cell types to complex human diseases. *Nat Genet* 2018. PMID 29403010. (BioBank Japan sodium, potassium and chloride GWAS; summary statistics not publicly downloadable.)
5. FinnGen release 12 public summary statistics. https://www.finngen.fi/en/access_results
6. 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature* 2015 (phase 3).

7. Burgess S, Thompson SG. Multivariable Mendelian randomization: the use of pleiotropic genetic variants to estimate causal effects. *Am J Epidemiol* 2015;181:251-60. PMID 25632051. doi:10.1093/aje/kwu283
8. Burgess S, Butterworth A, Thompson SG. Mendelian randomization analysis with multiple genetic variants using summarized data. *Genet Epidemiol* 2013;37:658-65. PMID 24114802. doi:10.1002/gepi.21758
9. Bowden J, et al. Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genet Epidemiol* 2016;40:304-14. PMID 27061298. doi:10.1002/gepi.21965
10. Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *Int J Epidemiol* 2015;44:512-25. PMID 26050253. doi:10.1093/ije/dyv080
11. Hemani G, Tilling K, Davey Smith G. Orienting the causal relationship between imprecisely measured traits using GWAS summary data. *PLoS Genet* 2017;13:e1007081 (correction: doi:10.1371/journal.pgen.1007149). PMID 29149188. doi:10.1371/journal.pgen.1007081
12. Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014;10:e1004383. PMID 24830394. doi:10.1371/journal.pgen.1004383
13. Zhang H, Xiu X, Yang Y, Yang Y, Zhao H. Identification of putative causal relationships between type 2 diabetes and blood-based biomarkers in East Asians by Mendelian randomization. *Am J Epidemiol* 2022;191:1867-76. PMID 35801869. doi:10.1093/aje/kwac118
14. Tragante V, Sulem P, Thorleifsson G, et al. Resistant hypertension variants link to hyperaldosteronism and potassium levels. *Hypertension* 2026;83:e22301. PMID 42422974. doi:10.1161/HYPERTENSIONAHA.123.22301
15. Sanderson E, Davey Smith G, Windmeijer F, Bowden J. An examination of multivariable Mendelian randomization in the single-sample and two-sample summary data settings. *Int J Epidemiol* 2019;48:713-27 (correction: doi:10.1093/ije/dyaa101). PMID 30535378. doi:10.1093/ije/dyy262
16. Li J, Song P, Yang D, Liu Y. A systematic review and meta-analysis: hyponatremia predicted all-cause and cardiovascular mortality in dialysis population. *Blood Purif* 2022;51:345-54. PMID 34284380. doi:10.1159/000517340
17. Wang J, Zhou W, Yin X. Improvement of hyponatremia is associated with lower mortality risk in patients with acute decompensated heart failure: a meta-analysis of cohort studies. *Heart Fail Rev* 2019;24:209-17. PMID 30535839. doi:10.1007/s10741-018-9753-5
18. Kashihara N, Kohsaka S, Kanda E, Okami S, Yajima T. Hyperkalemia in real-world patients under continuous medical care in Japan. *Kidney Int Rep* 2019;4:1248-60. PMID 31517144. doi:10.1016/j.ekir.2019.05.018

Source for reference metadata: PubMed (National Library of Medicine).
