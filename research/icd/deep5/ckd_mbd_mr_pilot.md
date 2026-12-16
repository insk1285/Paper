# CKD-MBD MR pilot: serum albumin <-> kidney function (eGFR)

Status 2026-12-17 02:50 KST. Cloud session. East Asian and European bidirectional pilots done.
Scripts: `ckd_mbd_mr/scripts/`, instrument lists: `ckd_mbd_mr/instruments/`, raw MR output: `ckd_mbd_mr/mr*.txt`.

## Data used (all public summary statistics)

| Role | Dataset | N | Source | Build |
|---|---|---|---|---|
| Albumin, East Asian | Taiwan Biobank only, GCST90278616 (PMID 38116116) | 92,615 | GWAS Catalog FTP, CC0 | GRCh37 |
| Albumin, East Asian | BioBank Japan, hum0197.v3.BBJ.Alb (PMID 34594039) | 120,539 | pheweb.jp / NBDC humandbs | GRCh37 |
| eGFR (creatinine), East Asian | BioBank Japan, hum0197.v5.gwas.eGFR | 154,633 | pheweb.jp / NBDC humandbs | GRCh37 |
| eGFR (creatinine), European | CKDGen 2019 discovery, European ancestry (Wuttke, PMID 31152163); excludes UK Biobank (UKB was replication) | up to 567,460 | ckdgen.imbi.uni-freiburg.de | GRCh37 |
| Albumin, European | GCST90451359 (PMID 42162431), EstBB + UK Biobank | 599,249 EUR (+ small non-EUR) | GWAS Catalog FTP | GRCh38 (lifted to 37 with Ensembl chain) |

The trans-ancestry eGFR GWAS (PMID 35710981) was not needed for the pilot: CKDGen European and BBJ East Asian give
cleaner non-overlapping pairs.

## Instruments

p < 5e-8, MAF >= 1 %, biallelic SNVs with rsID; greedy clumping r2 < 0.001 within 10 Mb using 1000 Genomes phase 3
genotypes of the matched super-population (EAS n = 504, EUR n = 503), read by tabix from the EBI 1000G mirror.
Variants absent from 1000G were dropped (same as PLINK). Autosomes only.

| Trait | Ancestry ref | Significant SNVs | Not in ref | Instruments | Mean F | Min F |
|---|---|---|---|---|---|---|
| Albumin, Taiwan Biobank | EAS | 5,522 | 21 | **46** | 75.7 | 29.9 |
| Albumin, BBJ | EAS | 4,519 | 95 | **27** | 65.5 | 30.3 |
| eGFR, BBJ | EAS | 7,815 | 101 | **46** | 57.9 | 30.6 |
| eGFR, CKDGen European | EUR | 23,061 | 123 | **202** | 73.3 | 29.7 |
| Albumin, European (GRCh38 lifted to 37) | EUR | 33,328 | 747 | **265** | 86.9 | 29.8 |

All instruments have F > 29, so weak-instrument bias is not a concern at this stage.

## East Asian bidirectional MR (non-overlapping: Taiwan vs Japan)

Effects are in the units of the source files (both appear to be per SD of the transformed trait). Palindromic SNPs
with EAF 0.42-0.58 dropped. IVW uses multiplicative random effects; weighted median SE from 2,000 bootstraps.

**Albumin (TWB) -> eGFR (BBJ)**, 39 SNPs, mean F 82.9

| Method | Beta | SE | P |
|---|---|---|---|
| IVW | 0.042 | 0.018 | 0.021 |
| Weighted median | 0.040 | 0.017 | 0.018 |
| MR-Egger | 0.127 | 0.036 | 0.001 (intercept -0.0047, p = 0.01) |

Cochran's Q = 151.6 on 38 df (p = 1.7e-15): strong heterogeneity.

Sensitivity (`sens.py`):
- Without GCKR rs1260326 (a known kidney-function locus, Wald p = 4.9e-11 on eGFR): IVW 0.025 (SE 0.018), p = 0.16.
- Removing 4 outliers by per-SNP Q (Bonferroni): IVW 0.021 (SE 0.014), p = 0.15. Dropped rs12729418, rs1260326,
  rs117525671, rs12577019.
- Cis instrument near ALB (rs76989104, chr4:74.03 Mb): Wald 0.056 (SE 0.048), p = 0.24, same direction.

Reading: higher genetically predicted albumin goes with higher eGFR in every method, but the nominal signal rests largely on
the pleiotropic GCKR locus and the Egger intercept flags directional pleiotropy. Treat as suggestive, not causal.

**eGFR (BBJ) -> albumin (TWB)**, 41 SNPs, mean F 56.2

| Method | Beta | SE | P |
|---|---|---|---|
| IVW | 0.131 | 0.140 | 0.35 |
| Weighted median | -0.021 | 0.074 | 0.78 |
| MR-Egger | 0.239 | 0.536 | 0.66 (intercept p = 0.84) |

Q = 430.4 on 40 df. No evidence for kidney function -> albumin.

**Overlapping check (same cohort, biased toward observational): BBJ albumin -> BBJ eGFR**, 26 SNPs:
IVW 0.061 (SE 0.040) p = 0.13; weighted median 0.057 (SE 0.029) p = 0.051; Egger -0.022 p = 0.84. Same direction.

## European bidirectional MR (CKDGen excludes UK Biobank; albumin is EstBB + UKB)

Possible small overlap: Estonian samples may sit in both. eGFR betas in CKDGen are on the ln(eGFR) scale; albumin per its
file's unit.

**Albumin (EUR) -> eGFR (CKDGen EUR)**, 247 SNPs, mean F 88.4

| Method | Beta | SE | P |
|---|---|---|---|
| IVW | 0.0011 | 0.0041 | 0.78 |
| Weighted median | -0.0025 | 0.0030 | 0.42 |
| MR-Egger | 0.0019 | 0.0075 | 0.80 (intercept p = 0.90) |

Q = 2009 on 246 df. Precise null: the IVW 95 % CI (-0.007 to 0.009 ln eGFR) excludes more than about a 1 % change in eGFR.

**eGFR (CKDGen EUR) -> albumin (EUR)**, 195 SNPs, mean F 73.8

| Method | Beta | SE | P |
|---|---|---|---|
| IVW | 0.053 | 0.131 | 0.69 |
| Weighted median | -0.031 | 0.087 | 0.72 |
| MR-Egger | -0.054 | 0.316 | 0.86 (intercept p = 0.71) |

## Overall reading

- Instruments are strong in both ancestries (all F > 29).
- No robust causal effect of serum albumin on eGFR or of eGFR on albumin. The nominal East Asian albumin -> eGFR
  signal (p = 0.02) is not replicated in Europeans, where the estimate is a tight null, and it fades without GCKR.
- For the topic decision: an albumin -> kidney MR paper would likely be a well-powered null, possibly with an
  ancestry-difference angle. That is publishable but weaker than a positive gap.

## Caveats

- eGFR is creatinine-based; albumin-raising loci that change muscle mass or creatinine handling can move eGFR without a
  kidney effect. A cystatin C eGFR outcome would help.
- GCKR and other metabolic loci act on both traits; next step is MR-PRESSO, multivariable MR with lipids/glucose, and
  colocalization at the ALB locus.
- Unit scaling is not yet harmonised between files.
- Clumping used 1000G (n ~ 500 per ancestry), not in-sample LD.

## BBJ serum potassium (Kanai 2018, PMID 29403010)

GWAS Catalog study GCST006031 (132,938 Japanese) has no full summary statistics. pheweb.jp does not list potassium.
JENGER (jenger.riken.jp), where these files were released, did not respond (upstream timeout, HTTP 503) on
2026-12-17, so access terms are unverified. Nothing restricted was downloaded.

## Papers

18 of 19 PMC full texts are in the project folder `research/icd/deep5/ckd_mbd_papers/`; index in
`ckd_mbd_papers/INDEX.tsv` here.
