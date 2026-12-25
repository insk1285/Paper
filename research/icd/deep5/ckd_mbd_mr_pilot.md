# Serum albumin -> kidney function MR: instrument strength and data feasibility (2026-12-25)

Follow-up to `ckd_mbd_mr_check.md`, which ranked serum albumin <-> kidney function first. This file reports the numbers
computed from the actual summary statistics, downloaded from the GWAS Catalog FTP in the cloud session (no local PC).

Method: accessions resolved from the GWAS Catalog release file
`gwas-catalog-download-studies-v1.0.3.1.tsv` (2026-12-08, 247,789 studies). Summary statistics downloaded in full,
gzip-verified, filtered to p < 5e-8, then clumped by distance (keep the most significant variant per 500 kb window) as a
stand-in for LD clumping, which needs a reference panel. Per-variant F = (beta/SE)^2, or z^2 where only a z score is
published. R^2 is the sum of 2*EAF*(1-EAF)*beta^2 where beta is available, and of F/(N+F) for z-score data; the overall F
is R^2(N-k-1) / ((1-R^2)k).

## 1. Exposure: serum albumin

| Dataset | Accession | N | Sig. variants | Independent loci | F mean | F min | F max | R^2 | Overall F |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Taiwan Biobank | GCST90278616 | 92,615 | 6,181 | 52 | 74.3 | 29.8 | 364.5 | 4.10% | 76.1 |
| East Asian meta (Taiwan + BBJ) | GCST90278651 | 213,154 | 11,132 | 84 | 76.7 | 29.9 | 600.5 | 3.02% | 78.9 |
| BioBank Japan | GCST90018725 | 120,539 | 5,240 | 35 | 61.2 | 29.9 | 251.3 | 1.58% | 55.3 |
| European | GCST90451110 | 599,249 | 38,699 | 419 | 101.8 | 29.7 | 4,380.9 | 8.61% | 134.7 |

The European file reports a per-variant sample size that ranges from 413,897 to 599,249, so its overall F is computed at
the study total and is an upper bound.

Every instrument in every dataset clears F > 10, so weak-instrument bias is not a concern. Distance clumping is
conservative relative to LD clumping at r2 < 0.001, so the locus counts are a floor, not a ceiling.

## 2. Outcome data: a real constraint

- **GCST90100220, eGFRcrea, 1,205,871 European + 168,300 East Asian (CKDGen/trans-ancestry 2022, PMID 35710981):**
  the published file carries only variant, alleles, effect allele frequency and p value. With no beta or standard error it
  **cannot serve as an MR outcome**. The large trans-ancestry eGFR GWAS is therefore unusable as published.
- **GCST008058 / GCST008059, CKDGen 2019 eGFRcrea (PMID 31152163):** `Effect` and `StdErr` present. GCST008059 is European
  (N up to 567,460; the file reports n_total_sum 347,599 at the first rows), GCST008058 is all ancestries (504,395).
  The East Asian-only arm, GCST008060 (165,726), has **no summary statistics released**.
- **GCST90018759, BBJ serum creatinine, 150,266 East Asian (PMID 34594039):** beta and standard error present; usable as an
  East Asian kidney-function outcome, with creatinine standing in for eGFR.
- **GCST90278656, East Asian creatinine, 242,881:** z score only, standard error `#NA`; usable only after reconstructing
  beta from z and allele frequency.

## 3. Sample overlap and the design that avoids it

The East Asian albumin meta-analysis (213,154) is Taiwan Biobank (92,615) plus BioBank Japan (120,539), so it overlaps any
BBJ outcome. The clean design is:

- Exposure: **Taiwan Biobank albumin** (52 loci, overall F 76) -> Outcome: **BBJ serum creatinine** (150,266). No overlap.
- European arm: GCST90451110 albumin (599,249; includes Estonian Biobank and UK Biobank) -> CKDGen 2019 eGFR. UK Biobank
  sits in both, so this arm needs overlap-robust methods or a non-UKB exposure (GCST90449367, 185,352).
- Reverse direction: kidney function -> albumin. Note that Commun Biol 2022 (PMID 35856088,
  doi:10.1038/s42003-022-03659-4) already ran CKDGen eGFR -> 60 biochemical traits in 337,138 white British UK Biobank
  participants, serum albumin among them, and reported a suggestive effect. The reverse direction is therefore covered in
  Europeans; the new contribution would be East Asian.

**Coordinate builds differ.** Taiwan Biobank files are on GRCh38 (the ALB locus sits at chr4:73.71 Mb) and BBJ files on
GRCh37 (chr4:74.32 Mb). Harmonising needs a liftover or an rsID-based merge; the BBJ files carry `variant_id` as `NA`, so
liftover is the practical route.

## 4. Verdict

The East Asian arm is feasible today with public data: strong instruments (52-84 loci, all F > 29), a usable
no-overlap outcome, and no prior MR of albumin on kidney function. The main pieces of work before analysis are liftover
between builds, LD clumping with a 1000 Genomes East Asian panel in place of distance clumping, and multivariable MR
adjusting for albuminuria and liver markers, since albumin is set both by liver synthesis and by urinary loss.
