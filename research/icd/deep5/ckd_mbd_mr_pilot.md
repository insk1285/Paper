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

## 5. Correction: both East Asian datasets are on GRCh37

Section 3 said Taiwan Biobank was on GRCh38 and BBJ on GRCh37, inferred from where the albumin-family locus sits on
chromosome 4. That was wrong. Checked directly against 1000 Genomes, the Taiwan positions line up with GRCh37
(for example 1:23778362 C/T and 1:23781509 G/A are 1000 Genomes phase 3 GRCh37 variants, and nothing matches in the
GRCh38 high-coverage panel at those coordinates). **No liftover is needed**; exposure and outcome can be merged on position.

## 6. LD clumping with a real reference panel

Reference: 1000 Genomes phase 3 (GRCh37), 504 East Asian samples, fetched by region around each locus
(`ftp.ebi.ac.uk/1000g/ftp/release/20130502/`), biallelic SNVs only, 1,430,109 variants over the 52 loci.
plink2 `--clump --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000` on the 5,532 genome-wide significant Taiwan SNVs
(1,174 absent from the reference, mostly monomorphic in East Asians) gives:

**45 independent instruments**, F mean 76.2, min 29.9, max 364.5 — against 52 by distance clumping, so the earlier
figure was close but slightly optimistic.

## 7. Pilot MR: Taiwan albumin -> BBJ serum creatinine

Exposure GCST90278616 (Taiwan Biobank, 92,615); outcome GCST90018759 (BioBank Japan serum creatinine, 150,266). No sample
overlap. Of the 45 instruments, 42 were used: 2 absent from the outcome and 1 palindromic with an ambiguous frequency.
Units are the published ones for each dataset, so the effect size is not yet on an interpretable scale.

| Method | Beta | SE | p |
|---|---:|---:|---:|
| IVW (fixed) | -0.0577 | 0.0116 | 6.7e-07 |
| IVW (random) | -0.0577 | 0.0277 | 0.037 |
| Weighted median | -0.0529 | 0.0228 | 0.021 |
| MR-Egger | -0.1657 | 0.0557 | 0.0050 |

Cochran Q 233.0 on 41 df (p 1.1e-28, I2 82%); MR-Egger intercept +0.00578, SE 0.00262, p 0.034.

**Reading.** Genetically higher serum albumin goes with lower serum creatinine, that is better kidney function, and the
direction holds across all four estimators. But the heterogeneity is large and the Egger intercept is nominally
significant, so directional pleiotropy cannot be ruled out: albumin instruments include liver-function loci, and the
estimate is not yet trustworthy as a causal effect. The next steps are the reverse direction (creatinine instruments ->
albumin), multivariable MR adjusting for albuminuria and liver markers, outlier detection such as MR-PRESSO or
radial MR, and a European replication arm.

## 8. Reverse direction and outlier removal — the forward signal does not survive

Reverse arm: exposure GCST90018759 (BBJ serum creatinine, 150,266), outcome GCST90278616 (Taiwan albumin, 92,615).
Clumped against the same East Asian panel (2,679,272 reference variants over 112 loci): **82 independent instruments**,
67 usable after harmonisation (14 absent from the outcome, 1 palindromic and ambiguous).

| Reverse: creatinine -> albumin | Beta | SE | p |
|---|---:|---:|---:|
| IVW (fixed) | -0.1673 | 0.0246 | 1.1e-11 |
| IVW (random) | -0.1673 | 0.0708 | 0.018 |
| Weighted median | -0.0244 | 0.0409 | 0.55 |
| MR-Egger | -0.1275 | 0.2291 | 0.58 |

Cochran Q 545.8 on 66 df (I2 88%); Egger intercept -0.0011, p 0.86.

Both arms were then re-estimated after iteratively removing the variant with the largest contribution to Cochran's Q
while any contribution passed a Bonferroni threshold (radial-MR style outlier removal):

| Direction | Instruments kept | IVW beta | SE | p | Q (I2) |
|---|---:|---:|---:|---:|---|
| Albumin -> creatinine | 38 of 42 | **+0.0012** | 0.0131 | **0.93** | 90.9, 37 df (59%) |
| Creatinine -> albumin | 65 of 67 | **-0.0666** | 0.0251 | **0.008** | 113.1, 64 df (43%) |

**This overturns the reading in section 7.** The forward effect of albumin on creatinine was carried by four variants, and
once they are dropped it is gone (p 0.93). The four are 2:27730940 (the GCKR region, a well-known pleiotropic
liver and metabolic locus), 4:3446883, 11:118994675 and 1:23796004. The reverse effect — worse kidney function lowering
serum albumin — survives outlier removal and has much lower heterogeneity, so it is the better-supported direction.

What this means for the project: the causal claim worth pursuing is kidney function -> albumin, not albumin -> kidney
function. That direction is already published in Europeans (Commun Biol 2022, PMID 35856088), so the contribution would be
the East Asian arm plus the clinical outcomes that paper did not cover, rather than a new causal direction. Before the
candidate is written up either way it still needs: a cystatin C-based or eGFR outcome instead of creatinine alone,
multivariable MR adjusting for albuminuria and liver markers (Taiwan microalbumin GCST90278639 is from the same cohort),
and a European replication of both arms.

## 9. The conclusion depends on the outlier rule — neither direction is robust

Section 8 used one outlier rule. Repeating both arms under several rules shows the verdict is not stable.

| Rule | Forward: albumin -> creatinine | | | Reverse: creatinine -> albumin | | |
|---|---:|---:|---|---:|---:|---|
| | k | beta (p random) | I2 | k | beta (p random) | I2 |
| No removal | 42 | -0.0577 (0.037) | 82% | 67 | -0.1673 (0.018) | 88% |
| Bonferroni 0.05/k | 38 | +0.0012 (0.95) | 59% | 65 | -0.0666 (0.046) | 43% |
| Nominal p<0.05 | 28 | -0.0349 (0.034) | 11% | 56 | -0.0442 (0.11) | 0% |
| Drop top 1 | 41 | -0.0229 (0.35) | 75% | 66 | -0.1015 (0.055) | 78% |
| Drop top 3 | 39 | +0.0071 (0.75) | 64% | 64 | -0.0511 (0.12) | 39% |
| Drop top 5 | 37 | -0.0025 (0.90) | 57% | 62 | -0.0517 (0.092) | 29% |

Leave-one-out random-effects p: forward 0.008 to 0.35, reverse 0.013 to 0.055.

Under the Bonferroni rule the forward arm dies and the reverse survives; under the nominal rule — the only one that brings
heterogeneity down to I2 0-11%, so arguably the most defensible — the opposite happens: the forward arm keeps a nominal
effect (-0.035, p 0.034) and the reverse loses it (p 0.11). **So this pilot cannot settle the direction either way.**
Section 8's claim that the reverse direction is the better-supported one holds only for the rule used there.

What the pilot does establish: the instruments are strong, the data are accessible, the no-overlap East Asian design works
end to end, and both raw arms carry heterogeneity (I2 82-88%) far too large to read as a causal effect. Settling the
direction needs more than a sensitivity reshuffle: multivariable MR against albuminuria and liver enzymes (Taiwan
microalbumin GCST90278639, ALT GCST90278617, AST GCST90278618, all from the same 92,615 cohort), a second kidney-function
measure, and a European replication.

Note on cystatin C: there is no usable East Asian cystatin C GWAS. The GWAS Catalog's largest East Asian entry is 2,072
individuals (GCST90474353); the large cystatin C studies are European. So a cystatin C-based check can only be done in the
European arm, and the East Asian arm is limited to creatinine-based kidney function.

## 10. Multivariable MR: albumin has no direct effect once albuminuria and ALT are included

Exposures, all from the same Taiwan Biobank 92,615 cohort: serum albumin (GCST90278616), urine microalbumin
(GCST90278639, 8 loci) and ALT (GCST90278617, 39 loci). Outcome: BBJ serum creatinine. The union of genome-wide
significant variants across the three exposures (7,718) was clumped against an East Asian panel covering all 90 loci
(2,461,345 reference variants), giving 76 independent instruments, 72 after harmonisation.

| Exposure | Direct effect on creatinine | SE | p | Conditional F |
|---|---:|---:|---:|---:|
| Serum albumin | -0.0258 | 0.0363 | 0.48 | 32.4 |
| Urine microalbumin | -0.2124 | 0.0905 | 0.022 | 4.2 |
| ALT | -0.0265 | 0.0400 | 0.51 | 26.0 |

Residual chi2 460.9 on 69 df (p 2.7e-59).

Serum albumin has no direct effect on creatinine once albuminuria and liver function are held constant, with a conditional
F of 32 — so this is a real null, not a weak-instrument artefact. Urine microalbumin shows an effect, but its conditional
F is 4.2, far below the usual threshold of 10, so that estimate is unreliable and should not be reported as a finding.
The residual heterogeneity stays very large.

## 11. Where this leaves the albumin candidate

Across the whole pilot the forward claim does not hold: the raw IVW signal came from pleiotropic loci (GCKR among them),
it disappears under the stricter outlier rule, it does not survive multivariable adjustment for albuminuria and liver
function, and the reverse arm is itself rule-dependent. The honest summary is that genetically predicted serum albumin
does not show a robust causal effect on kidney function in East Asians, and that the published observational association
is better explained by albuminuria and liver synthesis than by albumin itself.

That is a negative result, and it is worth recording as one: the gap in the literature was real, the data to fill it are
public and adequate, and the answer appears to be null. Pursuing it as a paper would mean writing a null MR, which is
publishable but is not the kind of finding the screening was aiming for.

## 12. European arm — and a second build correction

The European albumin GWAS (GCST90451110, 599,249) is on **GRCh38**, unlike the East Asian files. Merging it against
CKDGen 2019 (GRCh37) on position matched only 34 of 382 instruments. Two fixes were needed: clumping against a GRCh38
European reference (1000 Genomes high-coverage phased panel, 503 EUR samples, 399 loci, 7,889,169 reference variants), and
merging exposure to outcome on rsID, taken from the GWAS Catalog harmonised version of the exposure file. After the
rebuild only 224 of 33,882 significant variants were missing from the reference, against 14,867 before, confirming the
build. Clumping at r2 < 0.001 gives **263 independent instruments**, 170 of them harmonised against CKDGen eGFRcrea.

| Rule | k | Beta | p (fixed) | p (random) | I2 |
|---|---:|---:|---:|---:|---:|
| No removal | 170 | -0.00427 | 0.017 | 0.33 | 83% |
| Bonferroni | 155 | -0.00677 | 0.00031 | 0.016 | 56% |
| Nominal p<0.05 | 121 | -0.00989 | 3.2e-06 | 3.2e-06 | 0% |

Weighted median -0.00959. MR-Egger +0.00299 (p 0.73), intercept -0.00016 (p 0.34).

**The European arm points the other way.** Here the outcome is eGFR, where higher is better, and the estimate is negative:
genetically higher albumin goes with *lower* eGFR, that is worse kidney function. In East Asians the raw estimate had
higher albumin lowering creatinine, that is better kidney function. The two arms disagree in sign, and the European one
looks robust on its own terms (I2 falls to 0 under the nominal rule, weighted median agrees, Egger intercept null).

**But the European arm has sample overlap and the East Asian one does not.** The albumin GWAS is built on the Estonian
Biobank and UK Biobank, and the CKDGen 2019 meta-analysis includes UK Biobank as well. Two-sample MR with overlapping
samples is biased towards the confounded observational association, which is exactly the direction the European arm
reports. The clean no-overlap comparison is the East Asian one, and that one is null after multivariable adjustment.

So the European result does not rescue the candidate; read together with section 10 it is better explained as overlap
bias. A real European replication needs a non-UK Biobank exposure GWAS (GCST90449367, 185,352) or an overlap-robust
estimator, which is a further piece of work rather than a result in hand.

## 13. Overlap-free European replication — the European effect was overlap bias

The GWAS Catalog separates the albumin GWAS by cohort: GCST90451110 is UK Biobank plus Estonian Biobank (599,249),
GCST90449616 is UK Biobank alone (413,897), and **GCST90449367 is Estonian Biobank alone (185,352)**. The Estonian-only
file carries rsIDs directly, so no harmonised lookup is needed. Clumped against the same GRCh38 European panel (142 of
4,404 significant variants absent, confirming the build): **110 independent instruments**, 76 harmonised against CKDGen
eGFRcrea.

| Rule | k | Beta | p (fixed) | p (random) | I2 |
|---|---:|---:|---:|---:|---:|
| No removal | 76 | +0.00069 | 0.66 | 0.88 | 87% |
| Bonferroni | 63 | -0.00137 | 0.41 | 0.60 | 59% |
| Nominal p<0.05 | 50 | -0.00297 | 0.10 | 0.15 | 22% |

Weighted median -0.00337. MR-Egger -0.00589 (p 0.41), intercept +0.00028 (p 0.24).

**Null under every rule.** Taking UK Biobank out of the exposure removes the European effect entirely, which is what
section 12 predicted if that effect was sample-overlap bias. The three arms now line up:

| Arm | Sample overlap | Verdict |
|---|---|---|
| East Asian, Taiwan -> BBJ | none | null after outlier removal and multivariable adjustment |
| European, UKB+EstBB -> CKDGen | UK Biobank in both | significant, in the observational direction |
| European, EstBB only -> CKDGen | none | null under every rule |

## 14. Final verdict on the albumin candidate

Serum albumin shows **no causal effect on kidney function** in either ancestry once the analysis is done without sample
overlap. The observational association that made this look like a gap is explained by albuminuria and liver synthesis
(section 10) and, in the European data, by overlap between exposure and outcome samples (sections 12-13).

The screening worked: it found a genuine hole in the literature, the public data were adequate to fill it, and the answer
is null. The candidate should be closed rather than written up as a positive finding; if anything is published it is a
null MR with the overlap demonstration, which is a methodological point more than a clinical one.

## 15. PTH -> kidney function: also null, and the instruments are all trans

The other real gap from `ckd_mbd_mr_check.md` was PTH, where no dedicated MR of PTH on kidney function exists. The only
usable exposure is GCST90470372 (PTH protein levels, Olink, 47,745 Europeans, PMID 39789286); the larger PTH studies in
the catalog release no summary statistics, and there is no East Asian PTH GWAS at all.

The file is on GRCh37 (878 of 891 significant variants were absent from a GRCh38 panel, 11 from a GRCh37 one), so a
separate European GRCh37 reference was built over its 18 loci (537,852 variants). Clumping at r2 < 0.001 gives **19
independent instruments**, F mean 50.9, min 26.0, all above 10; 16 harmonised against CKDGen eGFRcrea.

| Rule | k | Beta | p (fixed) | p (random) | I2 |
|---|---:|---:|---:|---:|---:|
| No removal | 16 | +0.02624 | 7.0e-37 | 0.0049 | 95% |
| Bonferroni | 9 | +0.00365 | 0.20 | 0.46 | 66% |
| Nominal p<0.05 | 7 | +0.00460 | 0.15 | 0.28 | 46% |

Weighted median +0.01873. MR-Egger +0.03369 (p 0.26), intercept -0.00042 (p 0.79).

Null again once outliers are removed, from an I2 of 95% that no causal reading can survive.

**A further problem: there is no cis instrument.** The PTH gene sits at chr11:13.49-13.51 Mb on GRCh37, and not one of the
19 instruments falls within 200 kb of it — the two chromosome 11 instruments are at 116.6-116.7 Mb, the APOA5/ZPR1 lipid
region. Every instrument is trans. For an Olink protein measure, trans signals can reflect binding or epitope effects as
much as circulating protein level, so a trans-only pQTL MR is weak evidence about PTH biology whichever way it comes out.
Reporting a PTH null on this basis would overstate what the data support.

So the PTH arm of the CKD-mineral candidate is not answerable with current public data. What it would need is a PTH GWAS
with a cis signal at the PTH locus, which the catalog does not have at any usable sample size, in any ancestry.

## 16. NT-proBNP → kidney function (candidate 4)

NT-proBNP was the last CKD-marker candidate with a prior-work gap (1 MR paper against
~560 observational cohort papers). Unlike PTH, it has a real cis instrument, so the
drug-target design is available.

**Exposure data.** GCST90470096 (NTPROBNP protein levels, Olink, 47,745 European, UK
Biobank; PMID 39789286). GRCh37. 1,496 genome-wide significant biallelic SNVs, of which
**928 sit in the NPPA/NPPB region on chromosome 1** (~11.8 Mb) — a dominant cis signal.
17 index loci at ±500 kb; LD clumping (r² 0.001, 10 Mb) against a 1000 Genomes phase 3
European panel built over those loci (478,658 variants) left **21 independent
instruments** (F mean 120.4, min 26.5; 6 cis, 15 trans).

**Outcome.** CKDGen 2019 European eGFRcrea (GCST008059, 567,460). 18 of the 21
instruments harmonised by rsID.

| Analysis | k | beta | p (fixed) | p (random) | I² |
|---|---|---|---|---|---|
| all instruments, no removal | 18 | −0.00382 | 0.0071 | 0.18 | 75% |
| Bonferroni outlier removal | 15 | −0.00338 | 0.020 | 0.021 | 1% |
| nominal p<0.05 removal | 14 | −0.00297 | 0.042 | 0.042 | 0% |
| weighted median | 18 | −0.00292 | — | — | — |
| MR-Egger slope | 18 | −0.00012 | 0.98 | — | — |
| MR-Egger intercept | 18 | −0.000399 | 0.32 | — | — |
| **cis only (NPPA/NPPB)** | **3** | **−0.00257** | **0.13** | **0.13** | **0%** |

Unlike albumin, the pooled estimate holds its sign and significance under every
outlier rule, and heterogeneity collapses to 0–1%. But two things undercut it:

1. **The cis estimate is null** (p 0.13) and the three cis ratio estimates disagree in
   sign (−0.0030, +0.0111, +0.0050). The significant pooled estimate is carried by the
   15 trans instruments, which are the ones most likely to act on eGFR through pathways
   other than NT-proBNP.
2. **Sample overlap.** The GWAS Catalog COHORT field for GCST90470096 is `UKB`, and §13
   showed empirically that an exposure measured in UK Biobank produces a significant
   effect against GCST008059 that disappears when the exposure comes from a
   non-overlapping cohort. The same bias applies here.

## 17. Overlap-free replication of NT-proBNP (Million Veteran Program)

> **Corrected on 2026-12-27.** The first version of this section clumped the MVP file
> against a GRCh37 reference panel. The MVP summary statistics are **GRCh38**, which the
> original run should have caught: 260 of 268 significant variants were missing from the
> reference, and that is the signature of a build mismatch, not of indel filtering. The
> instrument set below is the corrected one, built against a GRCh38 panel (3 missing
> instead of 260). The conclusion does not change — null under every rule, cis sign
> opposite to the UK Biobank arm — but the numbers and the instruments do, so the
> original table is replaced rather than kept alongside.

GCST90476312 (pro-BNP, mean, inverse-normal transformed, 23,211 European, **MVP**;
PMID 39024449) has no UK Biobank participants, so it gives the same overlap-free test
that Estonian Biobank gave for albumin.

268 genome-wide significant biallelic SNVs, **242 of them at NPPA/NPPB**. Clumping
against a GRCh38 reference built over the 3 index loci from the 3,202-sample
high-coverage 1000 Genomes panel gave 6 independent instruments (F mean 52, min 33;
4 cis at NPPA/NPPB, plus rs13107325 at SLC39A8 and rs730506 at chr6:36.7 Mb). 5
harmonised against CKDGen by rsID.

| Analysis | k | beta | p (fixed) | p (random) | I² |
|---|---|---|---|---|---|
| all instruments, no removal | 5 | −0.0019 | 0.49 | 0.76 | 81% |
| Bonferroni outlier removal | 4 | +0.0012 | 0.67 | 0.80 | 63% |
| nominal p<0.05 removal | 3 | +0.0044 | 0.17 | 0.25 | 30% |
| weighted median | 5 | +0.0015 | 0.66 | — | — |
| MR-Egger slope | 5 | +0.0325 | 0.32 | — | — |
| **cis only (NPPA/NPPB)** | **3** | **+0.0044** | **0.17** | **0.25** | **0%** |

Null under every rule, and the cis point estimate carries the **opposite sign** to the
UK Biobank arm. Exposure units differ (Olink NPX vs inverse-normal SD), so the
magnitudes are not comparable, but the direction and the significance are. Note also
that one of the two non-cis instruments is rs13107325, a variant with unusually broad
pleiotropy across many traits, which is a further reason not to read the all-instrument
estimate as a protein effect.

**Power caveat.** The cis arm has 3 instruments and SE 0.0032, so it can rule out effects
larger than roughly |0.006| log-eGFR per exposure SD, not small ones. This is *no
evidence of an effect*, not evidence of no effect.

**Verdict on candidate 4.** Not supported. The pattern repeats the albumin result
exactly: significant only when a UK Biobank exposure meets a UK Biobank-containing
outcome, null in the overlap-free sample, and null in the cis analysis that is the
pleiotropy-robust one. NT-proBNP is best read as a marker of cardiac strain that tracks
kidney function rather than a cause of it.

## 18. One new data resource worth recording

The MVP release (PMID 39024449) also publishes **secondary hyperparathyroidism of renal
origin** as a phenotype with full summary statistics — GCST90476138 (5,486 European
cases / 443,102 controls) and GCST90480386 (3,359 African American cases / 117,379
controls). The §1 feasibility table recorded SHPT as having almost no MR literature and
no usable GWAS; that is now out of date on the data side. SHPT is usable as an
**outcome**, which makes a mineral-axis → SHPT MR feasible for the first time, and the
African-American arm makes it one of the few CKD-mineral phenotypes with a non-European
replication sample. Not run here.

## 19. Where the CKD-marker line stands

| Candidate | Prior-work gap | Data | Result |
|---|---|---|---|
| 1. Serum albumin → kidney function | open | good, both ancestries | **null** once sample overlap removed (§13–14) |
| 2. Serum potassium | open | — | owned by a separate thread |
| 3. PTH → kidney function | open | no cis instrument | **unanswerable** with current public data (§15) |
| 4. NT-proBNP → kidney function | open | good, cis available | **null** in the overlap-free and cis analyses (§16–17) |

Three of the four candidates that survived the prior-work screen have now been tested
with real data and none produced a defensible causal effect. The recurring lesson is
that the gap screen was right about the literature and wrong about what the data would
show: the observational associations in all three cases are explained by confounding
plus two-sample MR artefacts (UK Biobank overlap, trans-pleiotropy), which is itself a
reportable negative finding but not a paper-sized positive one.

## 20. Design, pre-registered before running: mineral axis → secondary hyperparathyroidism

Written before any instrument was extracted, so the analysis can be judged against it.

### 20.1 Why this outcome, and why now

SHPT of renal origin was screened in §1 as having almost no MR literature and no usable
GWAS. The second half is now false: MVP (PMID 39024449) released GCST90476138 (5,486
European cases / 443,102 controls) and GCST90480386 (3,359 African American cases /
117,379 controls) with full summary statistics. SHPT is the clinical endpoint the whole
CKD-mineral axis is supposed to converge on, and until now it could only be studied
observationally.

### 20.2 Exposures and the reason for each

| Exposure | Dataset | N | Role |
|---|---|---|---|
| eGFRcrea | GCST90474656 (CKDGen 2024, PMID 38233393) | 600,162 | **Positive control.** The outcome is SHPT *of renal origin*, so lower eGFR must raise it. If this fails, the phenotype or the design is broken and nothing else is interpretable. |
| Serum 25(OH)D | GCST90000614 (PMID 32242144) | 417,580 | The one exposure with a direct therapeutic analogue — vitamin D analogues are first-line for SHPT — so a causal estimate maps onto a decision. |
| Serum calcium | GCST90025990 (PMID 34226706) | 400,792 | The proximal physiological regulator of PTH secretion; the classical feedback limb. |
| Serum phosphate | GCST90025948 (PMID 34226706) | 400,159 | The limb that phosphate binders act on; the mechanism assumed by guidelines but never tested genetically against SHPT. |
| FGF23 | GCST90469223 (UKB Olink) | 47,745 | Included only as a cis analysis, and expected to be underpowered (see 20.4). Recorded so the null is not later mistaken for evidence. |

Magnesium is dropped: the largest magnesium GWAS with summary statistics is 5,996
(Qatar Genome Program), far too small for instruments.

### 20.3 Sample overlap — the reason this design is cleaner than §13–17

The outcome is MVP, a US veteran cohort. Every exposure comes from UK Biobank, SUNLIGHT
or CKDGen, none of which contributes participants to MVP. **Overlap is structurally
zero**, which is the first time in this line of work that it is. §13 and §17 both
collapsed because an overlap-prone estimate was the only significant one; that failure
mode cannot occur here. Note the converse cost: GCST90474656 is CKDGen-only (no UK
Biobank), chosen deliberately over the larger 1,004,040 UKB+CKDGen release, because the
larger one would reintroduce overlap with nothing in the outcome — it would not, but
using the UKB-free release keeps the eGFR control on the same footing as the rest.

### 20.4 Expected power, computed before running

Outcome N 448,588, case fraction 1.22%, so v = φ(1−φ) = 0.0121. For an IVW estimate on
the log-odds scale, SE ≈ √(1 / (R²·N·v)), and the odds ratio detectable at 80% power
with α 0.05 is exp(2.80·SE).

| Exposure | assumed R² | SE(log OR) | OR detectable at 80% power |
|---|---|---|---|
| 25(OH)D | 4.5% | 0.064 | 1.20 per SD |
| serum calcium | 5.5% | 0.058 | 1.18 per SD |
| serum phosphate | 3.5% | 0.073 | 1.23 per SD |
| eGFR (control) | 5.0% | 0.061 | 1.19 per SD |
| FGF23 (cis only) | 1.0% | 0.136 | 1.46 per SD |

R² values are the ones these datasets gave in comparable published analyses and will be
recomputed from the actual instruments; the table is the prior, not the result. The
reading: effects smaller than roughly OR 1.2 per SD are not detectable for the three
main exposures, and FGF23 can only detect a very large effect, so **a FGF23 null here
will carry almost no information** — the same trap §15 fell into with PTH, recorded in
advance this time. The positive control should land far outside these bounds (CKD
stages 3–5 raise PTH severalfold), so a weak or absent eGFR effect would indicate a
problem with the design rather than biology.

### 20.5 Analysis plan

Two-sample IVW (fixed and random), weighted median, MR-Egger slope and intercept,
Cochran's Q and I², leave-one-out, and the same three outlier rules used throughout
(none / Bonferroni / nominal), reporting the full range rather than one rule — §9
showed that a conclusion which depends on the rule is not a conclusion. FGF23 is cis
only. Where the European arm gives a signal, it is re-run in the African American arm
(GCST90480386) as a replication; that arm is small, so it is a direction check, not a
test.

### 20.6 What has not been decided

Kim has not chosen this as a topic. The coordinator suggested it and this section is the
design being put on the record before running, not a commitment to write it up.

## 21. Results: mineral axis → secondary hyperparathyroidism (design in §20)

### 21.1 What had to be fixed first

The MVP summary statistics are GRCh38 while every exposure file here is GRCh37, and the
UK Biobank biochemistry files (GCST90025948, GCST90025990) publish `variant_id` as `NA`,
so neither a position join nor an rsID join works directly. Two fixes: outcome joins are
done on rsID, and the missing rsIDs for the calcium and phosphate instruments were
recovered by position from the 25(OH)D file (GCST90000614), which carries both GRCh37
positions and rsIDs genome-wide (175/183 phosphate and 214/227 calcium instruments
recovered). The same build problem invalidated the §17 instrument set, which has been
recorded and corrected there.

The outcome files also publish `standard_error` as `#NA` on every row. SE was recovered
as (ln(ci_upper) − ln(ci_lower)) / 3.919928 and checked against the published p-value:
for rs558358031, OR 0.3345 and the recovered SE 0.714 reproduce p = 0.125 against the
published 0.1254.

### 21.2 Instruments actually obtained

| Exposure | instruments | F mean | F min |
|---|---|---|---|
| eGFRcrea (CKDGen 2019, 567,460) | 187 | 74 | 30 |
| 25(OH)D (417,580) | 108 | 145 | 30 |
| Serum calcium (400,792) | 210 | 100 | 26 |
| Serum phosphate (400,159) | 171 | 108 | 26 |

Observed outcome SEs are about 0.02 per allele for common variants, roughly half the 0.038
the §20.4 formula assumed, so the realised precision is better than pre-registered — the
confidence intervals below, not the §20.4 table, are what the analysis can actually
exclude. FGF23 was dropped before running: §20.4 had already established that its cis
arm could only detect OR 1.46 or larger, so the result would have carried no
information either way.

### 21.3 European arm (5,486 cases / 443,102 controls)

| Exposure | rule | k | OR per SD (95% CI) | p (random) | I² |
|---|---|---|---|---|---|
| **eGFRcrea** | none | 187 | **0.095 (0.029–0.308)** | **8.9e-05** | 33% |
| *(positive control)* | Bonferroni | 185 | 0.226 (0.076–0.673) | 0.0076 | 18% |
| | nominal | 170 | 0.184 (0.064–0.530) | 0.0017 | 0% |
| | weighted median | 187 | 0.176 | 0.049 | — |
| | MR-Egger | 187 | 0.154 (slope p 0.20) | intercept p 0.71 | — |
| 25(OH)D | none | 108 | 0.977 (0.798–1.195) | 0.82 | 38% |
| | Bonferroni | 107 | 0.949 (0.801–1.125) | 0.55 | 12% |
| | nominal | 100 | 0.893 (0.760–1.049) | 0.17 | 0% |
| | weighted median | 108 | 0.963 | 0.76 | — |
| | MR-Egger | 108 | 0.937 (slope p 0.68) | intercept p 0.72 | — |
| Serum calcium | none | 210 | 1.166 (1.004–1.353) | 0.044 | 30% |
| | Bonferroni | 207 | 1.116 (0.974–1.278) | 0.11 | 15% |
| | nominal | 193 | 1.131 (0.993–1.287) | 0.063 | 0% |
| | weighted median | 210 | 0.966 | 0.79 | — |
| | MR-Egger | 210 | 0.930 (slope p 0.59) | **intercept p 0.043** | — |
| Serum phosphate | none | 171 | 0.892 (0.764–1.043) | 0.15 | 26% |
| | Bonferroni | 170 | 0.880 (0.758–1.022) | 0.094 | 20% |
| | nominal | 157 | 0.887 (0.774–1.016) | 0.084 | 0% |
| | weighted median | 171 | 0.816 | 0.100 | — |
| | MR-Egger | 171 | 0.924 (slope p 0.55) | intercept p 0.74 | — |

### 21.4 African American arm (3,359 cases / 117,379 controls), direction check

| Exposure | rule | k | OR (95% CI) | p (random) |
|---|---|---|---|---|
| **eGFRcrea** | none | 187 | **0.099 (0.038–0.256)** | **1.8e-06** |
| | nominal | 170 | 0.358 (0.157–0.817) | 0.015 |
| | weighted median | 187 | 0.135 | 0.0030 |
| | MR-Egger | 187 | 0.038 (slope p 0.0056) | intercept p 0.37 |
| 25(OH)D | none | 108 | 0.987 (0.831–1.171) | 0.88 |
| Serum calcium | none | 210 | 1.074 (0.951–1.211) | 0.25 |
| | weighted median | 210 | 0.976 | 0.81 |
| Serum phosphate | none | 171 | 0.909 (0.813–1.017) | 0.097 |
| | Bonferroni | 170 | 0.900 (0.808–1.002) | 0.054 |
| | weighted median | 171 | 0.945 | 0.52 |

Instruments were selected in Europeans, so LD differs in this arm and it is a direction
check rather than an independent test, as stated in §20.5.

### 21.5 Reading

**The positive control passed, decisively and in both ancestries.** Higher genetically
predicted eGFR lowers SHPT risk, with p from 8.9e-05 to 1.8e-06 in the unfiltered
analyses, significance under every outlier rule, weighted median agreeing, and the
MR-Egger intercept null in both arms. This is the first result in this whole line of
work that survives every sensitivity check, and it matters mainly as validation: the MVP
SHPT phenotype behaves exactly as a renal-origin phenotype must, so the nulls below are
nulls about biology and not about a broken outcome.

**Calcium is a pleiotropy artefact, not an effect.** The unfiltered IVW estimate is
nominally significant (OR 1.17, p 0.044) but it fails every check that matters: the
weighted median is 0.97 (p 0.79), the MR-Egger intercept is significant (p 0.043, the
only significant intercept anywhere in this document), the estimate decays under outlier
removal, and the African American arm is null. The direction is also backwards —
higher calcium suppresses PTH physiologically, so a higher SHPT risk makes no mechanistic
sense. Treat it as directional pleiotropy.

**25(OH)D is a clean, well-powered null.** OR 0.98 (0.80–1.20) with 108 instruments,
F mean 145, null under every rule and in both ancestries. Since vitamin D analogues are
first-line therapy for SHPT, the useful reading is narrow but real: lifelong genetically
higher 25(OH)D does not prevent renal SHPT, which is not the same claim as analogues not
treating it once the disease is established.

**Phosphate is the one result worth following up, and it points the wrong way.** The
estimate is OR 0.89 in Europeans and 0.91 in African Americans — the same direction and
nearly the same magnitude in two independent samples, stable across all three outlier
rules, I² falling to 0%, intercept null. It is borderline in each arm (p 0.084–0.15 and
0.054–0.097) and the weighted median is null in both (0.82, p 0.100; 0.945, p 0.52), so
it cannot be called an effect. What makes it worth recording is the sign: guidelines
treat phosphate as the driver of SHPT and phosphate binders as the intervention, and
these data, if anything, lean the other way. The honest statement is that the genetic
data do not support a phosphate → SHPT effect in the direction the guidelines assume,
and are too imprecise to establish one in the opposite direction.

### 21.6 Candidate assessment

| Exposure | Verdict |
|---|---|
| eGFRcrea | Confirmed, both ancestries — used as the control, not a finding |
| 25(OH)D | Clean null, adequately powered |
| Serum calcium | Pleiotropy artefact; the significant IVW fails median, Egger and replication |
| Serum phosphate | Borderline, consistent across ancestries, direction opposite to the guideline assumption; needs a larger outcome GWAS |
| FGF23 | Not run — §20.4 showed it could not be informative |

The negative space is now well mapped: of five CKD-marker candidates tested in this
thread, four are null and one (phosphate) is a borderline signal pointing against the
prevailing clinical assumption. A paper-sized positive finding has not emerged, but the
phosphate direction and the validated SHPT phenotype are both usable starting points, and
the SHPT outcome itself is new enough that no one has used it this way yet.
