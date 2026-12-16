# CKD-MBD MR pilot: serum albumin <-> kidney function (status 2026-12-17 01:20 KST)

Follows `ckd_mbd_mr_check.md` (commit 16ea7f7). Goal: instrument strength (F) per ancestry and a quick
two-sample bidirectional MR (IVW, weighted median, MR-Egger) for serum albumin and eGFR.

## Result: not run yet, data download blocked in the cloud session

The cloud session that picked this up on 2026-12-16 could not reach any host that serves the summary
statistics. Each host was tried once and refused by the session's network policy (HTTP 403 at the proxy):

| Data | Official host (from the papers' data availability) | Reached? |
|---|---|---|
| Albumin, Taiwan Biobank (PMID 38116116) | GWAS Catalog GCST90278615 onward; Zenodo 10.5281/zenodo.8303402 and 8303422 | no (www.ebi.ac.uk, zenodo.org) |
| Albumin, BBJ (PMID 34594039) | GWAS Catalog; pheweb.jp | no (www.ebi.ac.uk, pheweb.jp) |
| Albumin, European 599k (PMID 42162431) | GWAS Catalog (GCST90132315 cited in text, check it is the albumin file) | no |
| Albumin and eGFR, Korea KoGES (PMID 40436827) | Zenodo record 7042518; pheweb.jp | not tried (same hosts) |
| eGFR, trans-ancestry 1.2M (PMID 35710981) | CKDGen download site; GWAS Catalog | no (ckdgen.imbi.uni-freiburg.de) |
| eGFR, CKDGen 2019 incl. East Asian (PMID 31152163) | ckdgen.imbi.uni-freiburg.de | no |
| Potassium, BBJ Kanai 2018 (PMID 29403010) | JENGER (jenger.riken.jp); not in PMC | no, access terms not checked |

No instrument counts, F statistics or MR estimates exist yet. Nothing was routed around the block.

## What is needed to run it

Either run steps (1)-(3) from the PC session, which has open internet, or allow these hosts for the cloud
session: www.ebi.ac.uk and ftp.ebi.ac.uk (GWAS Catalog), zenodo.org, pheweb.jp, jenger.riken.jp,
ckdgen.imbi.uni-freiburg.de, plus a host for the 1000 Genomes EAS/EUR LD reference.

Planned non-overlapping combinations (unchanged from the check):
- East Asian: Taiwan Biobank albumin -> BBJ / CKDGen East Asian eGFR, and the reverse.
  Caveat: CKDGen East Asian includes BBJ, so use TWB against CKDGen-EAS minus BBJ, or TWB against BBJ only.
- European: albumin 599k -> CKDGen European eGFR. Caveat: both contain UK Biobank, so overlap bias
  toward the observational estimate; use a non-UKB eGFR release if one exists.

## Papers downloaded (PMC open full text)

18 of 19 PMC records saved as text in the project folder `research/icd/deep5/ckd_mbd_papers/`
(not committed here because the repository is public). `ckd_mbd_papers/INDEX.tsv` lists PMID, PMCID, DOI,
title and any GCST accessions found in the text. PMC gave no full text for PMID 35902130 (CJASN FGF23 MR).
No PMC copy exists for PMIDs 29403010 (BBJ potassium), 35260827, 36062972 and 41342154.
