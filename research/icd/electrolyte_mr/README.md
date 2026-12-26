# Serum electrolytes and disease: gap screen and first MR pilot (2026-12)

Two steps, both exploratory:

1. **Gap screen** (`scan.py`, `gap_beyond_albumin.md`, `gap_beyond_albumin_scan.csv`): 40 blood and
   physiological exposures x 68 diseases = 2,720 pairs, counted in Europe PMC as observational papers vs
   Mendelian randomization papers. Serum sodium had the lowest MR-to-observational ratio of all 40
   exposures; chloride and potassium followed.
2. **MR pilot** (`mr.py`, `run2.py`, `electrolyte_hf_mr_pilot.md`): sodium and potassium (MVP European,
   ~421k, GWAS Catalog GCST90476395 / GCST90476307) against heart failure (FinnGen R12 I9_HEARTFAIL,
   37,653 cases), both directions. Instruments in `*_iv.tsv`, printed results in `*_out*.txt`.

`f.py` computes instrument strength and eGFR-locus overlap from GWAS Catalog curated associations.

Headline: sodium is null in both directions; potassium shows OR 0.86 per SD on heart failure after
dropping eGFR loci, but heart failure also raises potassium, so reverse causation and diuretic use are
not excluded. **Instruments were clumped by distance, not by LD** - the counts and standard errors need
redone with LD pruning against 1000 Genomes phase 3 European (GRCh38 positions): about a third of the
distance-clumped instruments were correlated (r2 >= 0.001) and were dropped. The potassium signal survives
(OR 0.85, p=0.0024); sodium stays null.

## LD pruning

`gt.py` reads 1000 Genomes phase 3 (GRCh38 positions) straight off the public S3 bucket by parsing the
tabix index and issuing byte-range requests, so no panel is stored locally. `ldcheck.py` computes r2
between same-chromosome instrument pairs within 10 Mb in the 503 European samples and drops the weaker
member of any pair at r2 >= 0.001. Logs in `na_ld.log` / `k_ld.log`, pruned instruments in `*_iv_ld.tsv`,
MR output in `ld_mr_out.txt`.

Instrument counts differ by stage and are not comparable across them: 38/49 (GWAS Catalog curated
associations) -> 377/363 (full summary statistics, 500 kb distance clumping) -> 251/244 (after LD pruning)
-> 157/165 (after harmonisation with the outcome).

## Multivariable MR (the result that matters)

`electrolyte_hf_mvmr.md`, raw output in `mvmr_out.txt`. Of the 165 potassium instruments, 89 (54%) are
genome-wide significant for systolic or diastolic blood pressure, BMI, eGFR or HbA1c in the same MVP
European cohort (`exposure_rows/*.rows`). Dropping those leaves OR 0.99 (p=0.87); multivariable MR gives
potassium OR 1.05 (p=0.41) while systolic blood pressure gives OR 1.84 (p=1.9e-8), which also serves as a
positive control. The potassium-heart failure signal is blood pressure, not potassium.
