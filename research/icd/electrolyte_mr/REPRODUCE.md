# Reproducing the electrolyte MR atlas

Status: reproduction notes, not a packaged pipeline. Scripts were written for a scratch directory
(`/tmp/w`) and contain hard-coded paths; to rerun, copy this folder to `/tmp/w` or edit the paths.
Nothing here has been re-run from a clean checkout. Python 3 with numpy and matplotlib; no other
dependencies (tabix reading is done by `tbx.py`).

## Data (all public)
| Data | Source | Used for |
|---|---|---|
| MVP European electrolyte GWAS | GWAS Catalog GCST90476395 (Na), GCST90476307 (K), GCST90475194 (Cl), GCST90475148 (HCO3) | exposures |
| FinnGen R12 summary statistics | storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_<ENDPOINT>.gz (tabix by byte range) | 54 outcomes |
| 1000 Genomes phase 3, GRCh38 positions | public S3 release | LD pruning (EUR, 503 samples), allele-frequency check (EUR/EAS) |
| Aragam 2022 CAD | GWAS Catalog GCST90132314 | coronary replication |
| Xue 2018 type 2 diabetes | GWAS Catalog GCST006867 (harmonised file, 233 MB) | diabetes replication, reverse MR |
| Confounder GWAS (SBP, DBP, BMI, eGFR, HbA1c, lipids) | MVP, in `exposure_rows/`, `mediator_rows/` | pleiotropy pruning, MVMR |

## Order of steps
1. Instruments: p<5e-8 variants per electrolyte, 500 kb distance clumping, then LD pruning
   (`gt.py`, `ldcheck.py`; r2<0.001 within 10 Mb). Outputs `*_iv_ld.tsv`.
2. Outcome rows at instrument positions: `fetch_out.py` (FinnGen, `out_list_all.txt`, `out_meta.tsv`),
   `fetch_gc.py` (GWAS Catalog tabix; the Xue file has no tabix index, so rows were extracted by a
   sequential scan after download).
3. Atlas: `atlas4.py` (IVW with multiplicative random effects, weighted median, MR-Egger, pleiotropy
   pruning, MVMR, Steiger filtering; confounder sets per outcome, with the outcome-defining trait
   never used as a confounder). Output `atlas216st.json`, `atlas216_table.txt`.
4. Power: `power.txt` (minimum detectable OR at 80% power from realised SEs).
5. Follow-ups: `chd.py` (Aragam), `coloc.py`/`coloc2.py` (approximate Bayes factor colocalization),
   T2D analyses (`t2d_*.txt`, `b24.py`, `b1.py`), East Asian transfer (`eas.py`).
6. Figures: `manuscript/figs.py`, `manuscript/figs2.py`. Tables: `manuscript/tables/`.

## Known caveats
- Two diabetes pipelines exist: the atlas batch (146 instruments) and a dedicated analysis (147);
  Steiger-filtered FinnGen estimates are 0.832 (atlas) and 0.828 (dedicated). The text uses the atlas
  value and labels the dedicated one. See `numbers_check.md`.
- The Steiger test for the reverse (T2D to chloride) analysis uses an assumed effective sample size.
- `numbers_check.md` records which manuscript numbers were checked against result files and which were not.
- STROBE-MR checklist: not yet prepared.
