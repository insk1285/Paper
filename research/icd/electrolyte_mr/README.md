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
redoing with a reference panel before any of this is reported.
