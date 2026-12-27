# Expansion analysis: multiple-testing and signal rules (fixed before any results were viewed)

Written 2026-12-27, after fetching about 11 of 519 wave-1 endpoints (BMI_IRN, HEIGHT_IRN and similar) and before running any MR on them. Fetching only reads outcome rows; no estimate has been seen.

## Scope
- Wave 1: FinnGen R12 endpoints with at least 5,000 cases, excluding the 54 atlas endpoints, quantitative and drug endpoints, and EXALLC/EXMORE duplicates (`expansion_wave1_endpoints.tsv`, 519 endpoints). Wave 2: 1,000 to 4,999 cases, same exclusions.
- Exposures: the same LD-pruned MVP instruments (Na, K, Cl, HCO3), same filters and outcome-specific confounder-exclusion rule (SKIP sets) as the atlas; same pipeline code (`atlas4.py`).
- The 54 original endpoints are re-computed first and must reproduce `atlas216st.json` (IVW beta and p agree to 3 significant figures) before any new endpoint is analysed.

## Multiple testing (three reported thresholds, all alpha = 0.05)
1. **Strict:** Bonferroni over every tested pair, N_endpoints x 4.
2. **Primary (effective number):** endpoints overlap in participants and are nested, so the number of independent tests is estimated per electrolyte as M_eff from the eigenvalues of the endpoint-by-endpoint correlation matrix of per-instrument outcome z-scores (Li and Ji method, using the 4 electrolytes' pooled instrument set), and the threshold is 0.05 / (M_eff x 4). Endpoints are also grouped by hierarchical clustering at |r| >= 0.5 of the same z-score matrix; a cluster counts as one signal.
3. **Atlas-comparable:** nominal p < 0.05 shown only for descriptive counts, never as a finding.

## What counts as a signal
A pair is called a signal only if all hold: IVW p below the primary threshold; weighted median same direction with p < 0.05; Steiger-filtered IVW same direction with p < 0.05; leave-one-out and pleiotropy-pruned estimates same direction. Signals then receive the manuscript's follow-ups: confounder-excluded IVW, MVMR, reverse MR (outcome to electrolyte where an instrument set exists), colocalisation at the top loci, and replication in a non-overlapping cohort where one is available. Pairs passing only the strict threshold are labelled strict-pass.

## Reporting commitments
- The number of endpoints, pairs, M_eff, clusters and thresholds are reported whatever the outcome.
- Power: minimum detectable OR from realised SE for every pair, and the number of pairs with MDE OR <= 1.25, as in the atlas.
- Any threshold change after seeing results is listed as a deviation.
- Wave 1 and wave 2 are reported separately as well as pooled; the manuscript stays on the 54-endpoint atlas unless Kim decides otherwise.
