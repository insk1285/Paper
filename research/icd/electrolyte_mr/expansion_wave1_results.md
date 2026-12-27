# Expansion wave 1: electrolytes vs 519 further FinnGen R12 endpoints (supplementary, not in the manuscript)

Rules were fixed before the MR was run (`expansion_prespec.md`). Code: `expansion_fetch.py`, `atlas_exp.py`, `expansion_meff.py`. All pairs: `expansion_wave1_all_pairs.csv`; raw: `expansion_wave1.json`.

## What was run
- 519 endpoints with at least 5,000 cases (not in the 54-endpoint atlas; quantitative, drug and EXALLC/EXMORE endpoints excluded) x 4 electrolytes = 2,076 pairs, same instruments, filters, Steiger, median, confounder-excluded and MVMR steps as the atlas.
- Check: re-running the same code on the original 54 endpoints reproduced all 216 atlas rows exactly (IVW, SE, p, Steiger, MVMR; 0 mismatches).
- Outcome-specific confounder exclusion for new endpoints was assigned by name (kidney/renal/nephr/glomerul: eGFR not adjusted; hypertension/pre-eclampsia: SBP/DBP; diabetes: HbA1c; obesity: BMI). This name rule is crude and was not checked endpoint by endpoint.

## Multiple testing (pooled 573 endpoints, 2,292 pairs)
- Strict Bonferroni over all pairs: p < 2.2e-5.
- Primary, effective number: M_eff = 318 (Li-Ji on the correlation of per-instrument outcome z-scores), threshold 0.05/(318 x 4) = 3.9e-5; 186 clusters at |r| >= 0.5 (threshold 6.7e-5 if one counted clusters).
- Nominal p < 0.05: 294 of 2,076 wave-1 pairs (14%, 5% expected by chance). The excess reflects heterogeneous, pleiotropic instruments and correlated endpoints and should not be read as 294 findings. It is highest in pregnancy (27/152) and musculoskeletal (28/256).

## Power
Wave 1 median MDE OR (80% power) 1.17; 1,842 of 2,076 pairs have MDE <= 1.25 and 200 have MDE <= 1.10. (Atlas 54: median 1.19, 162/216.)

## Pairs passing the primary threshold (8 of 2,292)
| Endpoint | Exp. | Cases | OR (IVW) | p | median p | Steiger p | confounder-excl. p | MVMR p | cluster |
|---|---|---|---|---|---|---|---|---|---|
| I9_HYPTENS (atlas) | K | 154,630 | 0.690 | 9.9e-7 | 7.2e-8 | 9.5e-6 | 5.7e-9 | 1.0e-8 | 6 |
| I9_HYPTENSESS | K | 132,515 | 0.698 | 1.7e-6 | 2.2e-4 | 1.7e-5 | 6.6e-9 | 1.4e-8 | 6 |
| I9_HYPTENSHD | K | 11,728 | 0.618 | 1.4e-5 | 9.3e-3 | 1.4e-5 | 8.5e-7 | 1.3e-6 | 6 |
| GEST_DIABETES | Cl | 18,581 | 0.689 | 5.5e-6 | 3.8e-3 | 3.8e-5 | 3.4e-3 | 4.3e-4 | 49 |
| O15_PREG_OTHER_MAT_DISORD | Cl | 44,158 | 0.801 | 6.1e-6 | 6.5e-3 | 8.7e-6 | 1.2e-2 | 1.1e-2 | 49 |
| T2D_WIDE | Cl | 55,418 | 0.624 | 2.1e-5 | 9.9e-3 | 1.5e-3 | 6.8e-3 | 1.8e-4 | 49 |
| T2D (atlas) | Cl | 82,878 | 0.640 | 2.5e-5 | 6.6e-3 | 5.7e-4 | 1.0e-2 | 3.0e-4 | 49 |
| N14_RENFAIL | K | 19,900 | 1.263 | 3.4e-5 | 0.69 | 3.4e-5 | 8.9e-6 | 1.4e-8 | 138 |

Six of the eight pass the strict all-pairs threshold (all but T2D and N14_RENFAIL).

## Reading
1. **No new independent signal outside the two known families.** Three of the eight are the potassium-blood-pressure positive control (cluster 6, with its hypertension subtypes). Four are in one diabetes-pregnancy cluster led by chloride and type 2 diabetes, which the manuscript already treats as unresolved; gestational diabetes and other maternal disorders are the same biology (and share participants), not independent replication. The last, K and renal failure, has a null weighted median, as in the atlas.
2. **Chloride and gestational diabetes** is new as an endpoint. Its Steiger-filtered p (3.8e-5) is as strong as for T2D, and diabetes loci are the likely driver, so the reverse-causation explanation developed for T2D applies: hyperglycaemia lowers measured chloride. The Steiger filter did not remove the signal, and the weighted median and MVMR agree in direction; it is hypothesis-generating only. Not run: reverse MR for GDM, locus-level drop of the T2D loci, replication in a non-overlapping cohort.
3. **No cluster outside cardiometabolic and pregnancy disease reached the threshold**, across eye, ear, skin, mental, musculoskeletal and digestive chapters, with 1,842 pairs having 80% power for OR <= 1.25.

## Not done / limits
- Follow-ups on the new signals (reverse MR, colocalisation, external replication) were not run; wave 2 (1,000 to 4,999 cases) was not fetched on the coordinator's instruction.
- The exclusion-by-name rule, the M_eff z-score method (zero-filling missing z, 784 positions) and the 0.5 cluster cut are pre-specified conventions, not validated.
- Same outcome biobank (FinnGen) for all pairs, so consistency across related endpoints is not replication.
