# ICD Research Intelligence: index

Map of the ICD part of this repository. It changes no code, plan or data; it only says where things are and what state they are in (checked 2026-12-13 against `main` at ff6881b).

## What it is

A literature and clinical-evidence engine that looks for unresolved research questions across every WHO ICD-10 2019 three-character category. It does not use patient data or diagnosis-code definitions for a cohort.

- Inventory: WHO ICD-10 2019 ClaML, SHA-256 `344c571a…`, parsed by `src/icd_literature_screen.py` (`migration/evidence/*/full-icd-manifest/manifest.json`).
- 2,090 categories, 22 chapters, 263 blocks; 1,298 in disease chapters I–XVII and 792 in chapters XVIII–XXII ("special" tracks) as flagged in the manifest (scope v1). Codes, chapter ranges and labels were checked: no duplicate or malformed code, and every code and label used in `research/icd/**` matches the inventory.
- 38 of the 2,090 are labelled "Emergency use of Uxx" (U07, U13–U49). U07 holds COVID-19; the other 37 are empty. See Scope v2.
- Slot arithmetic used across docs: 2,090 × 20 method slots = 41,800; × 16 mechanisms = 33,440; × 12 questions = 25,080; × 8 technologies = 16,720; 792 × 3 special questions = 2,376.
- Tests: `PYTHONPATH=src python -m unittest discover -s tests` (287 tests). `migration/legacy-tests` is archived and is not run.

## Stages

Workflow → scripts it runs → related ops docs. Grouping of docs is by topic.

1. **Inventory and archived baseline** (2026-12-09 import from the earlier repository)
   - `icd-offline-review.yml` → `icd_archived_review`; `icd-archived-batch.yml` → `icd_baseline_audit`; `icd-recovery-plan.yml` → `icd_baseline_followup`; `icd-evidence-guard.yml` → `icd_evidence_guard`
   - Docs: `ICD_RESEARCH_INTELLIGENCE.md`, `ICD_MATCHED_GAP.md`, `ops/ICD_CI_SCOPE.md`, `ops/ICD_RESUME_CUTOVER.md`, `ops/icd_legacy_cutover.json`, `migration/README.md`
2. **Scope and mapping review** (offline, no PubMed calls)
   - `icd-mapping-expansion.yml` → `icd_mapping_expansion`; `icd-official-scope-review.yml` → `icd_official_scope_review`; `icd-offline-workbench.yml` → `icd_full_scope`, `icd_offline_batch`
   - Docs: `ops/ICD_MAPPING_EXPANSION.md`, `ops/ICD_OFFICIAL_SCOPE_REVIEW.md`, `ops/ICD_OFFLINE_WORKBENCH.md`, `ops/ICD_SCOPE_REPAIR_MECHANISM.md`, `ops/ICD_ZERO_COUNT_EVIDENCE.md` (v1, superseded by v2 and v3)
3. **Scheduled PubMed collection** (the only live collection; serialized)
   - `icd-checkpoint-collection.yml` → `icd_collection_batch`, `icd_checkpoint_collect`, `icd_staged_expansion`, `icd_paper_corpus` and the collection stages they call
   - Docs: `ops/ICD_CHECKPOINT_RUNBOOK.md`, `ops/ICD_CONTINUOUS_COLLECTION.md`, `ops/ICD_STAGED_EXPANSION.md`, `ops/ICD_PAPER_CORPUS.md`, `ops/ICD_UNIFIED_PAPER_CORPUS.md`, `ops/ICD_BROAD_SCOPE_BACKFILL.md`, `ops/ICD_CANDIDATE_PRIORITY.md`, `ops/ICD_SERIAL_LITERAL_EXTENSION.md`, `ops/ICD_SERIAL_COVERAGE_EXTENSION.md`, `ops/ICD_SUBTYPE_SERIAL_DISCOVERY.md`, `ops/ICD_WHOLE_SCOPE_SERIAL_DISCOVERY.md`, `ops/ICD_REPAIR_DISCOVERY_COLLECTION.md`, `ops/ICD_EFETCH_IDENTITY_REVIEW.md`, `ops/ICD_SOURCE_GATE_CANDIDATE_REVIEW.md`, `ops/ICD_ZERO_COUNT_EVIDENCE_V2.md`, `ops/ICD_ZERO_COUNT_EVIDENCE_V3.md`
4. **Offline readouts and atlases**
   - `icd-evidence-readout.yml`; `icd-live-precision-gap.yml` → `icd_precision_gap_live`; `icd-atlas-preflight.yml` → `icd_atlas_preflight`, `icd_atlas_collection`; `icd-whole-scope-atlas.yml` → `icd_whole_scope_atlas`; `icd-biological-review.yml` → `icd_biological_review`, `icd_mesh_full_review`
   - Docs: `ops/ICD_EVIDENCE_READOUT.md`, `ops/ICD_LIVE_PRECISION_GAP.md`, `ops/ICD_ENTIRE_SCOPE_ATLAS.md`, `ops/ICD_BIOLOGICAL_REVIEW.md`, `ops/ICD_LEARNING_GROWTH.md`, `ops/ICD_MOLECULAR_SUBTYPE_EVIDENCE.md`, `ops/ICD_SUBTYPE_REFERENCE_EXPANSION.md`, `ops/ICD_SCOPE_AND_DATASET_FEASIBILITY.md`, `ops/ICD_SCOPE_AND_SUBTYPE_STUDY_REVIEW.md`, `ops/ICD_RESEARCH_TRANSFER_DOSSIERS.md`
5. **Paper digest and qualitative appraisal**
   - `icd-paper-digest.yml` → `icd_paper_digest`, `icd_deep_digest`, `icd_qualitative_assessment`, `icd_source_access`, `icd_pmc_cloud_acquisition`, `icd_candidate_feasibility_review`; `icd-other-linked-priority-abstracts.yml` → `icd_other_linked_learning_inventory`; `icd-geo-matrix-pilot.yml` → `icd_geo_matrix_pilot`
   - Docs: `ops/ICD_QUALITATIVE_EVIDENCE_ASSESSMENT.md`, `ops/ICD_FULL_TEXT_SOURCE_ACCESS.md`, `ops/ICD_PMC_CLOUD_ACQUISITION.md`, `ops/ICD_PUBLIC_EXPRESSION_PILOT.md`, `ops/ICD_SOURCE_OBSERVATION_REUSE.md`, `ops/ICD_LEVEL1_LEARNING_EXIT_CRITERIA.md`
6. **Clinical development pipeline** (Open Targets 26.09, ClinicalTrials.gov)
   - `icd-clinical-pipeline.yml`, `icd-clinical-evidence-adjudication.yml`, `icd-clinical-chronology.yml`, `icd-clinical-direct-source-review.yml`, `icd-clinical-literature-join.yml`, `icd-clinical-mechanism-landscape.yml`, `icd-development-evidence-reassessment.yml`, `icd-origin-comparison.yml` (each runs the script of the same name; `icd-clinical-chronology.yml` also runs `icd_clinical_gap_source_review`)
   - Docs: `ops/ICD_CLINICAL_*.md`, `ops/ICD_DEVELOPMENT_EVIDENCE_REASSESSMENT.md`, `ops/ICD_ORIGIN_COMPARISON.md`
7. **Integrated gap review**
   - `icd-cross-disease-gap-review.yml`, `icd-endotype-academic-gap-review.yml`, `icd-integrated-gap-atlas.yml` (with `icd_completed_priority_scope`)
   - Docs: `ops/ICD_RESEARCH_INTELLIGENCE_OBJECTIVE.md`, `ops/ICD_INTEGRATED_RESEARCH_INTELLIGENCE_V2.md`, `ops/ICD_CROSS_DISEASE_GAP_REVIEW.md`, `ops/ICD_ENDOTYPE_ACADEMIC_GAP_REVIEW.md`
   - Reviewed outputs: `research/icd/*.json`, receipts in `research/icd/evidence/`

Scripts run by no workflow: `icd_level1_learning_routes`, `icd_gse135893_composition`, `icd_gse272200_descriptive` (tested, run by hand); `icd_abstract_review`, `icd_literature_evidence`, `icd_mesh_candidates`, `icd_precision_screen`, `icd_question_counts`, `icd_research_triage`, `icd_triage_queue` (imported by other stages); `icd_literature_screen`, `icd_analysis_plan`, `icd_cohort_validation`, `icd_epmc_screen`, `icd_evidence_integration`, `icd_matched_gap`, `icd_ontology_crosswalk` (used only by the archived workflows in `migration/legacy-workflows`).

## Scope v2 (2026-12-13)

`src/icd_scope.py` holds the corrected review scope. It reads the pinned WHO manifest without changing it.

| | Scope v1 (manifest flags) | Scope v2 |
|---|---|---|
| Categories in inventory | 2,090 | 2,090 |
| Empty placeholders (U13–U49) | counted | 37, outside every denominator |
| Active categories | 2,090 | 2,053 |
| Disease track | 1,298 | 1,302 (adds U04, U07, U09, U10) |
| Special tracks | 792 | 751 |
| Question / technology slots in the workbench | 25,080 / 16,720 | 24,636 / 16,424 |

- **COVID-19:** U07 is labelled "Emergency use of U07" but holds COVID-19 (U07.1, U07.2). Scope v2 searches it as "COVID-19". Its literal draft `"COVID-19"[tiab]` is held for review like every other draft; no PubMed request was made.
- **Chapter XXII diseases:** SARS (U04), COVID-19 (U07), post COVID-19 condition (U09) and MIS-C (U10) are in the disease track.
- **Myositis:** reviewed idiopathic inflammatory myopathy records now carry `icd_scope_correction` with assigned codes M33 and G72.4. M60 stays the record key because the M60 search linked those papers and the review identities depend on it. Files: `research/icd/question_level_evidence_review_batch09.json`, `priority_candidate_feasibility_reviews.json`, `qualitative_evidence_appraisals.json`, `curated_digest_source_reviews.json` (target code M33).

Stages on scope v2: `icd-mapping-expansion.yml` (mapping packets), `icd-offline-workbench.yml` (profile and all-code registry).

Stages still on scope v1, unchanged on purpose: the scheduled collection (`icd-checkpoint-collection.yml`) and every readout, atlas and plan it freezes by digest (`icd_evidence_readout`, `icd_atlas_collection`, `icd_subtype_collection`, `icd_literal_collection`, `icd_repair_collection`, `icd_staged_expansion`, `icd_paper_corpus`), the biological review (41,800 method slots), the clinical pipeline, and the Level 1 learning routes (1,298 disease routes). Changing them would change frozen plan digests and stop the live collection, so COVID-19 is searched only once a new collection tranche includes the scope v2 drafts. The M60 papers also still count toward M60 evidence in the paper digest until the digest's exclusion list is updated against a new pinned run.

## Open decisions

1. **Labels with parentheses or brackets never had a clean baseline.** `title_query` strips them, so I10 "Essential (primary) hypertension" and U04 "Severe acute respiratory syndrome [SARS]" became phrases PubMed does not contain; all 11 parenthesised labels and 21 of 41 bracketed labels returned warnings. These are held, not counted as zero.
2. **Open PR #2** ("Run one-time ICD migration import", 2026-12-09) looks superseded by the completed import in `migration/`.
3. **New collection tranche for scope v2:** needed before COVID-19 and the other three moved codes get PubMed counts.
