# ICD Level 1 breadth-first learning and exit criteria

Goal: discover unresolved scientific questions across the entire disease scope, not complete a fixed number of papers or hypotheses. Allocate approximately 60% to breadth of learning, 25% to promising gap appraisal, 10% to actual validation, and 5% to operational maintenance. These are planning priorities, not measured resource use.

For each explicitly scoped disease or phenotype record these eight dimensions:
1. Pathogenesis: key causes, molecular evidence and uncertainty.
2. Molecular subtype: documented genetic, molecular, clinical or tissue-state axes; no invented classifier.
3. Academic knowledge: established findings, methods, conflicting evidence and limitations.
4. Clinical origin: dated antecedent evidence and historical care; distinguish publication from private sponsor reasoning.
5. Clinical outcomes and competition: actual results, current registry/sponsor/asset context, outcome hierarchy, safety, ongoing and competing research.
6. Cross-disease comparison: comparable mechanisms and reasons transfer may fail.
7. Research gap: specific unresolved phenomenon; no forced hypothesis if evidence is insufficient or already addressed.
8. Preliminary novelty: overlap, counterevidence, and required additional source checks.

Statuses are scoped_review, followup_required, not_applicable_with_reason, source_candidate_only, source_missing_or_unmapped, prior_review_requires_exit_record, or inherited_scoped_review. Scoped review is not full scientific adequacy. Record the reason and next evidence action, then advance to the next disease: level2_conditional, move_on_existing_overlap, move_on_missing_specific_gap, or move_on_missing_evidence. A Level 1 exit is a routing decision, never a claim that the parent ICD category or science is complete. Preserve future reassessment as evidence changes. A narrow disease inside a parent code does not complete other phenotypes. Clinical trial absence or unavailable data is not evidence of no research gap. Do not wait for Level 2 or Level 3 to finish before progressing through Level 1. The 101 legacy questions remain one historical input, not a quota.

The full-scope routing snapshot combines the latest locally verified digest with a separately identified earlier clinical atlas; preserve their hashes and run IDs. Candidate source availability and actual qualitative source review are distinct. Previously reviewed mechanism-first dossiers can receive inherited exit records with canonical source-content hashes, specific scope, and original question IDs. These are routing decisions only, never counted as fresh source appraisal or new questions. Cumulative batches retain all prior scoped records; duplicate parent-code reviews require explicit supersession rather than silent replacement. Legacy question reviews are surfaced for reuse, not retroactively approved. Special categories are preserved separately and not counted as disease mechanism reviews. When source or context changes, revisit rather than silently re-use a stale completion flag.
