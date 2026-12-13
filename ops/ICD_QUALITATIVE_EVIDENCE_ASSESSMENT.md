# Qualitative evidence assessment policy

## Decision principle

No fixed paper count, summed merit score or publication-count stopping criterion.
The engine routes all saved records by their declared research use and missing
evidence. It is a deterministic first-pass qualitative *criteria application*
to existing abstract cues and curated source records, not an LLM review of the
abstract/full text. A screening-only route means suitable for inventory and
background cues only; it does not certify scientific adequacy. Broad query links,
method co-occurrence, sample-size mentions and direction terms are not evidence
of a confirmed phenotype, effect or shared mechanism.

## Purpose-specific assessment

- Direct prior work: phenotype, population/design, assay/specimen, effect and
  uncertainty, study overlap.
- Donor methods: reproducible method, scope and transfer applicability.
- Subtypes: definition, population and specimen, independent validation.
- Mechanisms: disease-specific result, direction, tissue/cell, human vs model,
  perturbation versus association, uncertainty.
- Negative or mixed directions: verify claim-specific result, population,
  precision and power; no automatic contradiction claim.
- Dataset references: access, labels, assay and cohort independence.
- Review/guideline and case evidence: source scope, evidence limitations and
  duplicate-study handling.
- Protocol-only and publication integrity: planned results never count as
  observed; retraction/concern notices enter an integrity hold.

Multiple reasons can apply to the same paper-code pair. One mutually exclusive
primary action per PMID is an operational scheduling label, not a score.
No cap on full-text review candidates. Missing abstracts and unresolved scope
have explicit routes; lack of source access is not evidence of absence.
Special ICD categories require separate questions rather than disease mechanism
equivalence.

## Recorded appraisal schema and reopening

The registry research/icd/qualitative_evidence_appraisals.json is intentionally
empty initially. A source reviewer must record pmid, code, the current
assessment_identity_sha256, review_level (selected_sections or
full_text_and_relevant_supplements), reviewer_rationale, and domain_findings.
Each finding records status (supported_for_declared_use, not_applicable,
unresolved, contradicted, access_blocked), an HTTPS source_url, specific locator
(section/table/figure/supplement) and rationale. Require affirmative phenotype
scope and all required domains resolved before marking that declared use
appraised. Selected-section review never certifies full-text appraisal.
Traceable records are reviewer attestations, not independent verification of
the source content. Actual independent validation is a separate research gate.
New/changed papers, source reviews, candidate references or feasibility context
change the fingerprint and reopen previous appraisals. Conflicting findings and
blocked access remain open. Do not manufacture findings or full-text review.

## Artifacts

- paper_assessments.jsonl: every unique PMID, primary action, scope-specific routes.
- scope_assessments.jsonl: all paper-code links with purpose, source hashes,
  reasoned evidence requirements and recorded appraisal.
- qualitative_review_queue.jsonl: actionable evidence tasks, without a fixed quota.
- category_knowledge_assessments.json: all ICD categories and eight qualitative
  knowledge domains, with evidence status; not a count-based completeness score.
- candidate_evidence_assessments.json: every current candidate and open source
  requirements; novelty and readiness remain unvalidated.
- summary.json: operational counts for monitoring only; overlapping reason
  counts are not additive. No new PubMed calls or source collection changes.

Source retrieval and reading must respect authorized access and publication
rights. Do not treat abstract extraction as full-text review.
