# Candidate paper screening (not curated claims)
Run: python -m gene_evidence.triage --snapshot results/pilot-main --out results/evidence-pilot

Retrieve Europe PMC abstract metadata for selected PMIDs. Persist only token flags, exact symbol presence, publication types, provenance and abstract hash, not abstracts themselves.
Priorities are document-level heuristic co-occurrence and never assert which gene was perturbed, which direction changed, organism, tissue, disease, causality, or supporting passage. False positives and missed aliases are expected. Manual review must inspect article text and fill gene_kb/claims.tsv with context and supporting passage locator. No abstract/full-text redistribution.
Future: run independently on each v2 shard and use deduplicated metadata cache, add explicit disease/tissue ontology and Ensembl alias match, reviewed claim validation and benchmark against manual labels.
