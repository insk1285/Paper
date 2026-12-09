# Gene knowledgebase v1

Pilot: 50 human genes. Seed tags are discovery categories, not validated mechanisms.
Gene IDs are resolved by exact symbol and organism; no alias-only or cross-species match.
GO qualifiers including NOT and evidence codes are preserved, not converted into positive claims.
All retrieved NCBI Gene-PubMed links and PMID GO references are candidate links.
Europe PMC metadata is capped at 10 papers per gene, prioritizing GO references and descending PMID as a deterministic proxy, not a scientific ranking. Bibliographic coverage is not exhaustive.

## Local usage
```bash
python -m unittest discover -s tests -v
python -m gene_kb.collect collect --out results/pilot
python -m gene_kb.collect verify results/pilot
python -m gene_kb.interpret --deg deg.tsv --snapshot results/pilot --taxid 9606 --out tagged.tsv
```
Input DEG TSV requires symbol, log2FoldChange, padj. Direction depends on the declared experimental contrast; no pathway activation or causal claims inferred. Missing p-values remain not_evaluable.

## Omics integration contract
Paper is upstream; Omics consumes versioned immutable snapshots locally and retains the input contrast and sample context. No cross-repo writes or secrets required for the local interface. Do not upload confidential DEG files to this public repository.
Manifest schema_version 1.0.0 and SHA-256 hashes protect the three JSONL files. Stable join key: taxid + NCBI Gene ID. PMID is the paper key, taxid + gene_id + PMID is the edge key. The interpreter currently accepts exact symbols; Ensembl and alias mapping are follow-up. Candidate PMIDs are never equivalent to supported claims. Unknown schema or bad hash must fail closed.
Actions run offline tests on PR; main/dispatch runs four shards, max two at once, then validates and merges. Artifacts expire in 30 days: permanent release publication with source commit, manifest and version is a separate follow-up, required before production Omics integration.
Sources: https://mygene.info/ ; https://www.ncbi.nlm.nih.gov/books/NBK25499/ ; https://europepmc.org/RestfulWebService
Record database retrieval times; review source terms before redistributing annotations at genome scale.

## Curated evidence
Use claims.tsv as a human-reviewed claim template. Do not auto-populate a direction or mechanism from a citation link. Include species, tissue, cell type, condition, contrast, experimental method, evidence level, supporting passage locator, reviewer and date. Disease/ICD, tissue/cell specificity, enrichment with a valid background, and species catalogs are future modules.
