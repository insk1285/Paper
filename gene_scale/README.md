# Scale v2 / Omics interface
500 and 2000 are nested deterministic coverage samples, not disease-ranked gene panels.
HGNC approved protein-coding genes with unambiguous NCBI Gene IDs are selected; pilot 50 first.
HGNC ID, approved symbol, Entrez ID and Ensembl crosswalk are preserved. Pilot legacy symbols are resolved only by unique official HGNC previous-symbol mapping (e.g. DDX58 to RIGI); the input symbol is retained. The HGNC catalog is authoritative for identity; any MyGene mismatch or missing hit is explicitly counted and excluded from annotation. HGNC gene groups are not biological pathway claims.
Sources: HGNC complete set and NCBI gene2pubmed bulk dump. Source file SHA-256, last-modified and retrieval times are recorded. Full raw files are temporary, not uploaded.
NCBI candidate edges are separated from bibliographic records and GO evidence. Five metadata candidates per gene are prioritized by GO experimental annotations, then other evidence and descending PMID as a deterministic tie-breaker. GO NOT is explicitly negative; annotation evidence does not establish disease-specific expression or causality. Review queue is not curated claims.
Workflow: main push launches 500, manual dispatch allows 2000 (40 shards). Four collectors in parallel; no ELink requests in this scale pipeline. All shards verified, global unique PMID counts calculated on disk in SQLite. v2 bundle keeps shard files rather than a large in-memory union. No separate write to Omics.
Local Omics interface:
```
python -m gene_scale.scale verify bundle
python -m gene_scale.omics --bundle bundle --deg deg.tsv --out annotated.tsv --taxid 9606
```
The versioned bundle uses SHA-256 per file. Full bundle artifact retention is 90 days; long-term publication/backup requires review of all source redistribution terms and an explicit destination. Do not commit raw customer data, abstracts or full-text papers to public GitHub.
Next: persistent private snapshot storage; ontology mapping and reviewed claims; evidence retrieval with independent cohorts and disease context; alias/Ensembl input and additional taxa.
