# Version-verified PMC Cloud source acquisition

Source: NIH NLM NCBI PubMed Central (PMC) Article Datasets - Full-Text Biomedical and Life Sciences Journal Articles on AWS, accessed 2026-12-13, https://registry.opendata.aws/ncbi-pmc/ . Documentation: https://pmc-oa-opendata.s3.amazonaws.com/README.txt .

The Europe PMC REST lookup hold was reviewed against exact saved checkpoint and failed PMID batch hashes. A bounded ten-ID request succeeded, followed by ten more lookups and a second timeout. The current REST hold remains active; no automatic live retry. The separate PMC Cloud acquisition stage accepts only already identified Open Access PMID/PMCID candidates, not unresolved lookups. It does not bypass a publisher restriction or source limit.

Validate cloud version, PMID, PMCID, DOI, OA subset, retraction status, metadata license and XML MD5. JATS pmc or pmcid must agree, including version if present. Only CC BY, CC BY-SA and CC0 with matching explicit XML license links are retained. Noncommercial, no-derivatives, missing links and identity disputes remain held. Network errors stop retrieval; article-specific verification failures are not automatically retried. Preserve the first failed article diagnostic.

TH result: 30 metadata records, 17 OA candidates reviewed, one CC BY 4.0 XML (PMID 33502483, PMC7841460.1, 100921 bytes) retained in the local licensed-xml cache, 15 license reviews, one unresolved verification. Only receipts are committed. Offline CI reports zero local XML readbacks. Supplement and independent replication remain unverified. Selected ARDS mannose Methods/Results appraisal is not treatment or novelty validation.
