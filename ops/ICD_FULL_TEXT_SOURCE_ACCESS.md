# Full-text source access and appraisal

Qualitative review criteria, not a fixed number of papers, determine the inventory.
Each current full-text or source-access task is mapped to its PMID and exact
paper-code assessment identity. Priority is an operational order based on the
declared use, not scientific merit or an exclusion threshold.

Europe PMC's official articles REST API is used for PMID/PMCID access metadata.
Provider Open Access flags and PMC presence do not establish unrestricted rights.
A full-text XML receipt requires exact PMID/PMCID/DOI and an explicit permitted
license. No restricted articles, raw publisher content, or full-text appraisal
claims are included in the automated Digest. The XML validator is tested with
synthetic fixtures only; actual XML acquisition has not yet been verified.

On TH, ten MED records returned successfully in a pilot. The raw JSON response
was not saved, so these are explicitly operator tool-output readbacks with no
response hash and no automatic XML fetch permission. The subsequent 80-ID
request timed out without any records; the source hold is retained, including
all attempted IDs. A transport batch size of ten reflects the successful pilot,
not a scientific selection quota. Live mode refuses to retry a checkpoint
with a source hold; review provider behavior and authorize a documented resume
first. CI always runs the offline mode, without contacting Europe PMC or PubMed.
No missing lookup is treated as absent full text.

The latest source 49095732789 has 9739 unique access-review PMIDs and 10031
scope tasks. Pilot metadata identifies five OA XML candidates requiring license
verification, four PMC-readable records requiring rights review and one
publisher/library access review. 9729 remain unqueried. No articles have been
downloaded in this batch. Two additional selected-section source appraisals
record 19 domain findings, seven documented for limited use and twelve open.
The OH paper reports ROC-AUC rather than classification accuracy; the ARDS
paper has discrepant reported case counts and incomplete measured-lipid
confirmation. Supplements, exact denominators, and independent validation
remain open. All full-text review and novelty gates remain unvalidated.
