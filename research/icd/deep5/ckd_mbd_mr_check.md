# CKD mineral, electrolyte and protein markers: prior MR work and public GWAS data (2026-12-16)

Why: in the 2016-2026 deep5 run (a2f4699), the Won-style G1 screen ("many observational studies, almost no MR") ranked these
CKD exposures highest, with PubMed-wide MR counts of 0-2 against 560-1,230 cohort papers: parathyroid hormone (PTH),
serum albumin, potassium, secondary hyperparathyroidism, BNP; FGF23 looked empty only because of a query mismatch.

Method:
1. PubMed free text, all years: exposure terms AND ("mendelian randomization" OR "genetically predicted/proxied") AND kidney
   terms (kidney, renal, CKD, eGFR, glomerular filtration, albuminuria, ESKD/ESRD, dialysis). Every title read by hand.
2. GWAS Catalog REST v2 (fetched 2026-12-16): studies per trait, largest sample, summary statistics (SS) flag, and
   discovery ancestry; "pure East Asian" means every discovery sample is East Asian.

## 1. Prior MR work (exposure -> kidney outcome, or the reverse)

| Exposure | MR x kidney hits | Already done | Not found |
|---|---:|---|---|
| PTH | 10 | Ca/P/25OHD -> kidney function (Front Endocrinol 2024, PMID 39403589); Ca and its regulatory hormones (incl. PTH) -> blood pressure (JCEM 2022, 36062972); kidney function -> biochemical markers (Commun Biol 2022, 35856088) | **PTH -> eGFR, CKD, kidney failure, or CVD in CKD**: no dedicated MR |
| FGF23 | 18 | FGF23 -> CVD, risk factors, **kidney function**, longevity (Front Genet 2021, 34367258); -> heart failure (CJASN 2022, 35902130); -> CVD null (CJASN 2023) | little left |
| Potassium (serum) | 10 | urinary K -> CVD (Hypertension 2020, 32008434); thiazide proxies -> stones | **serum potassium -> eGFR / CKD / kidney failure**: none |
| Serum albumin | 4 | only a low-tier hemodialysis-mortality meta-analysis with MR (J Med Biochem 2026, 42775326) | **serum albumin -> eGFR / CKD / kidney failure**: none |
| Phosphate | 29 | phosphate -> coronary calcification (JAHA 2022); Ca/P/25OHD -> kidney function (2024); micronutrients -> CKD in Koreans (Nutr J 2025, 40514697) | crowded |
| Calcium | 23 | phenome-wide MR (EBioMedicine 2022), kidney function (2024), stones (several) | crowded |
| Magnesium | 9 | Mg -> CKD in Europeans (Eur J Clin Nutr 2022, 35260827) | East Asian only |
| Vitamin D | 42 | many, incl. CKD progression (Kidney Res Clin Pract 2025, 41342154) | crowded |

Reverse direction (kidney function -> markers) is covered broadly by Commun Biol 2022 (35856088).

## 2. Public GWAS data (GWAS Catalog, largest studies)

| Trait | Largest European GWAS | Largest pure East Asian GWAS | Verdict |
|---|---|---|---|
| Serum albumin | 599,249 (SS, PMID 42162431) | Taiwan Biobank 213,154 (SS, 38116116); BBJ 120,539 (SS, 34594039); Japan 251,000 (36777999); Korea 153,950 (40436827) | strong both ancestries |
| Potassium (serum) | 421,506 (SS, 39024449) | BBJ 132,938 (Kanai 2018, 29403010; catalog shows no SS file, BBJ JENGER hosts it); Korea 9,372 | good; East Asian file to confirm |
| PTH | Olink pQTL 47,745 (SS, 39789286); 46,327 (no SS, 37794183) | none | Europe only, weak-moderate |
| FGF23 | 21,758 (SS, 33067605); 14,735 (SS) | none | Europe only, already used |
| NT-proBNP | Olink 70,313 (no SS in catalog) | none | weak |
| eGFR (outcome) | 1.2 M trans-ancestry incl. 168,300 East Asian (SS, 35710981); 1.0 M European (SS) | CKDGen East Asian 165,726 (31152163); BBJ eGFR x age/sex 144,629 (SS) | strong |
| CKD (outcome) | 757,070 + 146,782 East Asian (SS, 38233393) | Taiwan PheCode CKD stages (no SS); BBJ chronic renal failure 2,117 cases (SS) | East Asian case counts small |
| eGFR decline | catalog: none with SS | none | gap in outcome data |

Sample overlap: UK Biobank sits in most European exposure GWAS and in CKDGen, so European two-sample MR needs non-UKB
exposure data or overlap-robust methods. An East Asian design can avoid overlap: Taiwan Biobank exposure (albumin) ->
BBJ / CKDGen East Asian eGFR outcome.
Instrument strength (F) could not be computed without downloading the summary statistics. Albumin and eGFR have hundreds of
loci; serum potassium has fewer, and several loci sit in kidney genes, a pleiotropy risk to handle with
colocalization and exclusion of kidney-function loci.

## 3. Verdict

1. **Serum albumin -> kidney function / CKD (bidirectional), European + East Asian**: real gap (no MR found), strong public
   instruments in both ancestries including Korea, and a cross-ancestry design that fits Prof. Won's templates (G1 + G2).
   Main risk: albuminuria and liver synthesis; handle with bidirectional MR, multivariable MR with albuminuria and liver
   markers, and colocalization.
2. **Serum potassium -> kidney function / CKD / CVD**: real gap, data in both ancestries (East Asian file to confirm);
   pleiotropy through kidney genes is the main risk.
3. **PTH -> kidney function / CKD / CVD**: real gap but Europe-only, moderate instruments (pQTL 47 k). Could be one arm of
   a "CKD-mineral axis" MR atlas (PTH, FGF23, Ca, P, 25OHD, Mg x eGFR, CKD, CAD, HF, mortality) in the
   one-exposure-set-by-many-outcomes style.
4. **FGF23, phosphate, calcium, vitamin D, magnesium**: already covered; drop as standalone projects.
5. Candidate A (kidney function -> CAD) remains covered by 30-40 MR papers; drop or fold into item 3.

Not yet done: downloading summary statistics to compute F statistics, checking BBJ potassium file access, and a full-text
read of the closest prior papers (39403589, 35856088, 34367258).
