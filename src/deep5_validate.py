"""17: check deep5 cross-disease holes against PubMed itself before anyone reads them.

  python src/deep5_validate.py [--years 2016-2025] [--top 15]

For each hole (disease x row x method) it counts, with PubMed esearch over the whole period,
papers matching disease AND row AND a broad PubMed version of the method (MeSH + publication type
+ text words), and the same for the other four diseases. A hole is kept only when PubMed agrees:
this disease's share is at most half the other diseases' pooled share, and at most 30 papers exist.
Most false holes so far came from the keyword method tagger missing papers (e.g. SGLT2
cost-effectiveness, 244 papers), which a direct search exposes.

Writes research/icd/deep5/validated_holes.json. About 10 requests per hole; uses NCBI_API_KEY.
"""
import argparse, json, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import deep5  # noqa: E402

PUBMED_METHOD = {
    "meta_analysis": '(meta-analysis[pt] OR systematic review[pt] OR "meta-analysis"[tiab] OR "systematic review"[tiab])',
    "rct": '(randomized controlled trial[pt] OR (randomi*[tiab] AND trial[tiab]))',
    "cohort": '("Cohort Studies"[mh] OR cohort[tiab] OR prospective[tiab] OR longitudinal[tiab])',
    "case_control": '("Case-Control Studies"[mh] OR "case-control"[tiab] OR "case control"[tiab])',
    "cross_sectional": '("Cross-Sectional Studies"[mh] OR "cross-sectional"[tiab] OR survey[tiab])',
    "gwas": '("Genome-Wide Association Study"[mh] OR "genome-wide association"[tiab] OR GWAS[tiab])',
    "mendelian_randomization": '("Mendelian Randomization Analysis"[mh] OR "mendelian randomi*"[tiab])',
    "transcriptomics": '("Transcriptome"[mh] OR "Gene Expression Profiling"[mh] OR transcriptom*[tiab] OR "RNA-seq"[tiab] OR microarray[tiab])',
    "proteomics": '("Proteomics"[mh] OR proteom*[tiab])',
    "metabolomics": '("Metabolomics"[mh] OR metabolom*[tiab] OR lipidom*[tiab])',
    "single_cell": '("Single-Cell Analysis"[mh] OR "single-cell"[tiab] OR "single cell"[tiab] OR "single-nucleus"[tiab])',
    "spatial": '("spatial transcriptomics"[tiab] OR "spatially resolved"[tiab] OR "Spatial Transcriptomics"[mh])',
    "microbiome": '("Microbiota"[mh] OR microbio*[tiab] OR metagenom*[tiab])',
    "epigenetics": '("DNA Methylation"[mh] OR "Epigenesis, Genetic"[mh] OR methylation[tiab] OR epigenom*[tiab])',
    "multiomics": '("Multiomics"[mh] OR multiomic*[tiab] OR multi-omic*[tiab])',
    "machine_learning": '("Machine Learning"[mh] OR "Artificial Intelligence"[mh] OR "machine learning"[tiab] OR "deep learning"[tiab] OR "artificial intelligence"[tiab])',
    "imaging": '("Diagnostic Imaging"[mh] OR MRI[tiab] OR "magnetic resonance"[tiab] OR "computed tomography"[tiab] OR ultraso*[tiab] OR PET[tiab])',
    "animal_model": '("Disease Models, Animal"[mh] OR (Animals[mh] NOT Humans[mh]))',
    "in_vitro": '("In Vitro Techniques"[mh] OR "Cells, Cultured"[mh] OR "Cell Line"[mh] OR "in vitro"[tiab])',
    "qualitative": '("Qualitative Research"[mh] OR qualitative[tiab] OR "focus group*"[tiab] OR interview*[tiab])',
    "economic": '("Costs and Cost Analysis"[mh] OR "Economics"[sh] OR cost*[tiab] OR economic*[tiab])',
    "digital_health": '("Telemedicine"[mh] OR "Mobile Applications"[mh] OR "Wearable Electronic Devices"[mh] OR telehealth[tiab] OR mHealth[tiab] OR smartphone*[tiab] OR digital[tiab])',
    "pharmacoepi": '("Pharmacoepidemiology"[mh] OR "Drug Utilization"[mh] OR pharmacoepidemiolog*[tiab] OR "real-world"[tiab] OR "target trial"[tiab] OR ((cohort[tiab] OR registry[tiab] OR claims[tiab]) AND (drug*[tiab] OR medication*[tiab] OR users[tiab])))',
    "narrative_review": 'review[pt]',
}


def row_query(key, row, kind):
    if kind == "subheading":
        return "(%s)" % " OR ".join('"%s/%s"[mh]' % (m, row) for m in deep5.DISEASES[key]["mesh"] + deep5.DISEASES[key].get("family", []))
    return '"%s"[mh]' % row


def count(term, y0, y1):
    d = json.loads(deep5.call("esearch.fcgi", {"db": "pubmed", "term": term, "retmode": "json", "retmax": 0,
                                               "datetype": "pdat", "mindate": "%d/01/01" % y0, "maxdate": "%d/12/31" % y1}))
    return int(d["esearchresult"]["count"])


def judge(this_n, this_m, others):
    """this disease's papers with the row (n) and with row AND method (m), vs pooled other diseases."""
    on = sum(n for n, _ in others); om = sum(m for _, m in others)
    if not this_n or not on: return None, False
    mine, theirs = this_m / this_n, om / on
    ratio = mine / theirs if theirs else None
    return (round(ratio, 3) if ratio is not None else None), bool(theirs) and mine <= 0.5 * theirs and this_m <= 30


def validate(y0, y1, top):
    comp = json.loads((deep5.OUT / "compare.json").read_text(encoding="utf-8"))
    out = []
    for kind, field in (("subheading", "holes_subheading_vs_others"), ("context", "holes_context_vs_others")):
        for key, holes in comp[field].items():
            for h in holes[:top]:
                meth = PUBMED_METHOD.get(h["method"])
                if not meth: continue
                res = {}
                for k in deep5.DISEASES:
                    base = "(%s) AND %s" % (deep5.query(k), row_query(k, h["row"], kind))
                    n = count(base, y0, y1)
                    res[k] = (n, count("%s AND %s" % (base, meth), y0, y1) if n else 0)
                ratio, keep = judge(*res[key], [v for k, v in res.items() if k != key])
                out.append({"disease": key, "kind": kind, "row": h["row"], "method": h["method"],
                            "tagger": {"observed": h["observed"], "expected": h["expected"]},
                            "pubmed": {k: {"row": n, "row_and_method": m} for k, (n, m) in res.items()},
                            "pubmed_ratio_vs_others": ratio, "kept": keep})
                print(key, kind, h["row"], "x", h["method"], "pubmed", res[key], "ratio", ratio, "KEEP" if keep else "drop", flush=True)
    kept = [x for x in out if x["kept"]]
    (deep5.OUT / "validated_holes.json").write_text(json.dumps(
        {"version": "deep5-validate-v1", "years": [y0, y1], "checked": len(out), "kept": len(kept),
         "holes": sorted(out, key=lambda x: (not x["kept"], x["pubmed_ratio_vs_others"] if x["pubmed_ratio_vs_others"] is not None else 9))},
        ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("checked", len(out), "kept", len(kept), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2016-2025")
    ap.add_argument("--top", type=int, default=15, help="holes per disease and kind to check")
    ap.add_argument("--out", help="summary folder (default research/icd/deep5)")
    a = ap.parse_args()
    if a.out: deep5.OUT = Path(a.out)
    y0, _, y1 = a.years.partition("-")
    validate(int(y0), int(y1 or y0), a.top)


if __name__ == "__main__":
    main()
