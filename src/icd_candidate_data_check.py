"""06: public data availability and prior-work check for consensus gap candidates.

Checks, for each candidate, (1) human GEO series, (2) CELLxGENE Discover
collections whose datasets carry a matching disease label, and (3) PubMed
prior-work hits (counts plus titles of the most relevant records) so the
titles can be read and judged. Read-only; NCBI calls run in off-hours only.
"""
import argparse, json, os, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path

from icd_checkpoint_collect import in_window
from icd_literature_screen import TECH

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
CELLXGENE = "https://api.cellxgene.cziscience.com/curation/v1/collections"
OUT = Path("research/icd/foundations/candidate_data_check")
HUMAN_GSE = '"gse"[Entry Type] AND "Homo sapiens"[Organism]'

CANDIDATES = {
    "CG_L03_cellulitis_host_response_omics": {
        "geo": {"cellulitis": "(cellulitis OR erysipelas OR \"skin and soft tissue infection\")"},
        "cellxgene_terms": ["cellulitis", "erysipelas", "skin infection", "soft tissue infection"],
        "pubmed": {
            "host_omics": '("Cellulitis"[MeSH Terms] OR cellulitis[tiab]) AND (transcriptom*[tiab] OR proteom*[tiab] OR "gene expression"[tiab] OR "host response"[tiab] OR metabolom*[tiab]) AND "Humans"[MeSH Terms]',
            "diagnostic_biomarker": '("Cellulitis"[MeSH Terms] OR cellulitis[tiab]) AND (pseudocellulitis[tiab] OR mimic*[tiab] OR misdiagnos*[tiab]) AND (biomarker*[tiab] OR signature*[tiab])',
        },
    },
    "CG_I26_acute_pe_to_cteph_transition_single_cell": {
        "geo": {
            "acute_pe": '("pulmonary embolism")',
            "cteph": '("chronic thromboembolic pulmonary hypertension" OR CTEPH)',
        },
        "cellxgene_terms": ["pulmonary embolism", "thromboembolic", "thrombosis"],
        "pubmed": {
            "longitudinal_cell_state": '("Pulmonary Embolism"[MeSH Terms] OR "pulmonary embolism"[tiab]) AND (CTEPH[tiab] OR CTEPD[tiab] OR "chronic thromboembolic"[tiab] OR "residual perfusion"[tiab] OR "post-PE syndrome"[tiab]) AND (monocyte*[tiab] OR transcriptom*[tiab] OR "single-cell"[tiab] OR proteom*[tiab] OR "MCP-1"[tiab] OR CCL2[tiab]) AND (prospective[tiab] OR longitudinal[tiab] OR "follow-up"[tiab] OR predict*[tiab])',
        },
    },
    "CG_J93_pneumothorax": {
        "geo": {"pneumothorax": '(pneumothorax OR "Birt-Hogg-Dube" OR "Birt Hogg Dube")'},
        "cellxgene_terms": ["pneumothorax", "Birt-Hogg-Dube"],
        "pubmed": {f"tech_{k}": '("Pneumothorax"[MeSH Terms] OR pneumothorax[tiab]) AND ' + v
                   for k, v in TECH.items() if k != "clinical_trial"},
    },
}


def _get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "ICDResearchEvidence/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as f:
        return json.loads(f.read(50_000_001))


def eutil(name, **params):
    params.update(retmode="json", tool="ICDResearchEvidence")
    if os.environ.get("NCBI_EMAIL"):
        params["email"] = os.environ["NCBI_EMAIL"]
    url = EUTILS + name + ".fcgi?" + urllib.parse.urlencode(params)
    last = None
    for delay in (1.2, 10, 30):
        time.sleep(delay)
        try:
            return _get(url)
        except (urllib.error.URLError, OSError, ValueError) as e:
            last = str(e)
    return {"error": last}


def search(db, term, top=20, sort=None):
    p = dict(db=db, term=term, retmax=top)
    if sort:
        p["sort"] = sort
    r = eutil("esearch", **p)
    er = r.get("esearchresult")
    if not er:
        return {"status": "source_stop", "query": term, "error": r.get("error") or r.get("ERROR")}
    ids = er.get("idlist", [])
    out = {"status": "ok", "query": term, "count": int(er.get("count", 0)),
           "warnings": er.get("warninglist", {}), "records": []}
    if ids:
        s = eutil("esummary", db=db, id=",".join(ids)).get("result", {})
        for i in ids:
            d = s.get(i, {})
            if db == "gds":
                out["records"].append({k: d.get(k) for k in ("accession", "title", "n_samples", "gdstype", "pdat", "taxon")})
            else:
                out["records"].append({"pmid": i, "title": d.get("title"), "pubdate": d.get("pubdate"), "source": d.get("source")})
    return out


def cellxgene_matches(collections, terms):
    terms = [t.lower() for t in terms]
    hits = []
    for c in collections:
        ds = []
        for d in c.get("datasets", []) or []:
            labels = [x.get("label", "") for x in d.get("disease", []) or []]
            if any(t in lab.lower() for lab in labels for t in terms):
                ds.append({"title": d.get("title"), "disease": labels,
                           "tissue": [x.get("label") for x in d.get("tissue", []) or []],
                           "cell_count": d.get("cell_count")})
        if ds:
            hits.append({"collection": c.get("name"), "doi": c.get("doi"), "datasets": ds})
    return hits


def run():
    if not in_window():
        print("outside NCBI off-hours window; not querying")
        return None
    try:
        cols = _get(CELLXGENE, timeout=120)
        cx_status = f"ok ({len(cols)} collections)"
    except (urllib.error.URLError, OSError, ValueError) as e:
        cols, cx_status = [], f"source_stop: {e}"
    result = {"cellxgene_status": cx_status, "candidates": {}}
    for cid, spec in CANDIDATES.items():
        r = {"geo": {}, "pubmed": {}, "cellxgene": cellxgene_matches(cols, spec["cellxgene_terms"])}
        for name, term in spec["geo"].items():
            r["geo"][name] = search("gds", f"{term} AND {HUMAN_GSE}", top=40)
        for name, term in spec["pubmed"].items():
            r["pubmed"][name] = search("pubmed", term, top=20, sort="relevance")
        result["candidates"][cid] = r
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "results.json").write_text(json.dumps(result, ensure_ascii=False, indent=1) + "\n")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--live", action="store_true")
    a = ap.parse_args()
    if a.live:
        run()
