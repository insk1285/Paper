"""07: link the saved abstract archive (destination checkpoint) to gap candidates.

No new PubMed calls. Reads paper_index.json and paper_derived_evidence.json
from the restored `icd-destination-checkpoint` artifact, selects records that
belong to each candidate (by ICD link or by title/MeSH text), flags omics
methods, and checks PMID overlap with the foundations corpus.
"""
import argparse, json, re
from pathlib import Path

CANDIDATES = {
    "CG_L03_cellulitis_host_response_omics": {"codes": ("L03",), "text": r"cellulitis|erysipelas"},
    "CG_I26_acute_pe_to_cteph_transition_single_cell": {"codes": ("I26", "I27"),
        "text": r"pulmonary embol|CTEPH|CTEPD|chronic thromboembolic"},
    "CG_J93_pneumothorax_bleb_tissue_omics": {"codes": ("J93",), "text": r"pneumothora|bleb|bulla"},
}
OMICS = {
    "gwas": r"genome-wide association|\bGWAS\b",
    "mr": r"mendelian randomi",
    "transcriptomics": r"transcriptom|RNA-seq|RNA sequencing|gene expression profil|microarray",
    "proteomics": r"proteom|olink|somascan",
    "metabolomics": r"metabolom|metabonom",
    "single_cell": r"single[- ]cell|scRNA",
    "spatial": r"spatial transcriptom|spatial omics",
    "biomarker": r"biomarker",
}


def load_list(path):
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(d, dict):
        for k in ("records", "papers", "items"):
            if isinstance(d.get(k), list):
                return d[k]
        return [dict(v, pmid=k) if isinstance(v, dict) and "pmid" not in v else v for k, v in d.items()]
    return d


def text_of(rec, idx):
    parts = [rec.get("title") or ""] + list(idx.get("archived_titles", []) or [])
    parts += [str(x) for x in rec.get("mesh", []) or []]
    for k, v in rec.items():
        if "abstract" in k and isinstance(v, str) and k != "abstract_sha256":
            parts.append(v)
        if k.endswith("_cues") and isinstance(v, list):
            parts += [str(x) for x in v]
    st = rec.get("research_structure") or {}
    for v in st.values():
        if isinstance(v, list):
            parts += [str(x) for x in v]
    return " ".join(parts)


def link(index_rows, record_rows, corpus_pmids):
    index = {str(x["pmid"]): x for x in index_rows}
    records = {str(x["pmid"]): x for x in record_rows}
    out = {"archive_unique_pmids": len(index), "archive_enriched_records": len(records),
           "record_keys_example": sorted(next(iter(records.values()), {}).keys()),
           "corpus_overlap": sorted(p for p in corpus_pmids if p in index), "candidates": {}}
    for cid, spec in CANDIDATES.items():
        rx = re.compile(spec["text"], re.I)
        rows = []
        for p, ix in index.items():
            codes = sorted({str(l.get("code")) for l in ix.get("links", [])})
            by_code = any(c.startswith(spec["codes"]) for c in codes)
            rec = records.get(p, {})
            txt = text_of(rec, ix)
            by_text = bool(rx.search(txt))
            if not (by_code or by_text):
                continue
            flags = sorted(k for k, r in OMICS.items() if re.search(r, txt, re.I))
            rows.append({"pmid": p, "title": rec.get("title") or next(iter(ix.get("archived_titles", []) or []), None),
                         "year": rec.get("year") or rec.get("pubdate") or rec.get("publication_year"),
                         "codes": codes, "match": ("code" if by_code else "") + ("+text" if by_text else ""),
                         "abstract_available": bool(rec.get("abstract_available")),
                         "publication_types": rec.get("publication_types", []), "omics_flags": flags})
        rows.sort(key=lambda r: (-len(r["omics_flags"]), r["pmid"]))
        tally = {k: sum(k in r["omics_flags"] for r in rows) for k in OMICS}
        out["candidates"][cid] = {"n": len(rows), "with_abstract": sum(r["abstract_available"] for r in rows),
                                  "omics_tally": tally, "records": rows}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, default=Path("research/icd/foundations/corpus_manifest.json"))
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--source-run", default="")
    a = ap.parse_args()
    corpus = {str(x["pmid"]) for x in json.loads(a.manifest.read_text())}
    res = link(load_list(a.checkpoint / "paper_index.json"),
               load_list(a.checkpoint / "paper_derived_evidence.json"), corpus)
    res["source_run"] = a.source_run
    res["corpus_pmids"] = len(corpus)
    a.output.mkdir(parents=True, exist_ok=True)
    (a.output / "archive_link.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "candidates"}, ensure_ascii=False))
    for cid, c in res["candidates"].items():
        print(cid, c["n"], c["with_abstract"], c["omics_tally"])


if __name__ == "__main__":
    main()
