"""08: whole-archive digestion by author-stated gap sentences.

1. Re-fetch abstracts for every PMID in the destination checkpoint
   (PubMed efetch, 200 per POST, NCBI off-hours only). Abstract text is kept
   only as an Actions artifact, never committed.
2. Split abstracts into sentences and keep sentences where authors state a
   gap (unknown mechanism, lack of data, not yet studied, call for research)
   or a first-of-its-kind claim. Each is tagged with its abstract section:
   background-type gaps are usually what the paper itself addresses, while
   conclusion-type gaps are what remains open afterwards.
3. Aggregate per ICD category (via the checkpoint's ICD links).
"""
import argparse, collections as C, gzip, json, os, re, time
import urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from icd_checkpoint_collect import in_window

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BATCH = 200

VERSION = "gap-statements-v2"
PATTERNS = {
    "unknown": r"\b(remains?|is|are|was|were|still)\s+(largely\s+|still\s+|currently\s+)?(unclear|unknown|uncertain|elusive|controversial|debated|unexplored|unresolved|obscure|enigmatic)\b|\b(poorly|incompletely|insufficiently|not\s+(?:yet\s+|fully\s+|well\s+|completely\s+|clearly\s+)?)(understood|characteri[sz]ed|elucidated|established|defined|explored|known|studied|investigated|clarified)\b|\bto be (determined|elucidated|established|clarified|explored)\b",
    "lack_of_data": r"\b(little|limited|scarce|sparse|insufficient|scant)\s+(is known|data|evidence|information|research|knowledge|studies)\b|\b(lack|paucity|dearth|absence) of (data|evidence|studies|research|information|knowledge|consensus|robust|high-quality|prospective|large|randomi[sz]ed)\b",
    "not_yet_studied": r"\b(has|have)\s+(not|never|rarely)\s+(yet\s+)?been\s+(studied|investigated|explored|examined|evaluated|elucidated|reported|characteri[sz]ed|assessed|addressed|described)\b|\bno (previous |prior |published )?(study|studies|data|reports?|trials?)\b|\bfew (studies|data|reports|trials)\b",
    "call_for_research": r"\b(studies|research|investigations?|trials?|work|cohorts?|validation|evaluation|exploration|data|analyses|experiments)\s+(is|are|will be|would be|should be|remain)?\s*(still\s+|urgently\s+)?(needed|required|warranted|necessary|essential|recommended)\b|\bwarrants? (further|additional|more)\b|\b(requires?|need for|merits?|deserves?) (further|additional|more|future)\b|\bshould be (further )?(investigated|explored|studied|evaluated|validated|confirmed|examined|clarified)\b|\bfuture (studies|research|work|trials) (should|could|may|will)\b",
    "knowledge_gap": r"\b(knowledge|research|evidence|data) gaps?\b|\bgaps? in (the )?(knowledge|literature|evidence|understanding)\b",
    "first_claim": r"\b(first|novel) (study|report|evidence|demonstration|description|investigation)\b|\bfor the first time\b|\bto (our|the authors') knowledge\b",
}
RX = {k: re.compile(v, re.I) for k, v in PATTERNS.items()}
BACKGROUND = {"BACKGROUND", "INTRODUCTION", "OBJECTIVE", "OBJECTIVES", "AIM", "AIMS", "PURPOSE", "CONTEXT", "RATIONALE", "IMPORTANCE"}
CONCLUSION = {"CONCLUSION", "CONCLUSIONS", "INTERPRETATION", "DISCUSSION", "IMPLICATIONS", "SIGNIFICANCE", "LIMITATIONS"}
TECH_TERMS = {
    "gwas": r"genome-wide|GWAS", "mr": r"Mendelian random", "transcriptomics": r"transcriptom|RNA-seq|RNA sequencing",
    "proteomics": r"proteom", "metabolomics": r"metabolom", "single_cell": r"single[- ]cell|scRNA",
    "spatial": r"spatial (transcriptom|omics)", "multiomics": r"multi-?omics", "trial": r"randomi[sz]ed|clinical trial",
    "mechanism": r"mechanis|pathogen|pathophysiolog", "genetic": r"genetic|variant|polymorph",
    "biomarker": r"biomarker", "treatment": r"treatment|therap|management", "prognosis": r"prognos|outcome|mortality",
    "epidemiology": r"prevalence|incidence|epidemiolog|risk factor", "pediatric": r"child|pediatric|paediatric|infant",
}
TECH_TERMS_RX = {k: re.compile(v, re.I) for k, v in TECH_TERMS.items()}
SPLIT = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\[])")


def parse_efetch(xml_bytes):
    out = []
    root = ET.fromstring(xml_bytes)
    for art in root.iter("PubmedArticle"):
        pmid = art.findtext(".//MedlineCitation/PMID")
        title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
        year = art.findtext(".//JournalIssue/PubDate/Year") or (art.findtext(".//JournalIssue/PubDate/MedlineDate") or "")[:4]
        parts = []
        for a in art.findall(".//Abstract/AbstractText"):
            parts.append({"label": (a.get("NlmCategory") or a.get("Label") or "").upper(), "text": "".join(a.itertext()).strip()})
        ptypes = [p.text for p in art.findall(".//PublicationTypeList/PublicationType") if p.text]
        out.append({"pmid": pmid, "title": title, "year": year, "abstract": parts, "publication_types": ptypes})
    return out


def section_of(label, pos, n):
    if label in BACKGROUND:
        return "background"
    if label in CONCLUSION:
        return "conclusion"
    if label in {"METHODS", "RESULTS", "DESIGN", "SETTING", "PARTICIPANTS", "MEASUREMENTS", "FINDINGS"}:
        return label.lower()
    # Unlabelled abstract: position decides.
    if n <= 1:
        return "unlabelled"
    frac = pos / (n - 1)
    return "background" if frac <= 0.25 else ("conclusion" if frac >= 0.75 else "body")


def statements(rec):
    sents = []
    for part in rec["abstract"]:
        for s in SPLIT.split(part["text"]):
            if s.strip():
                sents.append((part["label"], s.strip()))
    n = len(sents)
    res = []
    for i, (label, s) in enumerate(sents):
        cats = [k for k, rx in RX.items() if rx.search(s)]
        if not cats:
            continue
        res.append({"pmid": rec["pmid"], "year": rec["year"], "section": section_of(label, i, n),
                    "categories": cats, "topics": [k for k, rx in TECH_TERMS_RX.items() if rx.search(s)],
                    "sentence": s[:400]})
    return res


def remaining(st):
    gap = set(st["categories"]) - {"first_claim"}
    return bool(gap) and st["section"] in {"conclusion", "body", "results", "unlabelled"}


def fetch_batch(ids):
    data = {"db": "pubmed", "id": ",".join(ids), "retmode": "xml", "rettype": "abstract", "tool": "ICDResearchEvidence"}
    if os.environ.get("NCBI_EMAIL"):
        data["email"] = os.environ["NCBI_EMAIL"]
    body = urllib.parse.urlencode(data).encode()
    last = None
    for delay in (1.2, 10, 30, 60):
        time.sleep(delay)
        try:
            req = urllib.request.Request(EFETCH, data=body, headers={"User-Agent": "ICDResearchEvidence/1.0"})
            with urllib.request.urlopen(req, timeout=120) as f:
                return parse_efetch(f.read())
        except (urllib.error.URLError, OSError, ET.ParseError) as e:
            last = str(e)
    raise RuntimeError(last)


def load_index(checkpoint):
    d = json.loads((Path(checkpoint) / "paper_index.json").read_text(encoding="utf-8"))
    rows = d if isinstance(d, list) else [dict(v, pmid=k) for k, v in d.items()]
    return {str(x["pmid"]): sorted({str(l.get("code")) for l in x.get("links", [])}) for x in rows}


def collect(index, abstracts_path):
    abstracts_path = Path(abstracts_path)
    done = set()
    if abstracts_path.exists():
        with gzip.open(abstracts_path, "rt", encoding="utf-8") as f:
            done = {json.loads(l)["pmid"] for l in f}
    todo = [p for p in sorted(index, key=int) if p not in done]
    status = "complete"
    with gzip.open(abstracts_path, "at", encoding="utf-8") as f:
        for i in range(0, len(todo), BATCH):
            if not in_window():
                status = "partial_window_closed"
                break
            try:
                recs = fetch_batch(todo[i:i + BATCH])
            except RuntimeError as e:
                print("batch failed", i, e)
                status = "partial_source_stop"
                break
            for r in recs:
                f.write(json.dumps(r, ensure_ascii=False) + "\n")
            if (i // BATCH) % 20 == 0:
                print("fetched", i + len(recs), "of", len(todo), flush=True)
    return status


def aggregate(index, abstracts_path, out_dir, status):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    by_code = C.defaultdict(lambda: {"papers": 0, "with_abstract": 0, "papers_remaining_gap": 0,
                                     "papers_background_gap": 0, "papers_first_claim": 0,
                                     "remaining_topics": C.Counter(), "examples": []})
    cat_total = C.Counter()
    fetched = with_abs = 0
    seen = set()
    with gzip.open(abstracts_path, "rt", encoding="utf-8") as f, \
            gzip.open(out_dir / "gap_statements.jsonl.gz", "wt", encoding="utf-8") as g:
        for line in f:
            rec = json.loads(line)
            if rec["pmid"] in seen or rec["pmid"] not in index:
                continue
            seen.add(rec["pmid"])
            fetched += 1
            has = bool(rec["abstract"])
            with_abs += has
            sts = statements(rec) if has else []
            for s in sts:
                s["codes"] = index[rec["pmid"]]
                g.write(json.dumps(s, ensure_ascii=False) + "\n")
                cat_total.update(s["categories"])
            rem = [s for s in sts if remaining(s)]
            for c in index[rec["pmid"]]:
                b = by_code[c]
                b["papers"] += 1
                b["with_abstract"] += has
                b["papers_remaining_gap"] += bool(rem)
                b["papers_background_gap"] += any(s["section"] == "background" and set(s["categories"]) - {"first_claim"} for s in sts)
                b["papers_first_claim"] += any("first_claim" in s["categories"] for s in sts)
                for s in rem:
                    b["remaining_topics"].update(s["topics"])
                    if len(b["examples"]) < 12:
                        b["examples"].append({"pmid": rec["pmid"], "year": rec["year"], "sentence": s["sentence"]})
    codes = {}
    for c, b in sorted(by_code.items()):
        b["remaining_topics"] = dict(b["remaining_topics"].most_common())
        b["remaining_gap_share"] = round(b["papers_remaining_gap"] / b["with_abstract"], 3) if b["with_abstract"] else None
        codes[c] = b
    summary = {"version": VERSION, "status": status, "archive_pmids": len(index), "fetched": fetched, "with_abstract": with_abs,
               "statement_categories": dict(cat_total), "codes": len(codes),
               "note": "Abstract text kept only as Actions artifact. Gap sentences are author statements, regex-selected; read before use."}
    (out_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1) + "\n")
    (out_dir / "by_code.json").write_text(json.dumps(codes, ensure_ascii=False, indent=1) + "\n")
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", type=Path, required=True)
    ap.add_argument("--abstracts", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args()
    index = load_index(a.checkpoint)
    status = collect(index, a.abstracts)
    print(json.dumps(aggregate(index, a.abstracts, a.output, status), ensure_ascii=False))


if __name__ == "__main__":
    main()
