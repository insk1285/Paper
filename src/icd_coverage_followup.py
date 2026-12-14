"""10: author-stated gap check for robust candidates that came from coverage fill.

Those categories were not mapped before, so the 44k archive (08) holds almost
none of their papers. For each candidate category this samples the most
relevant PubMed records of 2021-2025 for its robust disease query (esearch,
sort=relevance, up to SAMPLE ids), fetches abstracts (efetch), and applies the
same gap-sentence rules as 08 (icd_archive_gap_statements). Abstract text is
kept only as an Actions artifact. NCBI off-hours only.
"""
import argparse, collections as C, gzip, json, os, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path
from icd_archive_gap_statements import BATCH, VERSION as RULES, fetch_batch, remaining, statements
from icd_checkpoint_collect import in_window

VERSION = "coverage-followup-v1"
SAMPLE = 300
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def candidate_codes(screen, curated_codes):
    seen, out = set(), []
    for g in screen["robust_candidates"]:
        if g["code"] in curated_codes and g["code"] not in seen:
            seen.add(g["code"]); out.append(g["code"])
    return out


def esearch_ids(query, n=SAMPLE):
    data = {"db": "pubmed", "term": query, "retmode": "json", "retmax": n, "sort": "relevance", "tool": "ICDResearchEvidence"}
    if os.environ.get("NCBI_EMAIL"): data["email"] = os.environ["NCBI_EMAIL"]
    body = urllib.parse.urlencode(data).encode()
    last = None
    for delay in (1.2, 10, 30):
        time.sleep(delay)
        try:
            req = urllib.request.Request(ESEARCH, data=body, headers={"User-Agent": "ICDResearchEvidence/1.0"})
            with urllib.request.urlopen(req, timeout=60) as f:
                r = json.loads(f.read())["esearchresult"]
            return [str(x) for x in r["idlist"]]
        except (urllib.error.URLError, OSError, ValueError, KeyError) as e:
            last = str(e)
    raise RuntimeError(last)


def summarize(code_ids, records):
    out = {}
    for code, ids in code_ids.items():
        b = {"sampled": len(ids), "with_abstract": 0, "papers_remaining_gap": 0, "papers_background_gap": 0,
             "remaining_topics": C.Counter(), "examples": []}
        for p in ids:
            rec = records.get(p)
            if not rec or not rec["abstract"]: continue
            b["with_abstract"] += 1
            sts = statements(rec)
            rem = [s for s in sts if remaining(s)]
            b["papers_remaining_gap"] += bool(rem)
            b["papers_background_gap"] += any(s["section"] == "background" and set(s["categories"]) - {"first_claim"} for s in sts)
            for s in rem:
                b["remaining_topics"].update(s["topics"])
                if len(b["examples"]) < 10: b["examples"].append({"pmid": p, "year": rec["year"], "sentence": s["sentence"]})
        b["remaining_topics"] = dict(b["remaining_topics"].most_common())
        b["remaining_gap_share"] = round(b["papers_remaining_gap"] / b["with_abstract"], 3) if b["with_abstract"] else None
        out[code] = b
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="research/icd/foundations")
    ap.add_argument("--abstracts", type=Path, required=True)
    ap.add_argument("--dir", default="coverage_fill", help="coverage_fill (10) or coverage_rescue (11)")
    a = ap.parse_args(); root = Path(a.root); out = root / a.dir
    if not in_window(): raise SystemExit("outside NCBI off-hours window")
    screen = json.loads((out / "gap_screen.json").read_text())
    plan = {r["code"]: r for r in json.loads((out / "gap_plan.json").read_text())["rows"]}
    codes = candidate_codes(screen, set(plan))
    code_ids, status = {}, "complete"
    for c in codes:
        if not in_window(): status = "partial_window_closed"; break
        code_ids[c] = esearch_ids(plan[c]["queries"]["2021_2025"])
    records = {}
    if a.abstracts.exists():
        with gzip.open(a.abstracts, "rt", encoding="utf-8") as f:
            for l in f:
                r = json.loads(l); records[r["pmid"]] = r
    todo = sorted({p for ids in code_ids.values() for p in ids} - set(records), key=int)
    with gzip.open(a.abstracts, "at", encoding="utf-8") as f:
        for i in range(0, len(todo), BATCH):
            if not in_window(): status = "partial_window_closed"; break
            for r in fetch_batch(todo[i:i + BATCH]):
                records[r["pmid"]] = r; f.write(json.dumps(r, ensure_ascii=False) + "\n")
    by_code = summarize(code_ids, records)
    shares = sorted(v["remaining_gap_share"] for v in by_code.values() if v["remaining_gap_share"] is not None)
    summary = {"version": VERSION, "rules": RULES, "status": status, "codes": len(by_code), "sample_per_code": SAMPLE,
               "window": "2021_2025", "papers": len({p for ids in code_ids.values() for p in ids}),
               "median_remaining_share": shares[len(shares) // 2] if shares else None,
               "archive_median_remaining_share_08": 0.11,
               "note": "Relevance-ranked sample per category, not the full literature. Abstract text kept only as an Actions artifact."}
    (out / "followup_gap_statements.json").write_text(json.dumps({"summary": summary, "by_code": by_code}, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
