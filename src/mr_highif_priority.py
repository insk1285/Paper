"""Offline journal-priority and source-availability inventory. No network I/O."""
import argparse, csv, json, re
from pathlib import Path
from collections import Counter

def norm(s): return re.sub(r"[^a-z0-9]+", " ", str(s).casefold()).strip()
# Current, journal-level two-year JIF; only independently checked publisher values.
# This is a seed, not an exhaustive journal census. Unknown != low IF.
METRICS = {
 "metabolism clinical and experimental": (16.7, "2025", "https://www.metabolismjournal.com/home"),
 "metabolism": (16.7, "2025", "https://www.metabolismjournal.com/home"),
 "kidney international": (21.8, "2025", "https://www.theisn.org/edigest-isn-journals-june-2026/"),
 "the lancet respiratory medicine": (34.7, "2025", "https://info.thelancet.com/lanres/request-access"),
 "ophthalmology": (10.9, "2025", "https://www.sciencedirect.com/journal/ophthalmology/articles-in-press"),
 "molecular psychiatry": (10.4, "2025", "https://www.nature.com/mp/journal-information"),
 "experimental molecular medicine": (17.5, "2025", "https://www.nature.com/emm/journal-information"),
 "nature communications": (18.1, "2025", "https://www.nature.com/ncomms/"),
}
def metric(journal):
    return METRICS.get(norm(journal))
def classify(records):
    seen=set(); out=[]; counts=Counter(); groups={}
    for entry in records:
        pmid=str(entry.get("pmid") or entry.get("PMID") or "")
        if not pmid.isascii() or not pmid.isdecimal() or int(pmid)<=0 or pmid in seen:
            raise ValueError("incorrect or duplicate PMID")
        seen.add(pmid)
        journal=entry.get("journal") or entry.get("journal_title") or ""
        m=metric(journal)
        tags=entry.get("tags") or entry.get("provisional_disease_tags") or []
        if isinstance(tags,str): tags=[x for x in tags.split(";") if x]
        groups_for_paper=sorted(set(tags))
        state="gt10_priority" if m and m[0]>10 else "verified_not_gt10" if m else "jif_unknown"
        counts[state]+=1
        for group in groups_for_paper:
            groups.setdefault(group,Counter())[state]+=1
        out.append({"pmid":pmid,"doi":entry.get("doi") or entry.get("DOI") or "",
           "journal":journal,"groups":groups_for_paper,"jif":m[0] if m else None,
           "jif_year":m[1] if m else None,"jif_source":m[2] if m else None,
           "priority":state,"full_text_acquired":False,"full_text_appraised":False})
    return out,{"unique_records":len(out),"status_counts":dict(counts),"group_counts":{k:dict(v) for k,v in sorted(groups.items())},
        "minimum_confirmed_gt10_fraction":counts["gt10_priority"]/len(out) if out else None,
        "source_requests":0,"scope":"Journal priority only. Missing journal/JIF is unknown; group tags are provisional. No full-text acquisition, appraisal or validated novelty."}
def checkpoint_records(folder):
    idx=json.loads((folder/"paper_index.json").read_text())
    enriched=json.loads((folder/"paper_derived_evidence.json").read_text())
    if not isinstance(idx,list) or not isinstance(enriched,list): raise ValueError("invalid artifact schema")
    lookup={r["pmid"]:r for r in enriched}
    if len(lookup)!=len(enriched):raise ValueError("duplicate enriched PMID")
    for r in idx:
        p=r["pmid"]; rec=lookup.get(p,{})
        yield {"pmid":p,"doi":rec.get("doi"),"journal":rec.get("journal_title"),
               "tags":sorted({x["code"] for x in r.get("links",[]) if x.get("code")})}
def main():
    parser=argparse.ArgumentParser()
    src=parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--checkpoint",type=Path)
    src.add_argument("--catalog",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    if args.catalog:
        with args.catalog.open(encoding="utf-8-sig",newline="") as f: rows,report=classify(csv.DictReader(f))
    else: rows,report=classify(checkpoint_records(args.checkpoint))
    args.output.mkdir(parents=True,exist_ok=True)
    priority=[r for r in rows if r["priority"]=="gt10_priority"]
    (args.output/"jif_priority.json").write_text(json.dumps(priority,ensure_ascii=False,indent=2))
    (args.output/"summary.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!="group_counts"}))
if __name__=="__main__":main()
