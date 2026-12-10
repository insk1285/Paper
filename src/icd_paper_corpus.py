"""A bounded PMID corpus, with one shared serialized PubMed collection workflow."""
import argparse, collections as C, datetime as dt, hashlib, json, os, re, time
import urllib.request, urllib.parse, xml.etree.ElementTree as ET
from pathlib import Path
from icd_checkpoint_collect import in_window, make_tasks, digest, restore, check_resume, sample_ids
from icd_abstract_review import parse_xml, PATTERNS
from icd_biological_review import CUES, TISSUES

ARCHIVE=Path("migration/evidence/48296872962/icd-abstract-review-pilot/abstract_review.json")
MAX_IDS=100
BATCH=20
def write(path,obj):
    tmp=path.with_suffix(path.suffix+".tmp")
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    tmp.replace(path)
def hash_text(text):return hashlib.sha256(text.encode()).hexdigest()
def hits(text,rules):return sorted(k for k,v in rules.items() if re.search(v,text,re.I))
def archive_index(packets):
    index={}
    for packet in packets:
        for group in packet["papers"]:
            for r in group["records"]:
                pmid=str(r.get("pmid") or "")
                if not pmid.isdigit():continue
                entry=index.setdefault(pmid,{"pmid":pmid,"archived_titles":[],"archived_dois":[],"links":[],"archived_method_cues":[]})
                if r["title"] not in entry["archived_titles"]:entry["archived_titles"].append(r["title"])
                if r.get("doi") and r["doi"] not in entry["archived_dois"]:entry["archived_dois"].append(r["doi"])
                entry["links"].append({"code":packet["code"],"question":packet["question"],"source":"archived_abstract_review"})
                entry["archived_method_cues"]=sorted(set(entry["archived_method_cues"])|{k for k,v in r["method_term_cues"].items() if v})
    return index
def add_checkpoint(index,done):
    for r in done.values():
        if r["status"]!="ok" or "sample_pmids" not in r:continue
        ids=sample_ids({"idlist":r["sample_pmids"]},r["count"])
        for pmid in ids:
            entry=index.setdefault(pmid,{"pmid":pmid,"archived_titles":[],"archived_dois":[],"links":[],"archived_method_cues":[]})
            entry["links"].append({"code":r["code"],"metric":r["metric"],"kind":r["kind"],
                "query_sha256":hash_text(r["query"]),"source":"checkpoint_pmid_sample","sample_complete":r["sample_complete"]})
    return index
def annotate(r):
    title=r["title"];abstract=" ".join(s["text"] for s in r["abstract_sections"])
    return {"pmid":r["pmid"],"doi":r["doi"],"title":title,"abstract_available":bool(abstract),
        "abstract_sha256":hash_text(abstract) if abstract else None,
        "title_mechanism_cues":hits(title,CUES),"abstract_mechanism_cues":hits(abstract,CUES),
        "title_tissue_cues":hits(title,TISSUES),"abstract_tissue_cues":hits(abstract,TISSUES),
        "method_term_cues":hits(title+" "+abstract,PATTERNS),
        "publication_types":r["publication_types"],"mesh":r["mesh"],
        "source":"https://pubmed.ncbi.nlm.nih.gov/"+r["pmid"]+"/",
        "mechanism_validated":False,"disease_scope_validated":False,"novelty_validated":False}
def request(ids):
    if not in_window():raise RuntimeError("outside_ncbi_window")
    params={"db":"pubmed","id":",".join(ids),"retmode":"xml","tool":"ICDResearchEvidence"}
    if os.environ.get("NCBI_EMAIL"):params["email"]=os.environ["NCBI_EMAIL"]
    time.sleep(1.2)
    if not in_window():raise RuntimeError("outside_ncbi_window")
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"+urllib.parse.urlencode(params)
    req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0"})
    with urllib.request.urlopen(req,timeout=45) as f:raw=f.read(8000001)
    if len(raw)>8000000:raise ValueError("oversized efetch")
    records=parse_xml(raw)
    if len(records)!=len(ids) or {r["pmid"] for r in records}!=set(ids):raise ValueError("incomplete or duplicate efetch")
    stamp=dt.datetime.now(dt.timezone.utc).isoformat()
    return [annotate(r)|{"retrieved_at":stamp,"response_sha256":hashlib.sha256(raw).hexdigest()} for r in records]
def corpus_digest(index,plan_digest):
    return hash_text(json.dumps({"plan":plan_digest,"ids":sorted(index)},sort_keys=True,separators=(",",":")))
def load_state(path,h,index):
    if not path.exists():return {"plan_sha256":h,"stop":"new","records":{}}
    s=json.loads(path.read_text())
    if s["plan_sha256"]!=h or not set(s["records"])<=set(index):raise ValueError("paper checkpoint mismatch")
    if any(k!=r["pmid"] for k,r in s["records"].items()):raise ValueError("paper identity mismatch")
    if s["stop"] not in {"new","in_flight","source_stop","outside_ncbi_window","batch_limit","complete"}:
        raise ValueError("invalid paper stop reason")
    return s
def enrich(index,h,path,scheduled):
    s=load_state(path,h,index)
    if scheduled and s["stop"] in {"in_flight","source_stop"}:return s,0
    pending=[x for x in sorted(index,key=lambda x:(not bool(index[x]["archived_titles"]),int(x))) if x not in s["records"]]
    attempts=0
    for i in range(0,min(len(pending),MAX_IDS),BATCH):
        if not in_window():s["stop"]="outside_ncbi_window";break
        batch=pending[i:i+BATCH]
        s["stop"]="in_flight";write(path,s)
        attempts+=1
        try:records=request(batch)
        except RuntimeError as e:
            s["stop"]="outside_ncbi_window" if str(e)=="outside_ncbi_window" else "source_stop";break
        except (OSError,ValueError,KeyError,TypeError,AttributeError,ET.ParseError) as e:
            s["stop"]="source_stop";s["source_error"]=str(e);break
        for r in records:s["records"][r["pmid"]]=r
        s.pop("source_error",None);s["stop"]="batch_limit";write(path,s)
    else:s["stop"]="complete" if len(s["records"])==len(index) else "batch_limit"
    write(path,s)
    return s,attempts
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--live",action="store_true");p.add_argument("--scheduled",action="store_true")
    a=p.parse_args();out=a.output
    packets=json.loads(ARCHIVE.read_text());index=archive_index(packets)
    archived=len(index)
    if archived!=54:raise ValueError("archived sample identity changed")
    tasks=make_tasks(a.plan);h=digest(tasks);summary=json.loads((out/"summary.json").read_text())
    done=restore(out/"checkpoint.jsonl",tasks,h)
    if a.live:check_resume(summary,tasks,h,done)
    elif summary["stop"]!="dry_run":raise ValueError("expected dry run")
    add_checkpoint(index,done)
    write(out/"paper_index.json",list(index.values()))
    title_rows=[]
    for r in index.values():
        for title in r["archived_titles"]:
            title_rows.append({"pmid":r["pmid"],"title":title,"mechanism_title_cues":hits(title,CUES),
                "tissue_title_cues":hits(title,TISSUES),"archived_method_cues":r["archived_method_cues"],
                "validated":False})
    write(out/"archived_paper_title_cues.json",title_rows)
    state={"records":{},"stop":"dry_run" if not a.live else "count_phase_incomplete"};attempts=0
    if a.live and summary["stop"]=="complete" and summary["remaining"]==0:
        state,attempts=enrich(index,corpus_digest(index,h),out/"paper_checkpoint.json",a.scheduled)
    records=list(state["records"].values())
    write(out/"paper_derived_evidence.json",records)
    codes={x["code"] for r in index.values() for x in r["links"]}
    s={"archived_unique_pmids":archived,"unique_pmid_index":len(index),"additional_sampled_pmids":len(index)-archived,
       "linked_icd_codes":len(codes),"archived_title_cues":sum(bool(r["mechanism_title_cues"]) for r in title_rows),
       "paper_records_enriched":len(records),"abstracts_available":sum(r["abstract_available"] for r in records),
       "abstract_mechanism_cue_records":sum(bool(r["abstract_mechanism_cues"]) for r in records),
       "efetch_attempts":attempts,"stop":state["stop"],"count_phase_remaining":summary["remaining"],
       "validated_gene_links":0,"validated_mechanisms":0,"validated_novelty":0}
    write(out/"paper_summary.json",s);print("PAPER_CORPUS_SUMMARY",json.dumps(s))
    return 2 if a.live and state["stop"] in {"source_stop","in_flight"} else 0
if __name__=="__main__":raise SystemExit(main())
