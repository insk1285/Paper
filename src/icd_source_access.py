"""Source availability resolution for every qualitative full-text/access task.
Europe PMC metadata and permitted OA XML receipts, not scientific appraisal.
No scientific quota; batch size and elapsed limits are transport controls.
"""
import argparse, collections as C, hashlib, json, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime, timezone
API="https://www.ebi.ac.uk/europepmc/webservices/rest"
BATCH=10
PACE=2.0
MAX_META_BYTES=4*1024*1024
MAX_XML_BYTES=16*1024*1024
ROUTES={"full_text_evidence_required","source_access_review_required"}
FLAGS=("isOpenAccess","inPMC","inEPMC","hasPDF","hasSuppl")
def read(p):return json.loads(p.read_text(encoding="utf-8"))
def lines(p):
    with p.open(encoding="utf-8") as f:
        for line in f:yield json.loads(line)
def write(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    t=p.with_suffix(p.suffix+".tmp")
    t.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n",encoding="utf-8");t.replace(p)
def sha(raw):return hashlib.sha256(raw).hexdigest()
def now():return datetime.now(timezone.utc).isoformat()
def normdoi(d):return (d or "").strip().lower().removeprefix("https://doi.org/")
def priority(reasons):
    # Work order by intended use, not scientific merit or exclusion.
    for i,k in enumerate(("target_overlap","dataset_reference","molecular_subtype","selected_source_followup","donor_method","negative_or_mixed_result","context_mechanism")):
        if k in reasons:return i
    return 7
def inventory(digest):
    base=read(digest/"summary.json"); qual=read(digest/"qualitative/summary.json")
    if base["source_run"]!=qual["source_run"]:raise ValueError("source mismatch")
    scopes=C.defaultdict(list)
    for r in lines(digest/"qualitative/qualitative_review_queue.jsonl"):
        if r["route"] in ROUTES:scopes[r["pmid"]].append(r)
    papers={r["pmid"]:r for r in lines(digest/"paper_digests.jsonl") if r["pmid"] in scopes}
    if set(papers)!=set(scopes):raise ValueError("missing paper metadata")
    result=[]
    for pmid,rs in scopes.items():
        if not re.fullmatch(r"[1-9][0-9]*",pmid):raise ValueError("invalid PMID")
        p=papers[pmid]; reasons=sorted({k for r in rs for k in r["reasons"]})
        result.append({"pmid":pmid,"title":p.get("title"),"doi":normdoi(p.get("doi")),"source_evidence_sha256":p["source_evidence_sha256"],
            "reasons":reasons,"scope_tasks":[{"code":r["code"],"route":r["route"],"assessment_identity_sha256":r["assessment_identity_sha256"]} for r in rs]})
    if len({r["pmid"] for r in result})!=len(result):raise ValueError("duplicate PMID")
    return base["source_run"],sorted(result,key=lambda r:(priority(r["reasons"]),int(r["pmid"])))
def fetch(url,limit):
    if not url.startswith(API+"/"):raise ValueError("invalid endpoint")
    req=urllib.request.Request(url,headers={"User-Agent":"ICD-literature-evidence-research/1.0","Accept":"application/json, application/xml"})
    with urllib.request.urlopen(req,timeout=30) as f:raw=f.read(limit+1)
    if len(raw)>limit:raise ValueError("source response size limit")
    return raw
def parse_search(data,batch,response_sha,when):
    ids={x["pmid"]:x for x in batch}
    rows=data["resultList"]["result"]
    if not isinstance(rows,list) or data["hitCount"]!=len(rows) or len(rows)>len(ids):raise ValueError("source pagination/shape mismatch")
    found={}
    for x in rows:
        p=x["id"]
        if x["source"]!="MED" or p not in ids or p in found:raise ValueError("source identity mismatch")
        found[p]=x
    output=[]
    for p,r in ids.items():
        x=found.get(p)
        v={"pmid":p,"source_evidence_sha256":r["source_evidence_sha256"],"retrieved_at":when,"response_sha256":response_sha,"provider":"Europe PMC","lookup_id":"MED:"+p,"pmcid":None,"doi":None,
           "access_status":"not_found_in_provider","xml_fetch_allowed":False}
        if x is not None:
            pmc=x.get("pmcid")
            if pmc and not re.fullmatch(r"PMC[1-9][0-9]*",pmc):raise ValueError("invalid PMCID")
            v.update(pmcid=pmc,doi=normdoi(x.get("doi")),flags={k:x.get(k) for k in FLAGS})
            if r["doi"] and v["doi"] and r["doi"]!=v["doi"]:v["access_status"]="doi_disagreement_review"
            elif pmc and x.get("isOpenAccess")=="Y" and x.get("inEPMC")=="Y":
                v.update(access_status="oa_xml_candidate_license_check_required",xml_fetch_allowed=True)
            elif pmc and x.get("inEPMC")=="Y":v["access_status"]="pmc_readable_check_rights_no_bulk_xml"
            elif x.get("isOpenAccess")=="Y":v["access_status"]="oa_other_location_manual_review"
            else:v["access_status"]="publisher_or_library_access_review"
        output.append(v)
    return output
def lookup(batch):
    q="SRC:MED AND ("+" OR ".join("EXT_ID:"+r["pmid"] for r in batch)+")"
    url=API+"/search?"+urllib.parse.urlencode({"query":q,"format":"json","resultType":"lite","pageSize":len(batch)})
    raw=fetch(url,MAX_META_BYTES)
    return parse_search(json.loads(raw),batch,sha(raw),now())
def run(digest,output,checkpoint,seconds,live=False):
    source,items=inventory(digest); saved=read(checkpoint) if checkpoint.exists() else {"version":1,"records":{},"source_hold":None}
    if saved.get("version")!=1:raise ValueError("checkpoint version")
    cache=saved["records"]; prior_hold=saved.get("source_hold")
    # A provider stop needs manual diagnosis, not automatic retry or other endpoints.
    if live and prior_hold:raise ValueError("source hold requires review before resumption")
    pending=[r for r in items if r["pmid"] not in cache or cache[r["pmid"]]["source_evidence_sha256"]!=r["source_evidence_sha256"]]
    start=time.monotonic();requests=0;new=0;stop="offline_only"
    if live:
        stop="complete"
        for offset in range(0,len(pending),BATCH):
            if time.monotonic()-start>=seconds:stop="elapsed_budget";break
            batch=pending[offset:offset+BATCH]
            try:
                if requests:time.sleep(PACE)
                requests+=1
                results=lookup(batch)
            except Exception as e:
                stop="source_hold";saved["source_hold"]={"type":type(e).__name__,"http_status":getattr(e,"code",None),"retry_after_present":bool(getattr(e,"headers",None) and e.headers.get("Retry-After")),"batch_pmids":[x["pmid"] for x in batch],"at":now()}
                write(checkpoint,saved);break
            for r in results:cache[r["pmid"]]=r
            new+=len(results);write(checkpoint,saved)
            print("ACCESS_PROGRESS",json.dumps({"requests":requests,"new_lookup_rows":new,"pending_at_start":len(pending)}),flush=True)
    rows=[]
    for x in items:
        v=cache.get(x["pmid"])
        if not v or v["source_evidence_sha256"]!=x["source_evidence_sha256"]:
            v={"access_status":"pending_source_lookup","xml_fetch_allowed":False}
        rows.append({**x,"access":v,"full_text_reviewed":False,"research_ready":False})
    counts=C.Counter(r["access"]["access_status"] for r in rows)
    summary={"source_run":source,"pilot_operator_readback_rows":sum(r["access"].get("verification_level")=="operator_tool_readback_not_raw_response" for r in rows),"review_pmids":len(rows),"scope_tasks":sum(len(x["scope_tasks"]) for x in rows),
      "access_status_counts":dict(counts),"new_source_requests":requests,"new_lookup_rows":new,
      "pending_source_lookup":counts["pending_source_lookup"],"stop":stop,"source_hold":saved.get("source_hold"),"fixed_paper_quota":None,
      "full_text_appraised":0,"validated_novelty":0,"research_ready":0}
    write(output/"summary.json",summary)
    # Store access metadata, never the publisher article text in Git artifacts.
    write(output/"source_access_inventory.json",rows)
    print("ICD_SOURCE_ACCESS",json.dumps(summary),flush=True)
    return summary
def xml_receipt(record,raw):
    if not record.get("xml_fetch_allowed"):raise ValueError("no OA permission indicator")
    if b"<!ENTITY" in raw.upper():raise ValueError("XML entities refused")
    root=ET.fromstring(raw)
    if root.tag!="article":raise ValueError("unexpected XML document")
    ids=C.defaultdict(set)
    for x in root.findall("./front/article-meta/article-id"):
        ids[x.get("pub-id-type")].add((x.text or "").strip())
    pmcs={v.removeprefix("PMC") for k in ("pmc","pmcid") for v in ids[k]}
    if ids["pmid"]!={record["pmid"]} or pmcs!={record["pmcid"].removeprefix("PMC")}:raise ValueError("XML identity mismatch")
    if record.get("version") is not None and ids["pmcid-ver"] and ids["pmcid-ver"]!={record["pmcid"]+"."+str(record["version"])}:raise ValueError("XML version mismatch")
    if len(ids["doi"])>1:raise ValueError("conflicting XML DOI")
    ids["doi"]=next(iter(ids["doi"]),None)
    if record.get("doi") and normdoi(ids.get("doi"))!=record["doi"]:raise ValueError("XML DOI mismatch")
    licenses=root.findall("./front/article-meta/permissions/license")
    links=[x.get("{http://www.w3.org/1999/xlink}href","") for x in licenses]
    # Strictly allow standard CC or CC0 licenses; no ambiguous/noncommercial reuse.
    allowed=[v for v in links if re.fullmatch(r"https?://creativecommons\.org/(?:licenses/by(?:-sa)?/[0-9.]+|publicdomain/zero/[0-9.]+)/?",v)]
    if not allowed or len(allowed)!=len(licenses):return {"pmid":record["pmid"],"pmcid":record["pmcid"],"xml_sha256":sha(raw),"bytes":len(raw),"license_urls":links,"status":"license_review_required","saved":False,"full_text_reviewed":False}
    body=root.find("body")
    if body is None:raise ValueError("XML body unavailable")
    sec=[]
    for s in body.findall(".//sec"):
        title=s.find("title")
        sec.append({"id":s.get("id"),"title":"".join(title.itertext()) if title is not None else "",
            "paragraphs":len(s.findall("./p")),"tables":len(s.findall("./table-wrap")),"figures":len(s.findall("./fig"))})
    return {"pmid":record["pmid"],"pmcid":record["pmcid"],"xml_sha256":sha(raw),"bytes":len(raw),"license_urls":allowed,
       "status":"oa_xml_retrieved_sections_indexed","saved":True,"sections":sec,"figures":len(body.findall(".//fig")),
       "tables":len(body.findall(".//table-wrap")),"supplement_references":len(root.findall(".//supplementary-material")),
       "supplement_files_reviewed":False,"full_text_reviewed":False}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("digest","output","checkpoint"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--seconds",type=int,default=90);p.add_argument("--live",action="store_true")
    a=p.parse_args();s=run(a.digest,a.output,a.checkpoint,a.seconds,a.live)
    if s["stop"]=="source_hold":raise SystemExit(2)
if __name__=="__main__":main()
