"""Date and retrieve clinical literature using disjoint evidence-purpose routes.
Publication timing and registry association are leads, not proof of study rationale.
"""
import argparse, calendar, collections as C, datetime as dt, hashlib, json, re, time
import urllib.parse, urllib.request, urllib.error, xml.etree.ElementTree as ET
from pathlib import Path
from icd_clinical_pipeline import load, write
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_evidence_adjudication import stop_review, exact_date

BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ROUTES=("scientific_stop","direct_result","other_linked")
MONTH={m.lower():i for i,m in enumerate(calendar.month_abbr) if m}
CASES=Path(__file__).resolve().parents[1]/"research/icd/clinical_development_gap_appraisals.json"
def interval(s):
    m=re.fullmatch(r"(\d{4})(?: ([A-Za-z]{3})(?: (\d{1,2}))?)?",(s or "").strip())
    if not m:return None
    y=int(m[1]);mon=MONTH.get((m[2] or "").lower())
    try:
        if not m[2]:return dt.date(y,1,1),dt.date(y,12,31)
        if not mon:return None
        if m[3]:
            d=dt.date(y,mon,int(m[3]));return d,d
        return dt.date(y,mon,1),dt.date(y,mon,calendar.monthrange(y,mon)[1])
    except ValueError:return None
def chronology(meta,start):
    s=exact_date(start)
    if not meta or not s:return "date_or_start_unresolved"
    periods=[v for x in ("pubdate","epubdate") if (v:=interval(meta.get(x)))]
    if not periods:return "date_or_start_unresolved"
    low=min(x[0] for x in periods);high=min(x[1] for x in periods)
    if high<s:return "recorded_publication_pre_start"
    if low>s:return "recorded_publication_after_start"
    return "overlaps_trial_start_or_same_day"
def pmid(value):
    s=str(value or "")
    return s if re.fullmatch(r"[1-9]\d{0,9}",s) else None
def scientific(reason):
    r=stop_review(reason)
    return any(x["category"] in {"efficacy_explicit","safety_explicit"} for x in r["positive_cues"])
def requests(endpoint,ids):
    body=urllib.parse.urlencode({"db":"pubmed","id":",".join(ids),"retmode":"json" if endpoint=="esummary" else "xml","tool":"icd_research_intelligence"}).encode()
    for attempt in range(5):
        time.sleep(1.1)
        try:
            req=urllib.request.Request(BASE+endpoint+".fcgi",data=body,headers={"User-Agent":"ICD-Research-Intelligence/1.0"})
            with urllib.request.urlopen(req,timeout=90) as res:return res.read()
        except (OSError,TimeoutError):
            if attempt==4:raise
            time.sleep(2**attempt)
def fetch_batch(ids,abstracts):
    data=json.loads(requests("esummary",ids))
    if data.get("error") or "result" not in data:raise ValueError("ESummary response error")
    result=data["result"]; wanted=set(ids);out={}
    for i in result["uids"]:
        if i not in wanted:raise ValueError("unexpected PMID")
        x=result[i]
        if x.get("error"):continue
        out[i]={"pmid":i,"title":x.get("title"),"journal":x.get("fulljournalname"),"pubdate":x.get("pubdate"),"epubdate":x.get("epubdate"),
            "publication_types":x.get("pubtype",[]),"articleids":x.get("articleids",[]),"source_url":"https://pubmed.ncbi.nlm.nih.gov/"+i+"/"}
    if abstracts:
        root=ET.fromstring(requests("efetch",ids))
        if root.tag!="PubmedArticleSet":raise ValueError("unexpected EFetch response")
        for r in root.findall("PubmedArticle"):
            i=r.findtext("MedlineCitation/PMID")
            if i not in wanted:raise ValueError("unexpected EFetch PMID")
            if i not in out:continue
            out[i]["abstract_sections"]=[{"label":v.get("Label"),"text":"".join(v.itertext())} for v in r.findall("MedlineCitation/Article/Abstract/AbstractText")]
            out[i]["registered_nct_ids"]=sorted({v.text.upper() for v in r.findall(".//DataBank/AccessionNumberList/AccessionNumber") if v.text and re.fullmatch(r"NCT\d{8}",v.text,re.I)})
            out[i]["efetch_record_present"]=True
    return out
def inventory(adjudication,out):
    stop={r["nct_id"]:r for r in jsonl(adjudication/"stop_reason_review_queue.jsonl")}
    chosen={n for n,r in stop.items() if scientific(r["reason"])}
    raw_routes=C.Counter();revised=C.Counter();changed=[]
    for n,r in stop.items():
        new=stop_review(r["reason"]);revised[new["route"]]+=1;raw_routes[r["route"]]+=1
        if new["route"]!=r["route"]:
            changed.append({"nct_id":n,"reason":r["reason"],"old_route":r["route"],"new_route":new["route"]})
    write(out/"stop_route_corrections.json",changed)
    all_ids=set();stop_ids=set();result_ids=set();non_numeric=C.Counter();ref_counts=C.Counter();trial_counts=C.Counter()
    for r in jsonl(adjudication/"trial_origin_source_review_queue.jsonl"):
        n=r["nct_id"];seen=set()
        for x in r["linked_literature"]:
            ref_counts[x["type"]]+=1;i=pmid(x["id"])
            if not i:non_numeric[x["type"]]+=1;continue
            all_ids.add(i);seen.add(i)
            if x["type"]=="RESULT":result_ids.add(i)
            if n in chosen:stop_ids.add(i)
        if seen:trial_counts["linked_numeric_id_trials"]+=1
        if n in chosen and seen:trial_counts["scientific_stop_trials_with_numeric_id"]+=1
    routes={"scientific_stop":stop_ids,"direct_result":result_ids-stop_ids,"other_linked":all_ids-stop_ids-result_ids}
    if sum(map(len,routes.values()))!=len(all_ids):raise ValueError("PMID routing overlap or loss")
    for k,v in routes.items():write(out/(k+"_ids.json"),sorted(v,key=int))
    summary={"unique_numeric_pubmed_candidates":len(all_ids),"route_counts":{k:len(v) for k,v in routes.items()},"source_reference_types":dict(ref_counts),
        "non_numeric_reference_counts":dict(non_numeric),"scientific_stop_trials":len(chosen),"trial_counts":dict(trial_counts),
        "original_stop_routes":dict(raw_routes),"revised_stop_routes":dict(revised),"changed_stop_routes":len(changed),"validated_novelty":0}
    write(out/"inventory_summary.json",summary)
    print("CLINICAL_LITERATURE_INVENTORY",json.dumps(summary,sort_keys=True),flush=True)
    return routes,summary
def check_cases(adjudication,out):
    cases=load(CASES)["appraisals"];wanted={r["nct_id"]:r for r in cases};seen={}
    if len(wanted)!=len(cases):raise ValueError("duplicate curated case")
    for r in jsonl(adjudication/"trial_origin_source_review_queue.jsonl"):
        if r["nct_id"] in wanted:seen[r["nct_id"]]=r
    if set(seen)!=set(wanted):raise ValueError("curated trial missing")
    for n,c in wanted.items():
        r=seen[n]
        if c["trial_start"]!=r["trial_start"] or c["registry_status"]!=r["status"]:raise ValueError("curated trial status/date drift "+n)
        if c["novelty_validated"] or c["mechanistic_failure_causality_validated"]:raise ValueError("unsupported validation")
        for v in c["sources"]:
            if not v["url"].startswith("https://") or not v["finding"] or not v["locator"]:raise ValueError("untraceable appraisal")
            if v["role"]=="pre_start" and not (exact_date(v["date"]) and exact_date(v["date"])<exact_date(c["trial_start"])):raise ValueError("invalid chronology")
    write(out/"curated_development_gap_appraisals.json",cases)
    return len(cases)
def collect(adjudication,out,route):
    out.mkdir(parents=True,exist_ok=True)
    source=load(adjudication/"summary.json")
    if source["trials"]!=226221:raise ValueError("unexpected source cohort; review contract")
    routes,summary=inventory(adjudication,out);summary["curated_case_count"]=check_cases(adjudication,out)
    if route=="inventory":return summary
    ids=sorted(routes[route],key=int);selected=set(ids);meta={};batch_size=150
    # Durable per-batch metadata; missing IDs are explicit unresolved, never evidence of absence.
    with (out/"pubmed_records.jsonl").open("w",encoding="utf-8") as f:
        for offset in range(0,len(ids),batch_size):
            batch=ids[offset:offset+batch_size]
            data=fetch_batch(batch,route=="scientific_stop")
            for i,r in data.items():
                if i in meta:raise ValueError("duplicate returned PMID")
                meta[i]=r;emit(f,r)
            f.flush()
            write(out/"checkpoint.json",{"route":route,"attempted":min(offset+batch_size,len(ids)),"expected":len(ids),"returned":len(meta),"complete":False})
            print("CLINICAL_PMID_BATCH",route,offset,len(meta),len(ids),flush=True)
    counts=C.Counter();link_trials=set();linked=0;unique_pairs=set()
    with (out/"trial_literature_chronology.jsonl").open("w",encoding="utf-8") as f:
        for r in jsonl(adjudication/"trial_origin_source_review_queue.jsonl"):
            for x in r["linked_literature"]:
                i=pmid(x["id"])
                if i not in selected:continue
                k=(r["nct_id"],i,x["type"])
                if k in unique_pairs:continue
                unique_pairs.add(k);link_trials.add(r["nct_id"]);linked+=1
                timing=chronology(meta.get(i),r["trial_start"]);counts[timing]+=1
                emit(f,{"nct_id":r["nct_id"],"pmid":i,"registry_reference_role":x["type"],"trial_start":r["trial_start"],
                    "recorded_publication_timing":timing,"metadata_found":i in meta,
                    "nct_in_pubmed_accession":r["nct_id"] in meta.get(i,{}).get("registered_nct_ids",[]),
                    "source_scope_and_rationale_reviewed":False})
    missing=sorted(selected-set(meta),key=int);write(out/"missing_pubmed_candidates.json",missing)
    summary.update({"route":route,"requested":len(ids),"metadata_returned":len(meta),"metadata_missing":len(missing),
        "abstract_records_present":sum(bool(x.get("abstract_sections")) for x in meta.values()),
        "trial_reference_role_links":linked,"trials_with_processed_reference":len(link_trials),"publication_timing_counts":dict(counts),
        "all_batches_attempted":True,"full_text_reviewed_by_automation":0,"validated_novelty":0})
    write(out/"summary.json",summary);write(out/"checkpoint.json",summary)
    print("CLINICAL_CHRONOLOGY",json.dumps(summary,sort_keys=True),flush=True);return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--adjudication",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--route",choices=("inventory",)+ROUTES,required=True)
    a=p.parse_args();collect(a.adjudication,a.output,a.route)
if __name__=="__main__":main()
