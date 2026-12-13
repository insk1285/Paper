"""Route all other-linked PubMed metadata into scope-aware learning queues.

A trial's candidate ICD code is not a paper's validated disease scope. No
source is dropped for lack of mapping or date. First acquisition queue is
defined by missing academic evidence plus a singleton clinical scope, not
by a numerical quota. Existing digest abstracts and integrity flags route
separately. No efficacy, origin, novelty or scientific adequacy inference.
"""
import argparse, collections as C, hashlib, json, re, shutil, time, http.client
from pathlib import Path
from icd_clinical_direct_source_review import timing,parse_abstracts
from icd_clinical_chronology import requests

INTEGRITY={"retracted publication","retraction of publication","published erratum","expression of concern"}
def load(p):return json.loads(p.read_text(encoding="utf-8"))
def rows(p):
    with p.open(encoding="utf-8") as f:
        for l in f:yield json.loads(l)
def write(p,o):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(o,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
def emit(f,o):f.write(json.dumps(o,separators=(",",":"),ensure_ascii=False)+"\n")
def hash_file(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def keyed(seq,k):
    d={}
    for r in seq:
        if r[k] in d:raise ValueError("duplicate "+k)
        d[r[k]]=r
    return d
def classify(meta,has_digest_abstract,missing_codes,all_codes):
    if meta is None:return "metadata_missing_retry"
    if {x.casefold() for x in meta.get("publication_types",[])}&INTEGRITY:return "integrity_context_review"
    if has_digest_abstract:return "existing_digest_abstract_reuse_first"
    if missing_codes:return "acquire_singleton_missing_academic_scope"
    if all_codes:return "acquire_other_mapped_context"
    return "unmapped_or_special_scope_review"

def build(chrono,landscape,digest,routefile,out):
    out.mkdir(parents=True,exist_ok=True)
    cs=load(chrono/"summary.json")
    if cs["route"]!="other_linked" or not cs["all_batches_attempted"]:raise ValueError("incomplete source")
    wanted_list=load(chrono/"other_linked_ids.json")
    wanted=set(wanted_list)
    if len(wanted)!=len(wanted_list) or len(wanted)!=cs["requested"]:raise ValueError("inventory mismatch")
    disjoint=[set(load(chrono/(r+"_ids.json"))) for r in ("scientific_stop","direct_result")]
    if any(wanted&x for x in disjoint) or disjoint[0]&disjoint[1]:raise ValueError("cross-route duplicate")
    if len(wanted|disjoint[0]|disjoint[1])!=cs["unique_numeric_pubmed_candidates"]:raise ValueError("route loss")
    meta=keyed(rows(chrono/"pubmed_records.jsonl"),"pmid")
    if not set(meta)<=wanted or len(meta)!=cs["metadata_returned"]:raise ValueError("metadata mismatch")
    if wanted-set(meta)!=set(load(chrono/"missing_pubmed_candidates.json")):raise ValueError("missing mismatch")
    routes=keyed(rows(routefile),"code")
    if len(routes)!=1298:raise ValueError("unexpected disease scope")
    route_codes=set(routes)
    missing={c for c,r in routes.items() if r["next_route"]=="retrieve_and_scope_academic_sources"}
    # Only the currently flagged code-specific queue is prioritized. Retain ambiguous
    # associations and never infer the paper's condition directly from registration.
    papers=keyed(rows(digest/"paper_digests.jsonl"),"pmid")
    if len(papers)!=load(digest/"summary.json")["unique_pmids"]:raise ValueError("digest mismatch")
    trial={}
    linkfile=chrono/"trial_literature_chronology.jsonl"
    relevant={x["nct_id"] for x in rows(linkfile)}
    for t in rows(landscape/"trial_landscape.jsonl"):
        n=t["nct_id"]
        if n not in relevant:continue
        if n in trial:raise ValueError("duplicate trial")
        trial[n]=(tuple(sorted(set(t["candidate_codes"]))),t["scope_status"])
    if set(trial)!=relevant:raise ValueError("trial source loss")
    seen=set();link_counts=C.Counter();timing_counts=C.Counter();date_changes=C.Counter()
    all_by_pmid=C.defaultdict(set);single_missing=C.defaultdict(set);by_code=C.defaultdict(set)
    role_by_pmid=C.defaultdict(set);by_code_single=C.defaultdict(set)
    with (out/"link_scope_routes.jsonl").open("w",encoding="utf-8") as f:
        for x in rows(linkfile):
            n,i,r=x["nct_id"],x["pmid"],x["registry_reference_role"]
            k=(n,i,r)
            if k in seen or i not in wanted:raise ValueError("duplicate/unknown link")
            seen.add(k);codes,state=trial[n];disease_codes=set(codes)&route_codes
            all_by_pmid[i].update(disease_codes);role_by_pmid[i].add(r)
            for c in disease_codes:by_code[c].add(i)
            singleton=len(codes)==1 and state=="candidate_scope_review" and bool(disease_codes)
            if singleton:
                c=codes[0];by_code_single[c].add(i)
                if c in missing:single_missing[i].add(c)
            t=timing(meta.get(i,{}),x["trial_start"])
            timing_counts[t]+=1;date_changes[(x["recorded_publication_timing"],t)]+=1
            route="singleton_candidate" if singleton else "multiple_or_conflicted_candidate" if disease_codes else "unmapped_or_special"
            link_counts[route]+=1
            emit(f,{"nct_id":n,"pmid":i,"registered_role":r,"candidate_codes":list(codes),
                    "scope_route":route,"publication_timing":t,"source_scope_validated":False,"origin_validated":False})
    if len(seen)!=cs["trial_reference_role_links"] or len(relevant)!=cs["trials_with_processed_reference"]:raise ValueError("link count mismatch")
    counts=C.Counter();priority=[];priority_by_code=C.defaultdict(set)
    with (out/"paper_learning_queue.jsonl").open("w",encoding="utf-8") as f:
        for i in sorted(wanted,key=int):
            m=meta.get(i);dig=bool(papers.get(i,{}).get("abstract_available"))
            route=classify(m,dig,single_missing[i],all_by_pmid[i])
            counts[route]+=1
            if route=="acquire_singleton_missing_academic_scope":
                priority.append(i)
                for c in single_missing[i]:priority_by_code[c].add(i)
            emit(f,{"pmid":i,"title":m.get("title") if m else None,"metadata_available":m is not None,
                    "registered_roles":sorted(role_by_pmid[i]),"candidate_codes":sorted(all_by_pmid[i]),
                    "singleton_missing_academic_code_candidates":sorted(single_missing[i]),
                    "existing_digest_abstract_cue":dig,"route":route,"source_scope_validated":False,"scientific_claim_validated":False})
    write(out/"priority_abstract_ids.json",priority)
    coverage=[{"code":c,"label":routes[c]["label"],"previously_missing_academic_route":c in missing,
               "linked_pmids":len(by_code[c]),"singleton_candidate_pmids":len(by_code_single[c]),
               "priority_abstract_pmids":len(priority_by_code[c]),"validated_academic_coverage":False} for c in sorted(routes)]
    write(out/"category_source_candidates.json",coverage)
    summary={"requested":len(wanted),"metadata_returned":len(meta),"metadata_missing":len(wanted)-len(meta),
             "links":len(seen),"trials":len(relevant),"paper_routes":dict(counts),"link_scope_routes":dict(link_counts),
             "publication_timing_counts":dict(timing_counts),"timing_transitions":[{"original":a,"refined":b,"count":n} for (a,b),n in sorted(date_changes.items())],
             "previously_missing_academic_codes":len(missing),
             "missing_codes_with_any_trial_link_candidate":sum(bool(by_code[c]) for c in missing),
             "missing_codes_with_singleton_trial_link_candidate":sum(bool(by_code_single[c]) for c in missing),
             "missing_codes_with_priority_abstract_candidate":sum(bool(priority_by_code[c]) for c in missing),
             "priority_abstract_pmids":len(priority),"priority_abstracts_acquired":0,"validated_new_disease_coverage":0,
             "scientific_review_complete":False,"novelty_validated":0,
             "source_hashes":{"chronology_summary":hash_file(chrono/"summary.json"),"metadata":hash_file(chrono/"pubmed_records.jsonl"),"chronology_links":hash_file(linkfile),"landscape":hash_file(landscape/"trial_landscape.jsonl"),"digest_summary":hash_file(digest/"summary.json"),"learning_routes":hash_file(routefile)}}
    assert sum(counts.values())==len(wanted)
    write(out/"summary.json",summary)
    print(json.dumps(summary,sort_keys=True),flush=True)
    return summary

def canonical_ids_sha(ids):
    return hashlib.sha256(json.dumps(ids,separators=(",",":")).encode()).hexdigest()

def validate_resume(ids,prior,receipt):
    ck=load(prior/"checkpoint.json")
    if ck["expected"]!=len(ids) or ck["complete"] or not 0<ck["attempted"]<len(ids):
        raise ValueError("invalid resume checkpoint")
    if canonical_ids_sha(ids)!=receipt["priority_ids_canonical_sha256"]:
        raise ValueError("resume priority identity mismatch")
    for k in ("expected","attempted","returned","abstracts_present"):
        if ck[k]!=receipt[k]:raise ValueError("resume count mismatch: "+k)
    for fn,key in (("checkpoint.json","prior_checkpoint_sha256"),("abstract_records.jsonl","prior_records_sha256")):
        if hash_file(prior/fn)!=receipt[key]:raise ValueError("resume artifact hash mismatch: "+fn)
    attempted=ck["attempted"];seen=set();with_abstract=0
    for r in rows(prior/"abstract_records.jsonl"):
        i=r["pmid"]
        if i in seen or not re.fullmatch(r"[0-9a-f]{64}",r["source_xml_sha256"]):
            raise ValueError("invalid prior record")
        seen.add(i);with_abstract+=bool(r["abstract_sections"])
    if len(seen)!=ck["returned"] or with_abstract!=ck["abstracts_present"] or not seen<=set(ids[:attempted]):
        raise ValueError("resume record identity/count mismatch")
    if len(seen)!=attempted:raise ValueError("prior attempted XML gaps require separate recovery")
    return attempted,seen,with_abstract

def fetch_abstract_batch(batch):
    # IncompleteRead is an HTTPException rather than OSError and escaped
    # the existing transport retry handler. Retry only incomplete bodies,
    # with bounded backoff; all other provider errors retain their behavior.
    for attempt in range(3):
        try:return parse_abstracts(requests("efetch",batch),batch)
        except http.client.IncompleteRead:
            if attempt==2:raise
            time.sleep(5*(2**attempt))

def acquire(inventory,out,prior=None,receipt=None):
    """Resume only a verified prefix, never request already obtained IDs.
    Preserve partial data on error; no claim of scientific review."""
    out.mkdir(parents=True,exist_ok=True)
    ids=load(inventory/"priority_abstract_ids.json");s=load(inventory/"summary.json")
    if len(ids)!=len(set(ids)) or len(ids)!=s["priority_abstract_pmids"]:raise ValueError("priority identity mismatch")
    target=out/"abstract_records.jsonl"
    if target.exists():raise ValueError("refuse overwrite; preserve partial readback")
    returned=set();with_abstract=0;attempted=0
    if (prior is None)!=(receipt is None):raise ValueError("resume requires prior and receipt")
    if prior is not None:
        attempted,returned,with_abstract=validate_resume(ids,prior,load(receipt))
        shutil.copyfile(prior/"abstract_records.jsonl",target)
    initial=attempted
    provenance={"expected":len(ids),"resumed_prefix":initial,"priority_ids_canonical_sha256":canonical_ids_sha(ids),
                "source_inventory_summary_sha256":hash_file(inventory/"summary.json"),
                "resume_receipt_sha256":hash_file(receipt) if receipt else None}
    def checkpoint(complete=False):
        write(out/"checkpoint.json",{**provenance,"attempted":attempted,"returned":len(returned),"abstracts_present":with_abstract,"complete":complete})
    checkpoint()
    with target.open("a",encoding="utf-8",newline="\n") as f:
        for offset in range(initial,len(ids),75):
            batch=ids[offset:offset+75]
            got=fetch_abstract_batch(batch)
            if returned&set(got):raise ValueError("duplicate returned PMID")
            for i,r in got.items():
                returned.add(i);with_abstract+=bool(r["abstract_sections"])
                emit(f,r)
            f.flush();attempted+=len(batch)
            checkpoint()
            print("PRIORITY_ABSTRACT_BATCH",attempted,len(returned),with_abstract,len(ids),flush=True)
    write(out/"missing_pmids.json",sorted(set(ids)-returned,key=int))
    summary={**provenance,"attempted":attempted,"returned":len(returned),"abstracts_present":with_abstract,"xml_missing":len(ids)-len(returned),"xml_without_abstract":len(returned)-with_abstract,"complete":True,"source_priority_ids_sha256":hash_file(inventory/"priority_abstract_ids.json"),"scientific_scope_reviewed":0,"full_text_reviewed":0,"validated_novelty":0}
    write(out/"checkpoint.json",summary);write(out/"summary.json",summary)
    print(json.dumps(summary,sort_keys=True),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="mode",required=True)
    b=sub.add_parser("inventory")
    for n in ("chronology","landscape","digest","learning-routes","output"):b.add_argument("--"+n,type=Path,required=True)
    b=sub.add_parser("acquire")
    for n in ("inventory","output"):b.add_argument("--"+n,type=Path,required=True)
    b.add_argument("--prior",type=Path);b.add_argument("--receipt",type=Path)
    a=p.parse_args()
    if a.mode=="inventory":build(a.chronology,a.landscape,a.digest,a.learning_routes,a.output)
    else:acquire(a.inventory,a.output,a.prior,a.receipt)
