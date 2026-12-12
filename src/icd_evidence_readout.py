"""Offline analysis of uploaded ICD search and paper artifacts, including safe partial results."""
import argparse, collections as C, json, re
from pathlib import Path
from icd_checkpoint_collect import make_tasks,digest,restore,check_resume
from icd_staged_expansion import plan_rows,plan_hash,get_state
from icd_paper_corpus import archive_index,add_checkpoint,ARCHIVE,load_state,corpus_digest,hash_text,write
from icd_mapping_expansion import packet,historical,disposition
from icd_offline_batch import inputs,mapping,O
from icd_baseline_followup import keyed,read_json
from icd_precision_screen import queries
from icd_full_scope import SPECIAL_TRACKS
from icd_precision_gap_live import analyze,initial_data,expansion_data

BASE=("total","2016_2020","2021_2025","2026_ytd")
def diagnose(state):
    reason=state.get("stop","missing")
    message=str(state.get("source_error",""))
    http=re.search(r"\bHTTP Error (\d{3})\b",message)
    if reason not in {"source_stop","in_flight","source_reconciliation_required"}:
        category="no_paper_source_hold"
    elif state.get("source_diagnostic",{}).get("category") in {"efetch_empty_batch","efetch_duplicate_pmid","efetch_unrequested_pmid","efetch_large_partial_batch"}:category=state["source_diagnostic"]["category"]
    elif http:category="http_"+http.group(1)
    elif message=="incomplete or duplicate efetch":category="efetch_record_identity_or_completeness"
    elif message=="unexpected XML":category="unexpected_xml"
    elif message=="oversized efetch":category="response_size_limit"
    elif re.search(r"timed out|timeout",message,re.I):category="timeout"
    elif reason=="in_flight":category="interrupted_request"
    elif reason=="source_reconciliation_required":category="legacy_source_review"
    else:category="unclassified_source_error"
    return {"paper_stop":reason,"category":category,
        "automatic_retry_allowed":reason not in {"source_stop","in_flight","source_reconciliation_required"},
        "failed_batch_ids":state.get("in_flight_pmids",[]),
        "requires_source_review":reason in {"source_stop","in_flight","source_reconciliation_required"}}

def cue_counts(records,field):
    return dict(C.Counter(x for r in records for x in set(r.get(field,[]))).most_common())

def review(index,records,manifest):
    by=C.defaultdict(set)
    for pmid,r in index.items():
        for link in r["links"]:by[link["code"]].add(pmid)
    labels=keyed(manifest["rows"])
    if not set(by)<=set(labels):raise ValueError("unknown ICD scope")
    rows=[]
    for code,r in sorted(labels.items()):
        ids=by[code];rs=[records[p] for p in sorted(ids & set(records))]
        evidence=[p["pmid"] for p in rs if p.get("abstract_available") and p.get("limitation_term_cues")]
        rows.append({"code":code,"label":r["label"],"chapter":r["chapter"],
            "track":SPECIAL_TRACKS[r["chapter"]] if r["non_disease_or_special"] else "disease_mechanism_clinical",
            "sampled_pmids":len(ids),"enriched_pmids":len(rs),
            "abstract_available":sum(p["abstract_available"] for p in rs),
            "method_cues":cue_counts(rs,"method_term_cues"),
            "abstract_mechanism_cues":cue_counts(rs,"abstract_mechanism_cues"),
            "limitation_cues":cue_counts(rs,"limitation_term_cues"),"limitation_candidate_pmids":evidence,
            "validated_disease_evidence":False,"validated_novelty":False})
    priority=[]
    for pmid,p in records.items():
        if p.get("abstract_available") and (p.get("limitation_term_cues") or p.get("abstract_mechanism_cues") or p.get("method_term_cues")):
            priority.append({"pmid":pmid,"source":p["source"],"title":p["title"],"codes":sorted({l["code"] for l in index[pmid]["links"]}),
                "methods":p["method_term_cues"],"mechanisms":p["abstract_mechanism_cues"],"limitations":p["limitation_term_cues"],
                "review_status":"manual_evidence_review_required","validated_novelty":False})
    priority.sort(key=lambda r:(-bool(r["limitations"]),-len(r["methods"]),-len(r["mechanisms"]),int(r["pmid"])))
    return rows,priority

def scope_plan(root,manifest,counts,queue,original_tasks,done,expanded,index_rows):
    plan,_,_,_=mapping(root,manifest,counts)
    lex=keyed(read_json(root/O/"icd-ontology-crosswalk/out/lexical/mesh_candidates.json")["rows"])
    ont=keyed(read_json(root/O/"icd-ontology-crosswalk/results/ontology_crosswalk.json")["rows"])
    ready=keyed(plan["rows"]);audit=keyed(queue);coverage=keyed(index_rows)
    hist=historical(root,manifest)
    known={(r["code"],r["query"]) for r in original_tasks}|{(r["code"],r["query"]) for r in expanded}
    response={(r["code"],r["query"]):r for r in done.values()}
    packets=[];drafts=[]
    for r in manifest["rows"]:
        code=r["code"]
        p=packet(r,lex[code],ont[code],ready.get(code),audit[code])
        has_draft=bool(p["literal_draft"])
        status="existing_224_plan" if code in ready else "held_literal_scope_review" if has_draft else "held_no_literal_scope"
        # Separate literal drafts from validated mappings and from live collection.
        # Special tracks receive only scoped discovery drafts, never automatic omics queries.
        if code not in ready and has_draft:
            for metric,q in queries({"query_base":p["literal_draft"]},manifest["snapshot_date"]).items():
                if metric not in BASE:continue
                k=(code,q);hits=hist.get(k,[]);prior=response.get(k)
                drafts.append({"code":code,"track":p["research_track"],"metric":metric,"query":q,"query_sha256":hash_text(q),
                    "archive_matches":hits,"known_checkpoint_query":k in known,
                    "checkpoint_status":prior["status"] if prior else None,
                    "reconciliation_status":disposition(hits,k in known),
                    "dispatch_status":"hold_pending_scope_and_source_review","validated_mapping":False})
        packets.append({"code":code,"label":p["label"],"chapter":p["chapter"],"track":p["research_track"],
            "status":status,"scope_flags":p["scope_flags"],"mapping_status":p["mapping_status"],
            "literal_draft":p["literal_draft"],"baseline_decision":p["baseline_decision"],
            "sampled_pmids":coverage[code]["sampled_pmids"],"enriched_pmids":coverage[code]["enriched_pmids"],
            "validated_mapping":False,"dispatch_authorized":False})
    if len(packets)!=2090 or len({(r["code"],r["query"]) for r in drafts})!=len(drafts):raise ValueError("scope coverage mismatch")
    return packets,drafts

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",type=Path,required=True);p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--source-run",type=int,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    root=Path("migration/evidence")
    manifest,counts,_,queue=inputs(root)
    tasks=make_tasks(a.plan);h=digest(tasks);out=a.checkpoint
    c=read_json(out/"summary.json");done=restore(out/"checkpoint.jsonl",tasks,h);check_resume(c,tasks,h,done)
    e=read_json(out/"expansion/expansion_summary.json")
    expanded=plan_rows([json.loads(l) for l in (out/"expansion/query_reconciliation.jsonl").read_text().splitlines()])
    eh=plan_hash(expanded,h)
    if e["plan_sha256"]!=eh:raise ValueError("expansion plan mismatch")
    estate=get_state(out/"expansion/checkpoint.json",eh,expanded)
    if len(estate["records"])!=e["new_queries_returned"]:raise ValueError("expansion count mismatch")
    index=archive_index(read_json(ARCHIVE));add_checkpoint(index,done)
    legacy=corpus_digest(index,h)
    metrics={r["query_sha256"]:";".join(r["metrics"]) for r in expanded}
    add_checkpoint(index,{k:r|{"kind":"expansion","metric":metrics[k]} for k,r in estate["records"].items()})
    ps=read_json(out/"paper_summary.json")
    state=load_state(out/"paper_checkpoint.json",hash_text(h+":"+eh),index,legacy)
    records=state["records"]
    stored={r["pmid"]:r for r in read_json(out/"paper_index.json")}
    if stored!=index or ps["unique_pmid_index"]!=len(index) or ps["paper_records_enriched"]!=len(records):raise ValueError("paper evidence mismatch")
    derived={r["pmid"]:r for r in read_json(out/"paper_derived_evidence.json")}
    if derived!=records:raise ValueError("derived paper records mismatch")
    rows,priority=review(index,records,manifest)
    packets,drafts=scope_plan(root,manifest,counts,queue,tasks,done,expanded,rows)
    labels=keyed(manifest["rows"])
    gaps=analyze(initial_data(tasks,done),labels)
    write(a.output/"precision_gap_review.json",gaps)
    write(a.output/"icd_evidence_review.json",rows)
    write(a.output/"paper_priority_review.json",priority)
    write(a.output/"full_scope_collection_registry.json",packets)
    with (a.output/"held_full_scope_baseline_queries.jsonl").open("w",encoding="utf-8") as f:
        for r in drafts:f.write(json.dumps(r,ensure_ascii=False)+"\n")
    rs=list(records.values())
    report={"source_run":a.source_run,"new_pubmed_requests":0,"source_diagnostic":diagnose(state),
        "initial_responses":len(done),"initial_clean":c["clean"],"initial_warnings":c["warnings"],
        "initial_remaining":c["remaining"],"unique_pmids":len(index),"linked_codes":sum(r["sampled_pmids"]>0 for r in rows),
        "enriched_records":len(records),"unresolved_pmids":len(state.get("unresolved_pmids",{})),"abstracts_available":sum(r["abstract_available"] for r in rs),
        "mechanism_cue_records":sum(bool(r["abstract_mechanism_cues"]) for r in rs),
        "limitation_cue_records":sum(bool(r["limitation_term_cues"]) for r in rs),
        "method_cues":cue_counts(rs,"method_term_cues"),"mechanism_cues":cue_counts(rs,"abstract_mechanism_cues"),
        "limitation_cues":cue_counts(rs,"limitation_term_cues"),"priority_paper_candidates":len(priority),
        "priority_scope_counts":dict(C.Counter(r["status"] for r in packets)),
        "held_baseline_queries":len(drafts),"draft_reconciliation_counts":dict(C.Counter(r["reconciliation_status"] for r in drafts)),
        "held_special_queries":sum(r["track"]!="disease_mechanism_clinical" for r in drafts),
        "precision_gap_candidates":gaps["summary"]["candidate_gaps"],"validated_novelty":0,"validated_mappings":0}
    if a.source_run==48952508101:
        assert (report["initial_responses"],report["unique_pmids"],report["linked_codes"],report["enriched_records"],report["abstracts_available"])==(634,2973,69,220,127)
    write(a.output/"summary.json",report)
    print("ICD_EVIDENCE_READOUT",json.dumps(report,ensure_ascii=False))
if __name__=="__main__":main()
