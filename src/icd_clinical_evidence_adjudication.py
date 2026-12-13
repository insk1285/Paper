"""Source-level reconciliation and qualitative clinical gap review queues.

The outputs are evidence routes, not adjudicated efficacy failures, causal claims,
private development decisions, or novelty determinations.
"""
import argparse, collections as C, datetime as dt, hashlib, itertools, json, re
from pathlib import Path
from urllib.parse import urlsplit
from icd_clinical_pipeline import GROUPS, load, write
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_mechanism_landscape import BASE, RELEASE, fetch

REPORT_FIELDS=["id","clinicalStage","origin","type","source","provider","drugs","diseases",
 "trialLiterature","trialSponsor","qualityControls","trialOverallStatus","trialWhyStopped",
 "trialStopReasonCategories","url","trialStartDate","trialPrimaryPurpose","trialNumberOfArms",
 "trialOfficialTitle","trialStudyType"]
RULES={
 "efficacy_explicit":r"\b(?:lack of efficacy|insufficient efficacy|failed to (?:meet|achieve) (?:the )?(?:primary |efficacy )?endpoint|futility|no (?:clinical )?benefit|lack of (?:clinical )?response)\b",
 "safety_explicit":r"\b(?:unacceptable toxicity|dose.limiting toxicit\w*|safety concerns?|safety issue\w*|adverse events?|toxicity concerns?)\b",
 "recruitment":r"\b(?:slow|poor|low|insufficient|inadequate|lack of|difficulty (?:with|in))\s+(?:patient\s+)?(?:recruit\w*|enrol\w*|accrual)\b|\b(?:recruit\w*|enrol\w*|accrual)\s+(?:difficulty|challenges?|issues?|failure)\b",
 "business_funding":r"\b(?:business decision|strategic decision|portfolio (?:decision|priorit\w*)|lack of funding|funding (?:withdrawn|unavailable)|financial reasons?|financial futility|commercial reasons?|commercial futility|funding futility)\b",
 "positive_or_endpoint_met":r"\b(?:primary endpoint (?:was |has been )?met|study objectives (?:were |have been )?achieved|early success|efficacy demonstrated)\b",
 "other_study":r"\b(?:another study|alternative study|replacement study|merged (?:with|into))\b",
 "regulatory":r"\b(?:clinical hold|regulatory decision|FDA hold|IRB decision)\b",
 "supply":r"\b(?:drug supply|product supply|manufacturing (?:issue|problem|delay))\b",
 "operational":r"\b(?:site closure|protocol amendment|logistic\w*|operational reasons?|COVID.19|pandemic)\b",
}
NEGATION=r"\b(?:no|not|never|without|unrelated to|not due to|not related to|not because of|absence of)\b"
def stop_review(reason):
    if not reason or not reason.strip():
        return {"route":"missing_reported_reason","positive_cues":[],"negated_or_uncertain_cues":[]}
    pos=[];unc=[]
    for kind,pattern in RULES.items():
        for m in re.finditer(pattern,reason,re.I):
            before=reason[max(0,m.start()-75):m.start()]
            if kind=="efficacy_explicit" and m.group().casefold()=="futility" and re.search(r"\b(?:financial|commercial|funding|business|recruitment|enrollment|enrolment|operational)\s*$",before,re.I):
                continue
            after=reason[m.end():m.end()+55]
            clause=re.split(r"[.;\n]|\bbut\b|\bhowever\b",before,flags=re.I)[-1]
            # Suppress negated mentions; 'no benefit' is itself an explicit negative endpoint cue.
            neg=bool(re.search(NEGATION,clause,re.I) or re.search(r"^\s*(?:were |was |are |is )?not\b",after,re.I))
            row={"category":kind,"match":m.group(),"excerpt":reason[max(0,m.start()-60):m.end()+60]}
            (unc if neg else pos).append(row)
    kinds={x["category"] for x in pos}
    if unc:route="negation_or_mixed_context_review"
    elif len(kinds)>1:route="multiple_reported_reason_cues_review"
    elif kinds&{"efficacy_explicit","safety_explicit"}:route="explicit_scientific_stop_cue_review"
    elif kinds:route="explicit_other_stop_cue_review"
    else:route="ambiguous_reported_reason_review"
    return {"route":route,"positive_cues":pos,"negated_or_uncertain_cues":unc}
def nct_from_report(r):
    u=urlsplit(r.get("url") or "")
    if r.get("origin")!="CLINICAL_TRIAL" or r.get("source")!="ClinicalTrials.gov" or u.scheme not in {"https","http"} or (u.hostname or "").lower() not in {"clinicaltrials.gov","www.clinicaltrials.gov"}:
        return None
    ids=set(re.findall(r"\bNCT\d{8}\b",u.path+"?"+u.query,re.I))
    return next(iter(ids)).upper() if len(ids)==1 else None
def ids(rows,key):return sorted({r[key] for r in (rows or []) if r.get(key)})
def normalize_status(s):return re.sub(r"[^A-Z0-9]+","_",(s or "").upper()).strip("_")
def exact_date(s):
    if not isinstance(s,str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}",s):return None
    try:return dt.date.fromisoformat(s)
    except ValueError:return None
def report_compact(r):
    result={k:r[k] for k in REPORT_FIELDS if k!="trialStartDate"}
    result["trialStartDate"]=r["trialStartDate"].isoformat() if r["trialStartDate"] else None
    return result
def get_reports(root):
    import pyarrow.parquet as pq
    root.mkdir(parents=True,exist_ok=True);url=BASE+"clinical_report/00000000.parquet";p=root/"00000000.parquet"
    if not p.exists():
        temp=p.with_suffix(".tmp")
        with fetch(url) as src,temp.open("wb") as dst:
            for b in iter(lambda:src.read(1024*1024),b""):dst.write(b)
        temp.replace(p)
    f=pq.ParquetFile(p)
    if not set(REPORT_FIELDS)<=set(f.schema_arrow.names):raise ValueError("report schema mismatch")
    provenance={"url":url,"release":RELEASE,"rows":f.metadata.num_rows,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
    return f,provenance
def report_relation(t,r):
    ds=set(ids(r["drugs"],"drugId"));es=set(ids(r["diseases"],"diseaseId"))
    td=set(t["experimental_arm_drug_name_candidates"])
    te={d for c in t["new_ontology_context"] for d in c["disease_ids"]}
    both_d=ds&td;both_e=es&te
    # A shared report with multiple drugs/conditions is not a validated allocation.
    singleton=(r["type"]=="INDICATION" and len(r["drugs"] or [])==len(r["diseases"] or [])==1
        and len(ds)==len(es)==len(both_d)==len(both_e)==1 and not r["qualityControls"])
    return {"report_id":r["id"],"report_url":r["url"],"report_status":r["trialOverallStatus"],
     "report_quality_controls":r["qualityControls"],"source_drugs":sorted(ds),"source_diseases":sorted(es),
     "shared_arm_drug_ids":sorted(both_d),"shared_condition_ids":sorted(both_e),
     "singleton_pair_context":singleton,"status_differs":bool(r["trialOverallStatus"] and normalize_status(r["trialOverallStatus"])!=t["status"]),
     "report_stop_categories":r["trialStopReasonCategories"],"trial_literature":r["trialLiterature"] or [],
     "report_stage":r["clinicalStage"],"primary_purpose":r["trialPrimaryPurpose"]}
def pubmed_query(drug,condition,before):
    # Use a literal safe term; start-day publications are not pre-start evidence.
    if not exact_date(before) or exact_date(before)<=dt.date(1900,1,1):return None
    terms=[re.sub(r'["\[\]\x00-\x1f]',' ',x).strip() for x in (drug,condition)]
    if not all(terms):return None
    end=(exact_date(before)-dt.timedelta(days=1)).strftime("%Y/%m/%d")
    return f'("{terms[0]}"[tiab] AND "{terms[1]}"[tiab]) AND ("1900/01/01"[dp] : "{end}"[dp])'
def build(synthesis,landscape,root,out):
    s=load(synthesis/"summary.json");l=load(landscape/"summary.json")
    if not s["clinical_complete_census"] or s["clinical_unique_trials"]!=l["trials"] or str(s["clinical_actions_run_id"])!=str(l["source_synthesis"]):
        raise ValueError("clinical source mismatch")
    out.mkdir(parents=True,exist_ok=True)
    drug={x["id"]:x for x in load(landscape/"drug_mechanism_registry.json")}
    cands=load(synthesis/"candidate_clinical_gap_context.json")
    need_codes={x["code"] for x in cands}
    if len({(x["code"],x["research_type"]) for x in cands})!=len(cands):raise ValueError("duplicate research candidate")
    reports,pv=get_reports(root)
    by_nct=C.defaultdict(list); source_rows=C.Counter();seen_r=set()
    for b in reports.iter_batches(columns=REPORT_FIELDS,batch_size=4096):
        for r in b.to_pylist():
            source_rows[r["origin"]]+=1
            n=nct_from_report(r)
            if not n:continue
            if r["id"] in seen_r:raise ValueError("duplicate clinical report")
            seen_r.add(r["id"]);by_nct[n].append(report_compact(r))
    print("REPORT_INDEX",pv["rows"],len(by_nct),len(seen_r),flush=True)
    seen=set();stats=C.Counter();stop_routes=C.Counter();stop_kinds=C.Counter();stop_source_categories=C.Counter()
    by_pair=C.defaultdict(list);by_code=C.defaultdict(C.Counter);code_pairs=C.defaultdict(set)
    group_map={st:g for g,states in GROUPS.items() for st in states}
    with (out/"clinical_source_links.jsonl").open("w",encoding="utf-8") as refs, (out/"stop_reason_review_queue.jsonl").open("w",encoding="utf-8") as sf, (out/"trial_origin_source_review_queue.jsonl").open("w",encoding="utf-8") as oq:
        for a,b in itertools.zip_longest(jsonl(synthesis/"trial_gap_review_queue.jsonl"),jsonl(landscape/"trial_landscape.jsonl")):
            if a is None or b is None or a["nct_id"]!=b["nct_id"] or a["status"]!=b["status"] or a["evidence_context_sha256"]!=b["trial_context_sha256"]:
                raise ValueError("trial order or provenance mismatch")
            n=a["nct_id"]
            if n in seen:raise ValueError("duplicate NCT")
            seen.add(n);g=group_map[a["status"]];rs=by_nct.get(n,[])
            rel=[report_relation(b,r) for r in rs]; singleton=any(x["singleton_pair_context"] for x in rel)
            stats["exact_nct_linked"]+=bool(rs);stats["exact_nct_report_rows"]+=len(rs)
            stats["singleton_pair_context"]+=singleton
            stats["source_status_disagreement_trials"]+=any(x["status_differs"] for x in rel)
            literature=[{"report_id":x["report_id"],**y} for x in rel for y in x["trial_literature"]]
            stats["trials_with_source_literature_refs"]+=bool(literature)
            stats["source_literature_reference_rows"]+=len(literature)
            if rs:
                emit(refs,{"nct_id":n,"registry_status":a["status"],"registry_start":a["trial_start"],"report_relations":rel,
                  "clinical_report_records":rs,"source_scope_validated":False,"literature_dates_verified":False})
            stop=None
            if g=="stopped":
                stop=stop_review(a["reported_stop_reason"]);stop_routes[stop["route"]]+=1
                stop_kinds.update({x["category"] for x in stop["positive_cues"]})
                src_categories=sorted({x for r in rs for x in (r["trialStopReasonCategories"] or [])})
                stop_source_categories.update(src_categories)
                reason_diff=any(r["trialWhyStopped"] and (r["trialWhyStopped"] or "").strip()!=(a["reported_stop_reason"] or "").strip() for r in rs)
                stats["stopped_exact_nct_linked"]+=bool(rs)
                stats["stopped_with_external_classification"]+=bool(src_categories)
                stats["stopped_reason_text_disagreement"]+=reason_diff
                emit(sf,{"nct_id":n,"status":a["status"],"reason":a["reported_stop_reason"],**stop,
                    "external_model_categories_not_ground_truth":src_categories,"source_reason_differs":reason_diff,
                    "results_posted":a["results_posted"],"candidate_codes":b["candidate_codes"],"drug_candidates":b["experimental_arm_drug_name_candidates"],
                    "review_required":True,"efficacy_failure_validated":False})
            cond_names={i:c["condition"] for c in b["new_ontology_context"] for i in c["disease_ids"]}
            pair_rows=[]
            for p in b["direct_source_indication_pair_candidates"]:
                d,e=p["drug_id"],p["disease_id"]
                if d not in drug or e not in cond_names:raise ValueError("pair provenance missing")
                stronger=any(x["singleton_pair_context"] and d in x["shared_arm_drug_ids"] and e in x["shared_condition_ids"] for x in rel)
                pair_rows.append({"drug_id":d,"disease_id":e,"singleton_nct_report_context":stronger,
                    "pre_start_pubmed_query":pubmed_query(drug[d]["name"],cond_names[e],a["trial_start"])})
                by_pair[d,e].append({"nct_id":n,"status_group":g,"phases":a["phase"],"start_date":a["trial_start"],
                    "lead_sponsor":a["lead_sponsor"],"industry_roles":a["reported_industry_roles"],
                    "condition_label":cond_names[e],"singleton_nct_report_context":stronger})
                for c in {z["code"] for context in b["new_ontology_context"] for z in context["code_candidates"] if z["disease_id"]==e}:
                    if c in need_codes:code_pairs[c].add((d,e))
            for c in b["candidate_codes"]:
                if c in need_codes:
                    by_code[c][g]+=1;by_code[c]["exact_nct_source_context"]+=bool(rs)
                    by_code[c]["singleton_nct_source_context"]+=singleton
                    by_code[c]["scientific_stop_review_context"]+=bool(stop and stop["route"]=="explicit_scientific_stop_cue_review")
                    by_code[c]["multi_code_context"]+=len(b["candidate_codes"])>1
            tasks=list(a["review_requirements"])
            if not exact_date(a["trial_start"]):tasks.append("resolve_trial_start_date")
            if rs:tasks.append("review_exact_nct_report_provenance_and_scope")
            if literature:tasks.append("date_and_appraise_registered_literature_before_after_start")
            if not pair_rows:tasks.append("resolve_asset_indication_identity_before_mechanism_search")
            if stop:tasks.append(stop["route"])
            emit(oq,{"nct_id":n,"trial_start":a["trial_start"],"status":a["status"],"candidate_codes":b["candidate_codes"],
                "reported_industry_roles":a["reported_industry_roles"],"pair_context":pair_rows,
                "origin_evidence_status":a["origin_evidence_status"],"linked_literature":literature,
                "review_requirements":sorted(set(tasks)),"evidence_context_sha256":a["evidence_context_sha256"],
                "origin_causality_validated":False,"novelty_validated":False})
    if len(seen)!=s["clinical_unique_trials"]:raise ValueError("trial count mismatch")
    pair_stats=C.Counter()
    with (out/"asset_indication_competition_history.jsonl").open("w",encoding="utf-8") as f:
        for (d,e),rows in sorted(by_pair.items()):
            if len({r["nct_id"] for r in rows})!=len(rows):raise ValueError("duplicate pair trial")
            rows.sort(key=lambda r:(r["start_date"] or "9999",r["nct_id"]))
            dated=[r for r in rows if exact_date(r["start_date"])]
            active=[r for r in rows if r["status_group"]=="active"]
            sponsors=sorted({x["name"] for r in active for x in r["industry_roles"] if x.get("name")})
            pair_stats["pairs_with_active_context"]+=bool(active)
            pair_stats["pairs_with_multiple_active_industry_names"]+=len(sponsors)>1
            pair_stats["pairs_with_singleton_nct_source_context"]+=any(r["singleton_nct_report_context"] for r in rows)
            pair_stats["pairs_with_earlier_registered_trial_context"]+=len({r["start_date"] for r in dated})>1
            emit(f,{"drug_id":d,"drug_name":drug[d]["name"],"disease_id":e,"registered_trial_context":rows,
                "status_counts":dict(C.Counter(r["status_group"] for r in rows)),"active_industry_names":sponsors,
                "earliest_observed_registry_start":dated[0]["start_date"] if dated else None,
                "source_mechanisms":drug[d]["mechanisms"],"same_asset_competitor_or_owner_validated":False,
                "chronology_is_not_development_rationale":True})
    candidate_rows=[]
    for x in cands:
        c=x["code"];candidate_rows.append({**x,"expanded_clinical_context_counts":dict(by_code[c]),
            "asset_indication_pair_context":[{"drug_id":d,"disease_id":e} for d,e in sorted(code_pairs[c])],
            "clinical_overlap_status":"question_specific_source_review_required",
            "novelty_validated":False,"research_ready":False})
    write(out/"research_candidate_clinical_review.json",candidate_rows)
    summary={"trials":len(seen),"source_report_provenance":pv,"report_origin_counts":dict(source_rows),
        "nct_ids_in_source":len(by_nct),**dict(stats),"stop_review_routes":dict(stop_routes),
        "positive_stop_cues_nonexclusive":dict(stop_kinds),"external_stop_categories_nonexclusive":dict(stop_source_categories),
        "asset_indication_pairs":len(by_pair),**dict(pair_stats),"research_candidate_rows":len(candidate_rows),
        "candidates_with_pair_context":sum(bool(r["asset_indication_pair_context"]) for r in candidate_rows),
        "candidates_with_singleton_source_context":sum(bool(r["expanded_clinical_context_counts"].get("singleton_nct_source_context")) for r in candidate_rows),
        "source_reviews_completed_by_automation":0,"validated_clinical_failures":0,"validated_novelty":0,"research_ready":0}
    write(out/"summary.json",summary)
    print("ICD_CLINICAL_EVIDENCE_ADJUDICATION",json.dumps(summary,sort_keys=True),flush=True)
    return summary
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("synthesis","landscape","reports","output"):p.add_argument("--"+x,type=Path,required=True)
    a=p.parse_args();build(a.synthesis,a.landscape,a.reports,a.output)
if __name__=="__main__":main()
