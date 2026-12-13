"""All-code ICD research registry. Planning only; no network or gate promotion."""
import collections as C
import hashlib
import json
from icd_baseline_followup import keyed, integer, read_csv, read_json, write_csv
from icd_literature_screen import TECH
from icd_precision_screen import queries as precision_queries
from icd_question_counts import QUESTIONS, queries as question_queries
import icd_scope

SPECIAL_TRACKS={
    "XVIII":"symptom_phenotype",
    "XIX":"injury_poisoning_sequelae",
    "XX":"external_cause_prevention_exposure",
    "XXI":"health_status_services",
    "XXII":"special_purpose_scope_review",
}
METHODS=tuple(k for k in TECH if k!="clinical_trial")

def scope_rows(manifest,plan,review,ordered,audit_queue):
    original=keyed(manifest["rows"]);ready=keyed(plan["rows"])
    rv=keyed(review);audit=keyed(audit_queue);ranks=keyed(ordered)
    if set(original)!=set(rv) or set(original)!=set(audit) or set(ready)!=set(ranks) or not set(ready)<=set(original):
        raise ValueError("scope inventory mismatch")
    rows=[]
    for r in sorted(original.values(),key=lambda x:(x["code"] not in ranks,ranks.get(x["code"],{}).get("rank",0),x["code"])):
        # Scope v2: COVID-19 group in disease track, empty placeholders outside every denominator.
        c=r["code"];placeholder=icd_scope.is_placeholder(r);special=icd_scope.is_special(r)
        if (special or placeholder) and c in ready:raise ValueError("special mapping needs separate review")
        track=SPECIAL_TRACKS[r["chapter"]] if special or placeholder else "disease_mechanism_clinical"
        status=("placeholder_excluded" if placeholder else "special_scope_review" if special else
                "provisional_query_ready" if c in ready else "mapping_review_required")
        rows.append({"work_order":len(rows)+1,"code":c,"label":icd_scope.search_label(r),"who_label":r["label"],
            "scope_version":icd_scope.SCOPE_VERSION,"in_denominator":not placeholder,"chapter":r["chapter"],
            "block":r.get("parent"),"research_track":track,"scope_status":status,
            "baseline_decision":audit[c]["decision"],"mapping_status":rv[c]["mapping_status"],
            "query_base":ready[c]["query_base"] if c in ready else None,
            "applicability_review_required":True,"mapping_validated":False,
            "dataset_access_verified":False,"novelty_validated":False})
    return rows

def grouped_queries(row,snapshot):
    groups=C.defaultdict(list)
    for family,qs in (("precision",precision_queries(row,snapshot)),("question",question_queries(row))):
        for name,query in qs.items():groups[query].append(family+":"+name)
    return [{"code":row["code"],"query":q,"metrics":sorted(v),
             "query_sha256":hashlib.sha256(q.encode()).hexdigest(),"snapshot_date":snapshot,
             "mapping_validated":False,"dispatch_status":"hold_pending_checkpoint_reconciliation"}
            for q,v in sorted(groups.items())]

def save_csv(out,name,rows):
    if not rows:raise ValueError("empty registry: "+name)
    write_csv(out/name,rows,list(rows[0]))

def run_full_scope(manifest,plan,review,ordered,queue,root,out,gap_types):
    rows=scope_rows(manifest,plan,review,ordered,queue);ready=keyed(plan["rows"])
    archive=read_json(root/"48365495817/icd-archived-review/archived_review.json")
    qcomparisons={(r["code"],r["question"]):r for r in archive["question_comparisons"]}
    qpilot={(r["code"],r["question"]):r for r in read_csv(root/"48262035004/icd-question-results/question_counts.csv")}
    pilot=keyed(read_csv(root/"48261013954/icd-results/icd_pubmed_counts.csv"))
    techgaps={(r["code"],r["technology"]) for r in archive["technology_gaps"]}
    if set(gap_types)!=set(QUESTIONS):raise ValueError("question taxonomy mismatch")
    allq=[];allt=[];nqueries=0;aliases=0;exact=set()
    with (out/"provisional_exact_query_plan.jsonl").open("w",encoding="utf-8") as f:
        for row in rows:
            if not row["in_denominator"]:continue
            c=row["code"];p=pilot.get(c);mapped=ready.get(c)
            info={"code":c,"chapter":row["chapter"],"track":row["research_track"],"scope_status":row["scope_status"]}
            hold={"applicability_status":"review_required","scientific_status":"hold","mapping_validated":False,"novelty_validated":False}
            for name in QUESTIONS:
                a=qcomparisons.get((c,name))
                status=a["status"] if a else "hold_invalid_or_missing" if (c,name) in qpilot else "not_evaluated"
                allq.append({**info,"question":name,"gap_type":gap_types[name],"archived_screen_status":status,
                    "archived_observed":a["observed"] if a else None,**hold})
            clean=bool(p and integer(p,"warning_queries")==0 and integer(p,"missing_or_error_queries")==0)
            for name in METHODS:
                n=integer(p,"tech_"+name) if clean else None;total=integer(p,"total") if clean else None
                if n is None or total is None or n>total:n=total=None
                allt.append({**info,"technology":name,"archived_lifetime_count":n,"archived_lifetime_total":total,
                    "archived_pilot_gap":(c,name) in techgaps,**hold})
            if mapped:
                for q in grouped_queries(mapped,plan["snapshot_date"]):
                    f.write(json.dumps(q,ensure_ascii=False)+"\n")
                    nqueries+=1;aliases+=len(q["metrics"]);exact.add(q["query_sha256"])
    save_csv(out,"all_icd_research_queue.csv",rows)
    save_csv(out,"all_icd_question_registry.csv",allq)
    save_csv(out,"all_icd_technology_registry.csv",allt)
    bychapter=[]
    for ch in sorted({r["chapter"] for r in rows}):
        part=[r for r in rows if r["chapter"]==ch];status=C.Counter(r["scope_status"] for r in part)
        bychapter.append({"chapter":ch,"categories":len(part),"provisional_query_ready":status["provisional_query_ready"],
            "mapping_review_required":status["mapping_review_required"],"special_scope_review":status["special_scope_review"],
            "placeholder_excluded":status["placeholder_excluded"],
            "question_slots":sum(r["in_denominator"] for r in part)*len(QUESTIONS),
            "technology_slots":sum(r["in_denominator"] for r in part)*len(METHODS)})
    save_csv(out,"full_scope_chapter_progress.csv",bychapter)
    (out/"provisional_mapping_manifest.json").write_text(json.dumps({**plan,
        "note":"All available provisional mappings. Non-executing plan; reconcile prior requests before dispatch."},ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    active=sum(r["in_denominator"] for r in rows)
    assert len(rows)==2090 and active==icd_scope.EXPECTED_COUNTS["active"]
    assert len(allq)==active*len(QUESTIONS) and len(allt)==active*len(METHODS)
    assert len({(r["code"],r["question"]) for r in allq})==len(allq)
    assert len({(r["code"],r["technology"]) for r in allt})==len(allt)
    return {"requested":len(manifest["rows"]),"selected":len(rows),"scope_version":icd_scope.SCOPE_VERSION,
        "active_categories":active,"mapping_candidates":len(ready),
        "scope_counts":dict(C.Counter(r["scope_status"] for r in rows)),
        "track_counts":dict(C.Counter(r["research_track"] for r in rows)),
        "chapter_counts":dict(C.Counter(r["chapter"] for r in rows)),
        "question_types":len(QUESTIONS),"question_registry_rows":len(allq),
        "technology_types":len(METHODS),"technology_registry_rows":len(allt),
        "provisional_exact_query_records":nqueries,"metric_aliases":aliases,"distinct_query_hashes":len(exact),
        "archived_question_comparisons":sum(r["archived_screen_status"] not in ("not_evaluated","hold_invalid_or_missing") for r in allq),
        "archived_technology_counts":sum(r["archived_lifetime_count"] is not None for r in allt),
        "mapping_validated":0,"live_queries_started":0}
