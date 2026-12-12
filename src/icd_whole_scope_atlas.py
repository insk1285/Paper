"""Whole ICD research atlas: distinct category, subphenotype and special tracks.

Build a source-backed query inventory for every category, not a top-N
subset. Exact counts can be reused only for the same code and query.
Child and inclusion evidence never becomes a whole-category count.
No PubMed calls or automatic mapping promotion.
"""
import argparse,collections as C,json,re
from pathlib import Path
from icd_baseline_followup import keyed,phrase
from icd_checkpoint_collect import make_tasks,digest,restore,check_resume
from icd_full_scope import grouped_queries,SPECIAL_TRACKS
from icd_full_scope_reuse import count_evidence
from icd_literal_collection import freeze as freeze_literal,restore_plan
from icd_repair_collection import freeze as freeze_repair,restore as restore_repair
from icd_mapping_expansion import historical,text_variants,RESIDUAL,COMPOSITE,REFERENCE,RESERVED
from icd_mechanism_evidence import TRACK_QUESTIONS
from icd_mesh_candidates import normalize
from icd_official_scope_review import get,mesh_concepts,candidate_anchors,exact_anchor,MESH_URL
from icd_offline_batch import inputs,O
from icd_paper_corpus import hash_text,write
from icd_precision_screen import queries as precision_queries
from icd_staged_expansion import BASE_METRICS,baseline_metric,plan_rows,plan_hash,get_state,code_gate

# These are discovery co-mentions, not endpoint definitions or claims.
SPECIAL_TERMS={
 "etiology":'("etiology"[tiab] OR "aetiology"[tiab] OR cause[tiab] OR causes[tiab])',
 "diagnosis":'(diagnosis[tiab] OR diagnostic[tiab] OR "differential diagnosis"[tiab])',
 "prognosis":'(prognosis[tiab] OR prognostic[tiab] OR outcome[tiab] OR outcomes[tiab])',
 "exposure_response":'(exposure[tiab] OR severity[tiab] OR "dose response"[tiab])',
 "repair_mechanism":'(repair[tiab] OR regeneration[tiab] OR toxicity[tiab] OR healing[tiab])',
 "functional_recovery":'(recovery[tiab] OR disability[tiab] OR sequelae[tiab])',
 "exposure_outcome":'(exposure[tiab] OR "risk factor"[tiab] OR outcome[tiab])',
 "prevention":'(prevention[tiab] OR preventive[tiab] OR intervention[tiab])',
 "risk_context":'(environment[tiab] OR socioeconomic[tiab] OR population[tiab])',
 "care_access":'("access to care"[tiab] OR "healthcare access"[tiab] OR utilization[tiab])',
 "care_outcome":'("care pathway"[tiab] OR "patient outcome"[tiab] OR outcomes[tiab])',
 "implementation":'(implementation[tiab] OR effectiveness[tiab] OR equity[tiab])',
 "definition":'(definition[tiab] OR classification[tiab] OR phenotype[tiab])',
 "surveillance":'(surveillance[tiab] OR epidemiology[tiab])',
 "outcome":'(outcome[tiab] OR outcomes[tiab] OR prognosis[tiab])',
}

def literal_base(label):
    v=text_variants(label)
    if not v:return None
    try:return phrase(v[0]["term"],"tiab")
    except ValueError:return None

def special_queries(code,track,base,snapshot):
    base_q=precision_queries({"query_base":base},snapshot)
    rows=[{"code":code,"query":base_q[m],"metrics":["precision:"+m],
           "query_sha256":hash_text(base_q[m])} for m in BASE_METRICS]
    for name,_ in TRACK_QUESTIONS[track]:
        q=base_q["2021_2025"]+" AND ("+SPECIAL_TERMS[name]+")"
        rows.append({"code":code,"query":q,"metrics":["special:"+name],"query_sha256":hash_text(q)})
    return rows

def classify(row,known,current,history,all_known,archived_hashes):
    k=(row["code"],row["query"]);h=row["query_sha256"]
    hits=history.get(k,[])
    v,status=count_evidence({"archive_matches":hits,"known_checkpoint_query":k in known},current.get(k))
    if status=="new_exact_query" and h in all_known|archived_hashes:
        status="same_query_other_scope_review"
    return {"count":v,"evidence_status":status,"historical_matches":len(hits),
            "active_plan_member":k in known,"mapping_validated":False}

def phenotype_rows(w,term_index,concepts,snapshot):
    """Keep child codes and included/excluded terms, even without a query."""
    excluded={normalize(r["text"]) for r in w["rubrics"] if r["kind"]=="exclusion"}
    excluded_refs={x for r in w["rubrics"] if r["kind"]=="exclusion" for x in r["references"]}
    rows=[]
    candidates=[("child",r["code"],r["label"],[]) for r in w["immediate_subcategories"]]
    candidates += [("inclusion",None,r["text"],r["references"]) for r in w["rubrics"] if r["kind"]=="inclusion"]
    candidates += [("exclusion",None,r["text"],r["references"]) for r in w["rubrics"] if r["kind"]=="exclusion"]
    seen=set()
    for kind,child,label,refs in candidates:
        key=(kind,child,label,tuple(sorted(refs)))
        if key in seen:continue
        seen.add(key)
        ident=w["code"]+":"+kind+":"+(child or hash_text(label+"|"+";".join(refs))[:16])
        hit=exact_anchor(label,term_index,concepts) if kind!="exclusion" else None
        base=None
        if kind=="exclusion" or normalize(label) in excluded or (child and child in excluded_refs):
            status="excluded_scope_no_query"
        elif RESERVED.fullmatch(w["label"].strip()) or RESERVED.fullmatch(label.strip()):
            status="reserved_definition_only"
        elif refs or REFERENCE.search(label) or "[" in label or "]" in label:
            status="cross_reference_or_bracket_review"
        elif RESIDUAL.search(label) or COMPOSITE.search(label) or len(normalize(label))<5:
            status="child_context_or_qualifier_review"
        elif not hit:
            status="subphenotype_concept_review"
        elif w["non_disease_or_special"]:
            status="special_track_subphenotype_review"
        else:
            base=literal_base(label)
            status="anchored_subphenotype_discovery_review" if base else "subphenotype_query_review"
        q=precision_queries({"query_base":base},snapshot)["2021_2025"] if base else None
        rows.append({"phenotype_id":ident,"parent_code":w["code"],"child_code":child,
            "kind":kind,"label":label,"references":refs,"status":status,
            "mesh_id":hit["mesh_id"] if hit else None,"concept_id":hit["concept_id"] if hit else None,
            "query":q,"query_sha256":hash_text(q) if q else None,
            "parent_equivalence_validated":False,"dispatch_authorized":False})
    return rows

def build(manifest,who,term_index,concepts,packets,scope,coverage,intelligence,special,
          tasks,done,base_rows,estate,literal,repair,history):
    labels=keyed(manifest["rows"]);p=keyed(packets);sc=keyed(scope["codes"]);cov=keyed(coverage)
    if any(set(d)!=set(labels) for d in (who,p,sc,cov)):
        raise ValueError("full scope inputs disagree")
    mapped=C.defaultdict(list)
    for row in base_rows:mapped[row["code"]].append(row)
    lit=C.defaultdict(list)
    if literal:
        for row in literal["rows"]:lit[row["code"]].append(row)
    rp=C.defaultdict(list)
    if repair:
        for row in repair["rows"]:rp[row["code"]].append(row)
    known={(r["code"],r["query"]) for r in tasks+base_rows+(literal["rows"] if literal else [])+(repair["rows"] if repair else [])}
    all_known={hash_text(q) for _,q in known};archive_hashes={hash_text(q) for _,q in history}
    current={}
    for r in list(done.values())+list(estate["records"].values())+list(estate.get("literal_records",{}).values())+list(estate.get("repair_records",{}).values()):
        k=(r["code"],r["query"])
        if k in current:raise ValueError("duplicate exact current result")
        current[k]=r
    slots=C.defaultdict(C.Counter)
    for r in intelligence["slots"]:slots[r["code"]][r["screen_status"]]+=1
    spec=C.Counter(r["code"] for r in special["questions"])
    rows=[];queries=[];phenotypes=[];chapters=C.defaultdict(C.Counter)
    for code in sorted(labels):
        w=who[code];packet=p[code];status=sc[code]["baseline_status"]
        reserved="reserved_code_no_disease_query" in packet["scope_flags"]
        is_special=w["non_disease_or_special"]
        if reserved:pool="reserved_definition_only";qrows=[]
        elif code in mapped:pool="mapped_precision_plan";qrows=mapped[code]
        elif code in lit:pool="literal_precision_plan";qrows=lit[code]
        elif packet["literal_draft"]:
            pool="special_track_draft" if is_special else "category_scope_draft"
            qrows=special_queries(code,packet["track"],packet["literal_draft"],manifest["snapshot_date"]) if is_special else grouped_queries({"code":code,"query_base":packet["literal_draft"]},manifest["snapshot_date"])
        else:pool="official_scope_definition_review";qrows=[]
        families=[];metric_counts={}
        for q in qrows:
            if q["query_sha256"]!=hash_text(q["query"]):raise ValueError("category query hash mismatch")
            row={"code":code,"scope_id":"category:"+code,"pool":pool,
                 "query":q["query"],"query_sha256":q["query_sha256"],"metrics":q["metrics"]}
            row.update(classify(row,known,current,history,all_known,archive_hashes))
            m=baseline_metric(row)
            if m:metric_counts[m]=row["count"]
            families.append(row)
        # Alternative baseline family is not merged into the category denominator.
        alternate=[]
        for q in rp.get(code,[]):
            row={"code":code,"scope_id":"repair:"+code,"pool":"repair_baseline_plan",
                 "query":q["query"],"query_sha256":q["query_sha256"],"metrics":["repair:"+q["metric"]]}
            row.update(classify(row,known,current,history,all_known,archive_hashes))
            alternate.append(row)
        child=phenotype_rows(w,term_index,concepts,manifest["snapshot_date"])
        anchors=[] if reserved else candidate_anchors(w,term_index,concepts)
        eligible=[r for r in child if r["query"]]
        row={"code":code,"label":w["label"],"chapter":w["chapter"],"parent":w["parent"],
             "track":packet["track"],"scope_flags":packet["scope_flags"],"category_pool":pool,
             "official_scope":w,"concept_anchors":anchors,
             "primary_query_rows":len(families),"repair_query_rows":len(alternate),
             "category_baseline_status":code_gate(metric_counts) if families else "no_query_scope",
             "previous_baseline_status":status,"query_evidence_counts":dict(C.Counter(r["evidence_status"] for r in families)),
             "child_or_inclusion_rows":sum(r["kind"]!="exclusion" for r in child),
             "excluded_rows":sum(r["kind"]=="exclusion" for r in child),"anchored_subphenotype_queries":len(eligible),
             "sampled_pmids":cov[code]["sampled_pmids"],"enriched_pmids":cov[code]["enriched_pmids"],
             "abstracts_available":cov[code]["abstract_available"],"research_slot_status":dict(slots[code]),
             "special_question_slots":spec[code],"mapping_validated":False,"validated_novelty":False}
        if pool in {"mapped_precision_plan","literal_precision_plan"}:action="continue_existing_precision_collection"
        elif alternate:action="continue_alternative_baseline_discovery"
        elif reserved:action="official_definition_required_no_query"
        elif is_special:action="define_special_track_population_and_endpoint"
        elif status=="technical_baseline_pass":action="review_qualified_category_precision_scope"
        elif eligible:action="review_subphenotype_discovery_separately"
        elif families:action="review_category_query_and_warning_evidence"
        else:action="resolve_official_scope"
        row["next_action"]=action
        rows.append(row);queries.extend(families+alternate);phenotypes.extend(child)
        ch=chapters[w["chapter"]];ch["codes"]+=1
        ch["codes_with_queries"]+=bool(families)
        ch["codes_with_abstracts"]+=bool(row["abstracts_available"])
        ch["codes_with_official_concept_anchor"]+=bool(anchors)
        ch["codes_with_subphenotype_query"]+=bool(eligible)
    # A shared text query is one discovery search with multiple explicit
    # scope links; never sum it into parent counts or issue duplicate requests.
    by=C.defaultdict(list)
    for r in phenotypes:
        if r["query"]:by[r["query_sha256"]].append(r)
    discovery=[]
    primary_hashes={r["query_sha256"] for r in queries}
    for h,links in sorted(by.items()):
        q=links[0]["query"]
        if any(r["query"]!=q for r in links):raise ValueError("subphenotype query collision")
        evidence="already_planned_or_historical" if h in primary_hashes|all_known|archive_hashes else "new_subphenotype_discovery_review"
        discovery.append({"query":q,"query_sha256":h,"phenotype_ids":[r["phenotype_id"] for r in links],
            "parent_codes":sorted({r["parent_code"] for r in links}),"evidence_status":evidence,
            "parent_equivalence_validated":False,"dispatch_authorized":False})
    if len(rows)!=2090 or len({r["code"] for r in rows})!=2090 or len({(r["scope_id"],r["query_sha256"]) for r in queries})!=len(queries):
        raise ValueError("full category query inventory mismatch")
    if len({r["phenotype_id"] for r in phenotypes})!=len(phenotypes):raise ValueError("duplicate phenotype identity")
    return {"summary":{"categories":len(rows),"disease_categories":sum(not r["official_scope"]["non_disease_or_special"] for r in rows),
         "special_categories":sum(r["official_scope"]["non_disease_or_special"] for r in rows),"chapters":len(chapters),
         "category_pool_counts":dict(C.Counter(r["category_pool"] for r in rows)),
         "next_action_counts":dict(C.Counter(r["next_action"] for r in rows)),
         "categories_with_primary_queries":sum(r["primary_query_rows"]>0 for r in rows),
         "category_query_rows":len(queries),"distinct_category_query_hashes":len(primary_hashes),
         "category_query_evidence_counts":dict(C.Counter(r["evidence_status"] for r in queries)),
         "categories_with_full_label_anchor":sum(any(a["basis"]=="full_category_label" for a in r["concept_anchors"]) for r in rows),
         "categories_with_any_concept_anchor":sum(bool(r["concept_anchors"]) for r in rows),
         "child_inclusion_exclusion_rows":len(phenotypes),"phenotype_kind_counts":dict(C.Counter(r["kind"] for r in phenotypes)),
         "phenotype_status_counts":dict(C.Counter(r["status"] for r in phenotypes)),
         "categories_with_subphenotype_discovery":sum(r["anchored_subphenotype_queries"]>0 for r in rows),
         "distinct_subphenotype_queries":len(discovery),"subphenotype_query_status_counts":dict(C.Counter(r["evidence_status"] for r in discovery)),
         "categories_with_abstracts":sum(r["abstracts_available"]>0 for r in rows),
         "research_slots":sum(sum(r["research_slot_status"].values()) for r in rows),
         "special_question_slots":sum(r["special_question_slots"] for r in rows),
         "validated_mappings":0,"validated_novelty":0,"new_pubmed_requests":0},
        "categories":rows,"category_queries":queries,"phenotypes":phenotypes,"subphenotype_queries":discovery,
        "chapter_progress":[{"chapter":k,**v} for k,v in sorted(chapters.items())]}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("official","review","plan","checkpoint","output"):ap.add_argument("--"+n,type=Path,required=True)
    a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    root=Path("migration/evidence");manifest,_,_,_=inputs(root)
    official=json.loads((a.official/"summary.json").read_text())
    lex=json.loads((root/O/"icd-ontology-crosswalk/out/lexical/mesh_candidates.json").read_text())
    if official["who_source_sha256"]!=manifest["source_sha256"] or official["mesh_source_sha256"]!=lex["mesh_sha256"]:
        raise ValueError("official artifact lineage mismatch")
    who=keyed(json.loads((a.official/"official_who_scope_registry.json").read_text()))
    if any(r["source_sha256"]!=manifest["source_sha256"] for r in who.values()):raise ValueError("WHO row lineage mismatch")
    raw=get(MESH_URL,100_000_000,lex["mesh_sha256"]);terms,concepts,n=mesh_concepts(raw)
    if n!=31110:raise ValueError("unexpected MeSH inventory")
    def read(name):return json.loads((a.review/name).read_text())
    tasks=make_tasks(a.plan);h=digest(tasks)
    done=restore(a.checkpoint/"checkpoint.jsonl",tasks,h)
    check_resume(json.loads((a.checkpoint/"summary.json").read_text()),tasks,h,done)
    work=a.checkpoint/"expansion"
    base_rows=plan_rows([json.loads(x) for x in (work/"query_reconciliation.jsonl").read_text().splitlines()])
    estate=get_state(work/"checkpoint.json",plan_hash(base_rows,h),base_rows)
    literal=restore_plan(work,estate,tasks,base_rows,h) or freeze_literal(root,tasks,done,base_rows,h)
    repair=restore_repair(estate,tasks,base_rows,literal,h) or freeze_repair(root,tasks,done,base_rows,literal,h)
    out=build(manifest,who,terms,concepts,read("full_scope_collection_registry.json"),read("full_scope_exact_reuse_review.json"),
        read("icd_evidence_review.json"),read("all_icd_research_intelligence.json"),read("special_scope_research_questions.json"),
        tasks,done,base_rows,estate,literal,repair,historical(root,manifest))
    out["summary"].update(source_run=48955798349,official_source_run=48963489668,who_sha256=manifest["source_sha256"],mesh_sha256=lex["mesh_sha256"])
    for key,value in out.items():write(a.output/(key+".json"),value)
    print("ICD_WHOLE_SCOPE_ATLAS",json.dumps(out["summary"],ensure_ascii=False),flush=True)
if __name__=="__main__":main()
