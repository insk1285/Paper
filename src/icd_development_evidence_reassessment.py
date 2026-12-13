"""Clinical development evidence: distinguish study identity, source role and evolving questions.

Consumes the existing 38,935-PMID direct-result route; no new PubMed requests.
All automatic classifications are review routes rather than clinical conclusions.
"""
import argparse, collections as C, hashlib, json, re
from pathlib import Path
from icd_clinical_pipeline import load, write, GROUPS
from icd_clinical_literature_join import jsonl, emit
from icd_clinical_direct_source_review import trial_interval
from icd_clinical_chronology import pmid
from icd_integrated_gap_atlas import keyed

ROOT=Path(__file__).resolve().parents[1]/"research/icd"
POLICY=ROOT/"clinical_development_evidence_reassessment.json"
REGISTRIES=(
 ("clinical_origin_reviews.json","reviews"),
 ("clinical_balanced_origin_appraisals.json","cases"),
 ("clinical_gap_feasibility_appraisals.json","appraisals"),
 ("clinical_development_gap_appraisals.json","appraisals"),
 ("cross_disease_gap_appraisals.json","appraisals"),
 ("endotype_academic_gap_review.json","appraisals"),
 ("clinical_development_evidence_reassessment.json","appraisals"),
)
NCT=re.compile(r"\bNCT\d{8}\b",re.I)
ROLE_PATTERNS={
 "protocol_or_design":r"\b(?:study protocol|trial protocol|protocol for|design and rationale|rationale and design|study design and rationale|protocol of)\b",
 "subgroup_or_secondary":r"\b(?:subgroup analysis|post hoc|post-hoc|secondary analysis|exploratory analysis|biomarker analysis|prespecified subgroup|sub-analysis)\b",
 "extension_or_long_term":r"\b(?:open.label extension|extension study|long.term follow.up|long.term use|long.term safety|long.term efficacy)\b",
 "pooled_or_multiple_studies":r"\b(?:pooled analysis|pooled data|individual patient data meta.analysis|combined analysis)\b",
 "interim_or_run_in":r"\b(?:interim analysis|interim results|safety run.in|run.in results)\b",
}
def paper_roles(link,record):
    title=link.get("title") or ""
    types={x.casefold() for x in link.get("publication_types",[])}
    sections=record.get("abstract_sections",[])
    labels={str(s.get("label") or "").upper().strip() for s in sections}
    categories={str(s.get("category") or "").upper() for s in sections}
    text=" ".join(s.get("text","") for s in sections)
    ids={n.upper() for n in NCT.findall(title+" "+text)}|set(record.get("registered_nct_ids",[]))
    flags=[k for k,pattern in ROLE_PATTERNS.items() if re.search(pattern,title,re.I)]
    if types&{"review","systematic review","meta-analysis","editorial","comment","letter"}:
        flags.append("review_or_comment")
    if types&{"retracted publication","retraction of publication","published erratum","expression of concern"}:
        flags.append("correction_or_retraction")
    has_results=bool(labels&{"RESULT","RESULTS","FINDINGS","MAIN RESULTS"} or "RESULTS" in categories)
    design=bool(re.search(r"\b(?:randomi[sz]ed|placebo.controlled|double.blind)\b",title+" "+text,re.I) or "randomized controlled trial" in types)
    endpoint=bool(re.search(r"\b(?:primary (?:efficacy |clinical |safety )?(?:end\s?point|outcome|objective)|co.primary (?:end\s?point|outcome))\b",text,re.I))
    exact=link["nct_id"] in ids
    if not sections:route="abstract_not_available"
    elif "correction_or_retraction" in flags:route="correction_or_retraction_review"
    elif "protocol_or_design" in flags:route="protocol_or_design_not_outcome"
    elif "review_or_comment" in flags:route="review_or_comment_scope"
    elif set(flags)&{"subgroup_or_secondary","extension_or_long_term","pooled_or_multiple_studies","interim_or_run_in"}:route="secondary_extension_or_interim_review"
    elif not exact:route="no_exact_nct_in_abstract_or_accession"
    elif len(ids)>1:route="multiple_nct_attribution_review"
    elif has_results and design and endpoint:route="single_nct_structured_result_candidate"
    elif has_results:route="single_nct_results_section_scope_review"
    else:route="single_nct_unstructured_or_design_review"
    return {"route":route,"flags":sorted(set(flags)),"nct_ids":sorted(ids),"exact_nct":exact,
            "structured_results":has_results,"comparative_design_cue":design,"primary_endpoint_cue":endpoint}

def source_pmids(obj):
    if isinstance(obj,dict):
        return set().union(*(source_pmids(x) for x in obj.values())) if obj else set()
    if isinstance(obj,list):
        return set().union(*(source_pmids(x) for x in obj)) if obj else set()
    if isinstance(obj,str):
        return set(re.findall(r"pubmed\.ncbi\.nlm\.nih\.gov/([1-9]\d*)",obj))
    return set()

def reviewed_trials(row):
    ids=[]
    for k in ("nct_id","trial","source_trials"):
        v=row.get(k)
        ids.extend(v if isinstance(v,list) else [v] if isinstance(v,str) else [])
    return sorted({x for x in ids if NCT.fullmatch(x)})

def stable_hash(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,ensure_ascii=False,separators=(",",":")).encode()).hexdigest()

def build(direct,adj,digest,out):
    out.mkdir(parents=True,exist_ok=True)
    s=load(direct/"summary.json"); ds=load(digest/"summary.json")
    if s["mode"]!="abstracts" or not load(direct/"abstract_checkpoint.json")["complete"]:
        raise ValueError("incomplete acquisition")
    records=keyed(jsonl(direct/"abstract_records.jsonl"),"pmid")
    if len(records)!=s["abstract_xml_records_returned"]:raise ValueError("record count mismatch")
    if sum(bool(x["abstract_sections"]) for x in records.values())!=s["abstracts_present"]:raise ValueError("abstract count mismatch")
    paper=keyed(jsonl(digest/"paper_digests.jsonl"),"pmid")
    if len(paper)!=ds["unique_pmids"]:raise ValueError("digest inventory mismatch")
    policy=load(POLICY)
    manual={(r["pmid"],r["nct_id"]):r for r in policy["source_attributions"]}
    if len(manual)!=len(policy["source_attributions"]):raise ValueError("duplicate source attribution")
    links=C.defaultdict(dict);counts=C.Counter();post_counts=C.Counter();seen=set();manual_seen=set()
    with (out/"clinical_publication_role_review.jsonl").open("w",encoding="utf-8") as f:
        for link in jsonl(direct/"direct_clinical_source_review.jsonl"):
            n,i=link["nct_id"],link["pmid"]
            if (n,i) in seen:raise ValueError("duplicate NCT-PMID")
            seen.add((n,i));rec=records.get(i,{})
            p=paper.get(i,{})
            role=paper_roles(link,rec);counts[role["route"]]+=1
            if link["source_review_route"]=="post_start_exact_nct_primary_or_secondary_source_review":
                if not role["exact_nct"]:raise ValueError("NCT identity mismatch")
                post_counts[role["route"]]+=1
            cur=manual.get((i,n))
            if cur:
                if not role["exact_nct"] or cur["source_xml_sha256"]!=rec.get("source_xml_sha256"):
                    raise ValueError("reviewed source drift "+i)
                manual_seen.add((i,n))
            r={"nct_id":n,"pmid":i,"title":link.get("title"),"trial_group":link["trial_group"],
                "trial_start":link["trial_start"],"timing":link["publication_timing"],"original_reference_roles":link["registered_roles"],
                "original_review_route":link["source_review_route"],**role,
                "source_url":link["source_url"],"abstract_present":bool(rec.get("abstract_sections")),
                "source_xml_sha256":rec.get("source_xml_sha256"),"academic_digest_evidence_sha256":p.get("source_evidence_sha256"),
                "source_attribution":cur,"automatic_outcome_validated":False,"novelty_validated":False}
            links[n][i]=r;emit(f,r)
    if len(seen)!=s["unique_nct_pmid_links"] or len(links)!=s["trials"] or sum(post_counts.values())!=s["review_routes"]["post_start_exact_nct_primary_or_secondary_source_review"]:
        raise ValueError("link count mismatch")
    if manual_seen!=set(manual):raise ValueError("missing curated attribution")
    trial_rows={};want={n for r in policy["appraisals"] for n in reviewed_trials(r)}
    group={st:g for g,states in GROUPS.items() for st in states}
    for x in jsonl(adj/"trial_origin_source_review_queue.jsonl"):
        n=x["nct_id"]
        if n in links or n in want:
            if n in trial_rows:raise ValueError("duplicate NCT")
            trial_rows[n]=x
            if n in links:
                actual=C.defaultdict(set)
                for ref in x["linked_literature"]:
                    i=pmid(ref["id"])
                    if i in links[n]:actual[i].add(ref["type"])
                for i,r in links[n].items():
                    if actual[i]!=set(r["original_reference_roles"]) or x["trial_start"]!=r["trial_start"] or group[x["status"]]!=r["trial_group"]:
                        raise ValueError("adjudication reference provenance mismatch "+n+"/"+i)
    if (set(links)|want)-set(trial_rows):raise ValueError("missing trial source")
    for c in policy["appraisals"]:
        x=trial_rows[c["nct_id"]]
        if c["trial_start"]!=x["trial_start"] or c["registry_status"]!=x["status"]:raise ValueError("trial readback drift")
        if c["novelty_validated"] or c["research_ready"] or not c["falsifier"] or not c["existing_overlap"]:
            raise ValueError("unsupported appraisal")
        for src in c["sources"]:
            if src["role"].startswith("pre_start"):
                d=trial_interval(src["date"])
                t=trial_interval(c["trial_start"])
                if not d or not t or d[1]>=t[0]:raise ValueError("pre-start source chronology")
    trial_flags=C.Counter();coverage=set()
    with (out/"trial_development_evidence_queue.jsonl").open("w",encoding="utf-8") as f:
        for n,rr in sorted(links.items()):
            x=trial_rows[n]
            pre=[i for i,r in rr.items() if r["abstract_present"] and r["original_review_route"]=="pre_start_rationale_or_context_review"]
            post=[i for i,r in rr.items() if r["abstract_present"] and r["original_review_route"]=="post_start_exact_nct_primary_or_secondary_source_review"]
            pre_conflict=[i for i,r in rr.items() if r["abstract_present"] and r["original_review_route"]=="pre_start_result_label_conflict_review"]
            core=[i for i in post if ((rr[i]["source_attribution"] or {}).get("role")=="core_primary_result" if rr[i]["source_attribution"] else rr[i]["route"]=="single_nct_structured_result_candidate")]
            trial_flags["both_background_and_exact_post_start_abstracts"]+=bool(pre and post)
            trial_flags["both_background_and_core_result_candidates"]+=bool(pre and core)
            trial_flags["post_start_exact_nct_abstract"]+=bool(post)
            trial_flags["pre_start_background_abstract"]+=bool(pre)
            trial_flags["pre_start_result_label_conflict_abstract"]+=bool(pre_conflict)
            if pre and post:coverage.update(x["candidate_codes"])
            emit(f,{"nct_id":n,"registry_group":group[x["status"]],"candidate_codes":x["candidate_codes"],
                    "background_pmids":sorted(pre,key=int),"post_start_exact_nct_pmids":sorted(post,key=int),
                    "core_result_candidate_pmids":sorted(core,key=int),"pre_start_result_label_conflict_pmids":sorted(pre_conflict,key=int),
                    "review_required":"verify scope, historical standard care, published results, prior and competing research, and remaining scientific question",
                    "origin_causality_validated":False,"novelty_validated":False})
    reassessment=[]
    for fn,field in REGISTRIES:
        for idx,c in enumerate(load(ROOT/fn)[field]):
            ns=reviewed_trials(c);prior=source_pmids(c)
            exact=set();pre=set();unlinked=[]
            for n in ns:
                rr=links.get(n)
                if not rr:unlinked.append(n);continue
                exact.update(i for i,r in rr.items() if r["original_review_route"]=="post_start_exact_nct_primary_or_secondary_source_review" and r["abstract_present"])
                pre.update(i for i,r in rr.items() if r["original_review_route"]=="pre_start_rationale_or_context_review" and r["abstract_present"])
            new=(exact|pre)-prior
            reassessment.append({"registry":fn,"record_index":idx,"appraisal_sha256":stable_hash(c),"nct_ids":ns,
                "known_source_pmids":sorted(prior,key=int),"additional_linked_abstract_pmids":sorted(new,key=int),
                "additional_exact_post_start_pmids":sorted(exact-prior,key=int),
                "nct_ids_without_direct_route":unlinked,
                "state":"no_explicit_nct_for_this_route" if not ns else "new_source_review_required" if new else "no_new_source_in_this_route_not_no_new_evidence",
                "novelty_validated":False})
    write(out/"prior_gap_reassessment_queue.json",reassessment)
    write(out/"curated_development_appraisals.json",policy)
    summary={"source_run":ds["source_run"],"direct_route_metadata_pmids":s["metadata_pmids"],"abstracts_present":s["abstracts_present"],
       "trial_paper_links":len(seen),"trial_count":len(links),"all_link_source_role_routes":dict(counts),
       "post_start_exact_nct_source_role_routes":dict(post_counts),"trial_flags":dict(trial_flags),
       "candidate_codes_with_both_background_and_post_context":len(coverage),
       "curated_source_attribution_links":len(manual_seen),"curated_development_appraisals":len(policy["appraisals"]),
       "appraisal_records_reassessed":len(reassessment),"appraisal_records_with_additional_linked_abstracts":sum(bool(r["additional_linked_abstract_pmids"]) for r in reassessment),
       "new_pubmed_requests":0,"validated_novelty":0,"research_ready":0,
       "input_sha256":{k:hashlib.sha256((p/"summary.json").read_bytes()).hexdigest() for k,p in [("direct",direct),("adjudication",adj),("digest",digest)]}}
    write(out/"summary.json",summary);print("ICD_DEVELOPMENT_EVIDENCE_REASSESSMENT",json.dumps(summary,sort_keys=True),flush=True);return summary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("direct","adj","digest","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();build(a.direct,a.adj,a.digest,a.output)
if __name__=="__main__":main()
