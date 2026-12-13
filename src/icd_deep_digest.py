"""Second-pass comparison of saved ICD evidence. Co-occurrence is a review lead, not a shared mechanism."""
import argparse, collections as C, itertools, json
from pathlib import Path

ANCHORS={"literal_title_anchor_review","exact_mesh_anchor_review","reference_scheme_disease_title_review","source_reviewed_study_scope"}
CORE={"gwas","mr","proteomics","metabolomics","single_cell","spatial","transcriptomics","multiomics"}
MIN_PMIDS=2
def read(p):return json.loads(p.read_text(encoding="utf-8"))
def write(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
def sortids(ps):return sorted(ps,key=int)
def source(p):return "https://pubmed.ncbi.nlm.nih.gov/"+p+"/"

def exclusive(a,b):
    return a-b,b-a
def eligible_pair(a,b):
    x,y=exclusive(a,b)
    return (x,y) if len(x)>=MIN_PMIDS and len(y)>=MIN_PMIDS else None

def excluded_scope(review,code):
    for key,reason in (("adjacent_not_equivalent_codes","adjacent_phenotype_not_equivalent"),
        ("nonprimary_context_codes","nonprimary_disease_context"),
        ("protocol_only_codes","protocol_without_reported_outcome")):
        if code in review.get(key,[]):return reason
    return None

def build(digest,review_path):
    s=read(digest/"summary.json")
    papers={}
    with (digest/"paper_digests.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r=json.loads(line);p=r["pmid"]
            if p in papers:raise ValueError("duplicate PMID")
            papers[p]=r
    cats={r["code"]:r for r in read(digest/"category_digests.json")}
    candidates=read(digest/"candidate_digests.json")
    if len(papers)!=s["unique_pmids"] or len(cats)!=s["categories_total"] or len(candidates)!=s["candidate_digests"]:
        raise ValueError("digest identity mismatch")
    reviewed=read(review_path)
    reviewed_by={r["pmid"]:r for r in reviewed["studies"]}
    if len(reviewed_by)!=len(reviewed["studies"]):raise ValueError("duplicate source review")
    # Keep original source-reviewed supplemental scope separate from query links.
    # Never count a paper for an acute phenotype from a curated adjacent phenotype.
    groups=C.defaultdict(set)
    all_anchored=C.defaultdict(set)
    co=C.defaultdict(set)
    adjacent=[]
    for p,r in papers.items():
        if r["status"]!="abstract_cues_digested":continue
        for c in r["codes"]:
            if c not in cats or cats[c]["track"]!="disease_mechanism_clinical" or r["scope_status_by_code"].get(c) not in ANCHORS:continue
            review=reviewed_by.get(p,{})
            reason=excluded_scope(review,c)
            if reason:
                adjacent.append({"pmid":p,"code":c,"reason":reason})
                continue
            all_anchored[c].add(p)
            for m in set(r["mechanism_cues"]):
                groups[(c,m)].add(p)
                for t in set(r["method_cues"])&CORE:co[(c,m,t)].add(p)
    bymechanism=C.defaultdict(list)
    for (c,m),ps in groups.items():
        if len(ps)>=MIN_PMIDS:bymechanism[m].append(c)
    profiles=[]
    for (c,m),ps in sorted(groups.items()):
        if len(ps)<MIN_PMIDS:continue
        profiles.append({"code":c,"label":cats[c]["label"],"mechanism_cue":m,"cue_pmids":sortids(ps),
            "sampled_anchored_abstracts":len(all_anchored[c]),
            "method_cooccurrence":[{"method_cue":t,"pmids":sortids(co[(c,m,t)])} for t in sorted(CORE) if co[(c,m,t)]],
            "validated_shared_mechanism":False})
    pairs=[]
    for m,codes in sorted(bymechanism.items()):
        for a,b in itertools.combinations(sorted(codes),2):
            ap,bp=groups[(a,m)],groups[(b,m)]
            # exclude papers linked to both diseases, even if the second disease
            # had a different cue profile or no recognized anchor.
            x={p for p in ap if b not in papers[p]["scope_status_by_code"]}
            y={p for p in bp if a not in papers[p]["scope_status_by_code"]}
            v=eligible_pair(x,y)
            if not v:continue
            x,y=v
            pairs.append({"code_a":a,"code_b":b,"mechanism_cue":m,"same_chapter":cats[a]["chapter"]==cats[b]["chapter"],
                "a_exclusive_pmid_count":len(x),"b_exclusive_pmid_count":len(y),"a_example_pmids":sortids(x)[:5],"b_example_pmids":sortids(y)[:5],
                "a_method_cooccurrences":{t:len(co[(a,m,t)]&x) for t in sorted(CORE) if co[(a,m,t)]&x},
                "b_method_cooccurrences":{t:len(co[(b,m,t)]&y) for t in sorted(CORE) if co[(b,m,t)]&y},
                "interpretation":"shared terminology across separate disease-linked PMID samples; not biological equivalence or independent cohorts",
                "validated_shared_mechanism":False})
    # Candidate-specific method transfer review. Require the donor to have
    # sampled exact-query references in addition to scope anchoring. Keep
    # query match and actual method cue separate; no zero-count inference.
    leads=[]; priority=C.defaultdict(set); briefs=[]
    for q in candidates:
        a=q["code"]; tech=q["research_type"]; donor=C.defaultdict(set)
        for entry in q["donor_method_review_references"]:
            b=entry["donor_code"];p=entry["reference"]["pmid"]
            r=papers.get(p)
            if r and b in cats and a!=b and a not in r["scope_status_by_code"] and p in all_anchored[b]:
                donor[b].add(p)
        qleads=[]
        for b,bids in sorted(donor.items()):
            for m in sorted(bymechanism):
                x={p for p in groups[(a,m)] if b not in papers[p]["scope_status_by_code"]}
                y=groups[(b,m)]&bids
                v=eligible_pair(x,y)
                if not v:continue
                x,y=v
                method=y&co[(b,m,tech)] if tech in CORE else set()
                entry={"target_code":a,"target_label":q["label"],"research_type":tech,"donor_code":b,"donor_label":cats[b]["label"],
                    "mechanism_cue":m,"target_context_pmids":sortids(x),"donor_exact_query_pmids":sortids(y),
                    "donor_explicit_method_cue_pmids":sortids(method),"same_chapter":cats[a]["chapter"]==cats[b]["chapter"],
                    "candidate_same_chapter_status":q["same_chapter_status"],"candidate_leave_one_out_supported":q["leave_one_out_supported"],
                    "review_status":"method_cue_supported_review" if len(method)>=MIN_PMIDS else "exact_query_only_method_review",
                    "validated_transferability":False,"validated_novelty":False}
                qleads.append(entry)
        qleads.sort(key=lambda r:(r["review_status"]!="method_cue_supported_review",not r["same_chapter"],-min(len(r["target_context_pmids"]),len(r["donor_exact_query_pmids"])),r["donor_code"],r["mechanism_cue"]))
        leads.extend(qleads)
        exact_all=[r["pmid"] for r in q["target_exact_anchored_abstract_references"]]
        excluded_exact=[{"pmid":p,"reason":excluded_scope(reviewed_by.get(p,{}),a)} for p in exact_all if excluded_scope(reviewed_by.get(p,{}),a)]
        exact=[p for p in exact_all if not excluded_scope(reviewed_by.get(p,{}),a)]
        for e in excluded_exact:priority[e["pmid"]].add("source_reviewed_scope_exclusion")
        for p in exact:
            priority[p].add("candidate_target_exact_source_review")
        for r in qleads[:3]:
            for p in r["target_context_pmids"][:2]:priority[p].add("target_mechanism_context_review")
            for p in (r["donor_explicit_method_cue_pmids"] or r["donor_exact_query_pmids"])[:2]:priority[p].add("donor_method_and_mechanism_review")
        for r in q["target_exact_unresolved_references"]:
            if r["pmid"] in papers:priority[r["pmid"]].add("candidate_target_scope_or_metadata_review")
        briefs.append({"code":a,"label":q["label"],"research_type":tech,
            "same_chapter_status":q["same_chapter_status"],"leave_one_out_supported":q["leave_one_out_supported"],
            "target_exact_anchored_pmids":exact,
            "target_exact_scope_exclusions":excluded_exact,
            "target_dataset_ids":[r["id"] for r in q["target_dataset_references"]],
            "target_datasets_access_verified":False,
            "cue_comparison_leads":len(qleads),"method_cue_supported_leads":sum(r["review_status"]=="method_cue_supported_review" for r in qleads),
            "top_leads":qleads[:3],"remaining_gates":q["remaining_gates"],"validated_novelty":False})
    for p in reviewed_by:
        if p in papers:priority[p].add("source_review_record_available")
    def queue_entry(p,reasons):
        r=papers[p]
        return {"pmid":p,"source":source(p),"title":r["title"],"paper_digest_status":r["status"],
                "query_linked_codes":r["codes"],"review_reasons":sorted(reasons),
                "source_review_status":"selected_source_sections_reviewed" if p in reviewed_by else "pending",
                "remaining_review":"complete study and cohort independence, phenotype, assay, outcome, effects, limitations, data access"}
    queue=[queue_entry(p,v) for p,v in priority.items()]
    queue.sort(key=lambda r:(r["source_review_status"]!="pending",r["paper_digest_status"]!="metadata_pending",-len(r["review_reasons"]),int(r["pmid"])))
    joined=[r|{"present_in_saved_digest":r["pmid"] in papers} for r in reviewed["studies"]]
    strata=C.defaultdict(set)
    accession_refs=C.defaultdict(list)
    for item in joined:
        if not item["present_in_saved_digest"]:continue
        for label in item.get("evidence_strata",[]):strata[label].add(item["pmid"])
        for dataset in item.get("dataset_candidates",[]):
            accession_refs[dataset["id"]].append({"pmid":item["pmid"],"target_codes":item.get("target_codes",[]),
                "adjacent_not_equivalent_codes":item.get("adjacent_not_equivalent_codes",[]),"dataset":dataset})
    reviewed_evidence={"source_run":s["source_run"],"review_registry_version":reviewed.get("version"),
        "strata":[{"stratum":k,"pmids":sortids(v)} for k,v in sorted(strata.items())],
        "dataset_references":[{"id":k,"references":v,"files_verified":False,"independence_verified":False,
            "reuse_review_required":len(v)>1 or any(x["dataset"].get("reused_in_publication") for x in v)}
            for k,v in sorted(accession_refs.items())],"validated_novelty":False}
    report={"source_run":s["source_run"],"new_pubmed_requests_in_workflow":0,
            "review_registry_version":reviewed.get("version"),"reviewed_evidence_strata":len(strata),
            "reviewed_dataset_accession_candidates":len(accession_refs),
            "mechanism_cue_profiles":len(profiles),"categories_with_two_pmid_cue_profiles":len({r["code"] for r in profiles}),
            "mechanism_cue_types":len(bymechanism),"cross_disease_cue_pair_rows":len(pairs),"unique_disease_pairs":len({(r["code_a"],r["code_b"]) for r in pairs}),
            "cross_chapter_pair_rows":sum(not r["same_chapter"] for r in pairs),
            "candidate_briefs":len(briefs),"candidates_with_cue_comparison_leads":sum(bool(r["cue_comparison_leads"]) for r in briefs),
            "candidate_transfer_review_leads":len(leads),"method_cue_supported_leads":sum(r["review_status"]=="method_cue_supported_review" for r in leads),
            "candidates_with_method_cue_supported_leads":sum(bool(r["method_cue_supported_leads"]) for r in briefs),
            "source_review_queue_pmids":len(queue),"source_review_pending_pmids":sum(r["source_review_status"]=="pending" for r in queue),
            "source_reviewed_studies_present":sum(r["present_in_saved_digest"] for r in joined),
            "adjacent_phenotype_exclusions":sum(r["reason"]=="adjacent_phenotype_not_equivalent" for r in adjacent),
            "nonprimary_context_exclusions":sum(r["reason"]=="nonprimary_disease_context" for r in adjacent),
            "protocol_only_exclusions":sum(r["reason"]=="protocol_without_reported_outcome" for r in adjacent),
            "source_review_excluded_pairs":len(adjacent),
            "candidate_exact_scope_exclusion_rows":sum(len(r["target_exact_scope_exclusions"]) for r in briefs),
            "validated_shared_mechanisms":0,"validated_transferability":0,"validated_novelty":0}
    return report,profiles,pairs,leads,briefs,queue,joined,adjacent,reviewed_evidence

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digest",required=True,type=Path);p.add_argument("--source-reviews",required=True,type=Path);p.add_argument("--output",required=True,type=Path)
    a=p.parse_args(); result=build(a.digest,a.source_reviews);a.output.mkdir(parents=True,exist_ok=True)
    names=("summary.json","mechanism_cue_profiles.json","cross_disease_cue_comparisons.json","candidate_method_transfer_review.json","candidate_deep_digest.json","source_review_queue.json","reviewed_studies.json","adjacent_phenotype_exclusions.json","reviewed_evidence_strata.json")
    for n,o in zip(names,result):write(a.output/n,o)
    print("ICD_DEEP_DIGEST",json.dumps(result[0]),flush=True)
if __name__=="__main__":main()
