"""Deterministic offline digest of saved ICD paper evidence, not full-text review."""
import argparse, collections as C, hashlib, json
from pathlib import Path

VERSION=1
ANCHORS={"literal_title_anchor_review","exact_mesh_anchor_review","reference_scheme_disease_title_review","source_reviewed_study_scope"}
FIELDS={"method_cues":"method_term_cues","mechanism_cues":"abstract_mechanism_cues","tissue_cues":"abstract_tissue_cues","limitation_cues":"limitation_term_cues"}
STRUCTURE=("design_cues","method_section_design_cues","outcome_cues","statistical_method_cues","result_direction_cues","sample_size_mentions","explicit_sections")

def read(path):return json.loads(path.read_text(encoding="utf-8"))
def write(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
def keyed(rows,key):
    result={x[key]:x for x in rows}
    if len(result)!=len(rows):raise ValueError("duplicate identity: "+key)
    return result
def ref(p):return "https://pubmed.ncbi.nlm.nih.gov/"+p+"/"
def sha(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,ensure_ascii=False,separators=(",",":")).encode()).hexdigest()
def strings(xs):return sorted(set(x for x in xs if isinstance(x,str) and x))

def record_digest(p,index,record,scopes,typing,additional_codes=()):
    status="metadata_pending"
    if record is not None:
        st=record.get("research_structure") or {}
        status=("abstract_cues_digested" if st.get("status")=="section_cues_extracted" else "abstract_structure_pending") if record.get("abstract_available") else "metadata_no_abstract"
    else:st={}
    record=record or {}
    codes=sorted({x["code"] for x in index["links"]})
    per_code={c:scopes[(p,c)]["status"] if (p,c) in scopes else "scope_not_reviewed" for c in codes+sorted(additional_codes)}
    out={"pmid":p,"source":ref(p),"status":status,
         "title":record.get("title") or next(iter(index.get("archived_titles",[])),None),
         "doi":record.get("doi") or next(iter(index.get("archived_dois",[])),None),
         "codes":codes,"source_reviewed_additional_codes":sorted(additional_codes),"scope_status_by_code":per_code,
         "abstract_available":bool(record.get("abstract_available")),
         "abstract_sha256":record.get("abstract_sha256"),"response_sha256":record.get("response_sha256"),
         "publication_types":strings(record.get("publication_types",[])),
         "mesh_terms":strings(record.get("mesh",[])),
         **{k:strings(record.get(v,[])) for k,v in FIELDS.items()},
         **{k:st.get(k,[]) for k in STRUCTURE},
         "objective_cue":bool(st.get("objective_cue")),
         "subtype_axis_cues":strings((typing or {}).get("axis_cues",[])),
         "study_local_cluster_labels":(typing or {}).get("study_local_cluster_labels",[]),
         "validated_study_claim":False,"validated_novelty":False,
         "evidence_level":"abstract_cue_extraction_not_full_text" if status=="abstract_cues_digested" else "metadata_or_pending_only"}
    groups=[(label,out[k]) for label,k in (("Design cues","design_cues"),("Methods","method_cues"),("Outcomes","outcome_cues"),("Mechanism terms","mechanism_cues"),("Tissue terms","tissue_cues"),("Statistical cues","statistical_method_cues"),("Direction terms","result_direction_cues"),("Limitations","limitation_cues"),("Subtype axes","subtype_axis_cues")) if out[k]]
    out["digest_text"]="; ".join(label+": "+", ".join(map(str,vals)) for label,vals in groups) if status=="abstract_cues_digested" else ("Abstract not available in saved record; metadata only." if status=="metadata_no_abstract" else "Detailed abstract evidence pending.")
    if status=="abstract_cues_digested":
        if not groups:out["digest_text"]="Abstract processed; no covered design/method/outcome/mechanism/limitation cues extracted."
        if out["sample_size_mentions"]:out["digest_text"]+="; Sample-size mentions require study-level confirmation."
    out["source_evidence_sha256"]=sha({"record":record,"links":index["links"],"scopes":per_code,"typing":typing})
    return out

def cue_table(rows,key):
    by=C.defaultdict(list)
    for r in rows:
        for cue in strings(r.get(key,[])):by[cue].append(r["pmid"])
    return [{"cue":cue,"paper_count":len(ps),"example_pmids":ps[:5]} for cue,ps in sorted(by.items(),key=lambda kv:(-len(kv[1]),kv[0]))]

def rank(r):
    return (-int(r["status"]=="abstract_cues_digested"),-int(bool(r["method_section_design_cues"])),
            -int(bool(r["sample_size_mentions"])),-sum(bool(r[k]) for k in ("design_cues","outcome_cues","statistical_method_cues","limitation_cues","mechanism_cues","subtype_axis_cues")),-int(r["pmid"]))

def disease_digest(row,ids,papers,baseline,additional_ids=()):
    code=row["code"]; rs=[papers[p] for p in ids]
    anchored=[r for r in rs if r["scope_status_by_code"][code] in ANCHORS]
    eligible=sorted((r for r in anchored if r["status"]=="abstract_cues_digested"),key=rank)
    fields=("method_cues","design_cues","method_section_design_cues","outcome_cues","statistical_method_cues","mechanism_cues","tissue_cues","limitation_cues","subtype_axis_cues","result_direction_cues")
    return {"code":code,"label":row["label"],"chapter":row["chapter"],"track":row["track"],
            "baseline_status":baseline.get("baseline_status"),"sampled_pmids":len(rs),
            "paper_status_counts":dict(C.Counter(r["status"] for r in rs)),"scope_anchored_pmids":len(anchored),
            "anchored_abstract_digest_pmids":len(eligible),"scope_status_counts":dict(C.Counter(r["scope_status_by_code"][code] for r in rs)),
            "cue_tables_anchored_abstracts":{k:cue_table(eligible,k) for k in fields},"sample_size_mention_papers":sum(bool(r["sample_size_mentions"]) for r in eligible),
            "representative_anchored_pmids":[r["pmid"] for r in eligible[:8]],"all_sampled_pmids":ids,
            "source_reviewed_additional_pmids":list(additional_ids),
            "source_reviewed_additional_abstract_digests":sum(papers[p]["status"]=="abstract_cues_digested" for p in additional_ids),
            "evidence_gap":"no_sampled_papers" if not rs else "no_scope_anchored_abstract_digest" if not eligible else "source_review_required",
            "validated_mechanism":False,"validated_novelty":False}

def compact_reference(r):
    return {k:r.get(k) for k in ("pmid","source","title","relation","scope_status","scope_anchored","abstract_available","method_cues","design_cues","outcome_cues","statistical_method_cues","sample_size_mentions","limitation_cues")}

def candidate_digest(row,papers):
    targets=row.get("target_exact_query_references",[])
    context=row.get("target_context_references",[])
    donors={}
    for peer in row.get("peer_donors",[]):
        for r in peer.get("exact_query_references",[]):
            if r.get("scope_anchored") and r.get("abstract_available") and not r.get("also_linked_to_target"):
                donors[(peer["code"],r["pmid"])]={"donor_code":peer["code"],"reference":compact_reference(r)}
    exact=[compact_reference(r) for r in targets if r.get("scope_anchored") and r.get("abstract_available")]
    contextual=[compact_reference(r) for r in context if r.get("scope_anchored") and r.get("abstract_available")]
    unresolved=[compact_reference(r) for r in targets if not (r.get("scope_anchored") and r.get("abstract_available"))]
    return {"code":row["code"],"label":row["label"],"research_type":row["research_type"],"family":row.get("family"),
            "observed":row["observed"],"expected":row["expected"],"same_chapter_status":row.get("same_chapter_status"),
            "leave_one_out_supported":row.get("leave_one_out_supported"),
            "target_exact_anchored_abstract_references":exact,"target_context_anchored_abstract_references":contextual,
            "target_exact_unresolved_references":unresolved,"donor_method_review_references":list(donors.values()),
            "target_dataset_references":row.get("target_dataset_references",[]),
            "research_question_template":row.get("proposed_research_question_template"),
            "analysis_checklist":row.get("proposed_analysis_checklist"),"remaining_gates":row.get("remaining_gates",[]),
            "research_ready":False,"validated_novelty":False}

def build(checkpoint,readout):
    summary=read(readout/"summary.json")
    index=keyed(read(checkpoint/"paper_index.json"),"pmid")
    records=keyed(read(checkpoint/"paper_derived_evidence.json"),"pmid")
    state=read(checkpoint/"paper_checkpoint.json")
    if records!=state["records"] or not set(records)<=set(index):raise ValueError("paper evidence mismatch")
    if len(index)!=summary["unique_pmids"] or len(records)!=summary["enriched_records"]:raise ValueError("readout/checkpoint mismatch")
    disease=keyed(read(readout/"icd_evidence_review.json"),"code")
    baseline=keyed(read(readout/"full_scope_exact_reuse_review.json")["codes"],"code")
    sr=read(readout/"disease_scope_and_subtype_study_review.json")
    scopes={(r["pmid"],r["code"]):r for r in sr["paper_scope_links"]}
    if len(scopes)!=len(sr["paper_scope_links"]):raise ValueError("duplicate scope link")
    typing=keyed(sr["subtype_paper_dossiers"],"pmid")
    by=C.defaultdict(set)
    for p,x in index.items():
        if not p.isdigit() or not x["links"]:raise ValueError("invalid PMID or empty ICD links")
        for c in {r["code"] for r in x["links"]}:
            if c not in disease:raise ValueError("unknown category")
            by[c].add(p)
    expected={(p,c) for c,ps in by.items() for p in ps if p in records}
    if not expected<=set(scopes):raise ValueError("missing scope link")
    supplemental=set(scopes)-expected
    extra_codes=C.defaultdict(list); extra_papers=C.defaultdict(list)
    for p,c in sorted(supplemental):
        r=scopes[(p,c)]
        if (p not in records or c not in disease or r.get("raw_query_link") is not False or
            r.get("status")!="source_reviewed_study_scope" or c not in (r.get("source_review") or {}).get("target_codes",[])):
            raise ValueError("unexpected supplemental scope link")
        extra_codes[p].append(c); extra_papers[c].append(p)
    if not set(typing)<=set(records):raise ValueError("typing record lineage mismatch")
    papers={p:record_digest(p,index[p],records.get(p),scopes,typing.get(p),extra_codes[p]) for p in sorted(index,key=int)}
    rows=[]
    for c,r in sorted(disease.items()):
        ids=sorted(by[c],key=int)
        if len(ids)!=r["sampled_pmids"]:raise ValueError("disease count mismatch")
        rows.append(disease_digest(r,ids,papers,baseline[c],extra_papers[c]))
    candidates=[candidate_digest(r,papers) for r in read(readout/"research_transfer_dossiers.json")["dossiers"]]
    states=C.Counter(r["status"] for r in papers.values())
    all_abstract=[r for r in papers.values() if r["status"]=="abstract_cues_digested"]
    pending=[p for p,r in papers.items() if r["status"]=="metadata_pending"]
    no_abstract=[p for p,r in papers.items() if r["status"]=="metadata_no_abstract"]
    unresolved_candidates=sorted({r["pmid"] for c in candidates for r in c["target_exact_unresolved_references"] if r["pmid"] in papers and papers[r["pmid"]]["status"]=="metadata_pending"},key=int)
    report={"version":VERSION,"source_run":summary["source_run"],"new_pubmed_requests":0,"unique_pmids":len(papers),"enriched_records":len(records),
            "paper_digest_status":dict(states),"linked_codes":sum(r["sampled_pmids"]>0 for r in rows),
            "categories_total":len(rows),"categories_with_anchored_abstract_digest":sum(r["anchored_abstract_digest_pmids"]>0 for r in rows),
            "anchored_abstract_paper_code_pairs":sum(r["anchored_abstract_digest_pmids"] for r in rows),
            "source_reviewed_additional_paper_code_pairs":len(supplemental),
            "source_reviewed_additional_abstract_pairs":sum(r["source_reviewed_additional_abstract_digests"] for r in rows),
            "unique_abstract_digests_with_scope_anchor":sum(any(v in ANCHORS for v in r["scope_status_by_code"].values()) for r in all_abstract),
            "abstract_digests_with_design_cues":sum(bool(r["design_cues"]) for r in all_abstract),
            "abstract_digests_with_outcome_cues":sum(bool(r["outcome_cues"]) for r in all_abstract),
            "abstract_digests_with_sample_size_mentions":sum(bool(r["sample_size_mentions"]) for r in all_abstract),
            "abstract_digests_with_limitations":sum(bool(r["limitation_cues"]) for r in all_abstract),
            "abstract_digests_with_subtype_axes":sum(bool(r["subtype_axis_cues"]) for r in all_abstract),
            "candidate_digests":len(candidates),"candidates_with_target_exact_anchored_abstracts":sum(bool(c["target_exact_anchored_abstract_references"]) for c in candidates),
            "candidates_with_target_context_anchored_abstracts":sum(bool(c["target_context_anchored_abstract_references"]) for c in candidates),
            "candidates_with_donor_anchored_abstracts":sum(bool(c["donor_method_review_references"]) for c in candidates),
            "validated_study_claims":0,"validated_novelty":0,"full_text_reviewed":0}
    if report["linked_codes"]!=summary["linked_codes"] or len(all_abstract)!=summary["abstract_backfill"]["structured_abstract_records"]:raise ValueError("digest summary mismatch")
    queue={"metadata_pending_pmids":pending,"metadata_no_abstract_pmids":no_abstract,"candidate_exact_metadata_priority_pmids":unresolved_candidates,
           "abstract_structure_pending_pmids":[p for p,r in papers.items() if r["status"]=="abstract_structure_pending"],
           "note":"Review queue only; existing live collection owns EFetch and retry policy."}
    return papers,rows,candidates,queue,report

def render_markdown(report,rows,papers,candidates):
    lines=["# ICD acquired-paper evidence digest","",f"Source collection run: {report['source_run']}. Offline cue synthesis; no full-text review or validated biological claims.","",
           f"- PMID inventory: {report['unique_pmids']:,}; enriched: {report['enriched_records']:,}",
           f"- Abstract cue digests: {report['paper_digest_status'].get('abstract_cues_digested',0):,}",
           f"- Category digests: {report['categories_total']:,}; anchored abstract coverage: {report['categories_with_anchored_abstract_digest']:,}",
           f"- Research candidate briefs: {report['candidate_digests']}; validated novelty: 0","",
           "## Category evidence digests","",
           "Counts refer to sampled, scope-anchored abstract cues, not prevalence, effect sizes, or confirmed mechanisms. Query-only links are excluded from cue distributions.",""]
    for d in rows:
        lines.extend([f"### {d['code']} - {d['label']}",f"Sampled {d['sampled_pmids']}; anchored abstract digests {d['anchored_abstract_digest_pmids']}; baseline {d['baseline_status']}."])
        for k,ts in d["cue_tables_anchored_abstracts"].items():
            if ts:lines.append("- "+k.replace("_"," ")+": "+", ".join(f"{v['cue']} ({v['paper_count']})" for v in ts[:5]))
        for p in d["source_reviewed_additional_pmids"]:
            lines.append(f"- Separately source-reviewed scope [{p}]({ref(p)}): {papers[p]['title'] or ''}; not counted as a sampled query link.")
        for p in d["representative_anchored_pmids"][:3]:
            r=papers[p];lines.append(f"- [{p}]({r['source']}) {r['title'] or ''} - {r['digest_text']}")
        lines.append("")
    lines.extend(["## Research gap candidate briefs",""])
    for c in candidates:
        lines.extend([f"### {c['code']} - {c['label']} / {c['research_type']}",f"Observed {c['observed']}, expected {c['expected']}; hypothesis: {c['research_question_template']}.",
                      f"Target exact anchored references: {len(c['target_exact_anchored_abstract_references'])}; contextual anchored: {len(c['target_context_anchored_abstract_references'])}; donor references: {len(c['donor_method_review_references'])}."])
        for t in c["target_exact_anchored_abstract_references"][:3]:
            lines.append(f"- Target exact [{t['pmid']}]({ref(t['pmid'])}): {t['title'] or ''}")
        for t in c["donor_method_review_references"][:3]:
            r=t["reference"];lines.append(f"- Donor {t['donor_code']} [{r['pmid']}]({ref(r['pmid'])}): {r['title'] or ''}")
        lines.extend(["- Unresolved gates: "+", ".join(c["remaining_gates"]), ""])
    return "\n".join(lines)+"\n"

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--checkpoint",type=Path,required=True);p.add_argument("--readout",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    papers,rows,candidates,queue,summary=build(a.checkpoint,a.readout)
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/"paper_digests.jsonl").open("w",encoding="utf-8",newline="\n") as f:
        for r in papers.values():f.write(json.dumps(r,ensure_ascii=False,separators=(",",":"))+"\n")
    for n,obj in (("category_digests.json",rows),("candidate_digests.json",candidates),("digest_review_queue.json",queue),("summary.json",summary)):write(a.output/n,obj)
    (a.output/"digest_overview.md").write_text(render_markdown(summary,rows,papers,candidates),encoding="utf-8")
    print("ICD_PAPER_DIGEST",json.dumps(summary),flush=True)
if __name__=="__main__":main()
