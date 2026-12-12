"""Review disease relevance and study-specific subtype evidence without mutating raw query links."""
import collections as C,json,re
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]/"research/icd"
def load(name):return json.loads((ROOT/name).read_text(encoding="utf-8"))
def norm(s):return " ".join(re.findall(r"[a-z0-9]+",s.casefold()))
def phrase(text,term):
    n=norm(term)
    return bool(n and (" "+n+" ") in (" "+norm(text)+" "))
def build(manifest,index,papers,subtypes,detail,mechanisms,scope_refs=None,cross_studies=None):
    scope_refs=load("paper_scope_review.json") if scope_refs is None else scope_refs
    cross_studies=load("cross_disease_subtype_studies.json") if cross_studies is None else cross_studies
    cats={r["code"]:r for r in manifest["rows"]}
    manual={r["pmid"]:r for r in scope_refs}
    if len(manual)!=len(scope_refs):raise ValueError("duplicate paper review")
    for r in manual.values():
        if set(r["target_codes"])&set(r["context_codes"]) or not set(r["target_codes"]+r["context_codes"])<=set(cats):raise ValueError("scope review conflict")
    from icd_mapping_expansion import text_variants
    anchors={c:{v["term"] for v in text_variants(r["label"])} for c,r in cats.items()}
    schemes=C.defaultdict(list)
    for s in subtypes["reference_schemes"]:
        for c in s["codes"]:schemes[c].append(s)
    pair={};rows=[];reviewed=[]
    for pmid,p in sorted(papers.items(),key=lambda z:int(z[0])):
        raw_codes={l["code"] for l in index[pmid]["links"]}
        cur=manual.get(pmid,{})
        codes=raw_codes|set(cur.get("target_codes",[]))
        title=p["title"];mesh=p.get("mesh",[])
        for code in sorted(codes):
            cat=cats[code]
            title_terms=sorted(t for t in anchors[code] if phrase(title,t))
            mesh_terms=sorted(t for t in anchors[code] if any(norm(t)==norm(m) for m in mesh))
            narrow=sorted(s["id"] for s in schemes[code] if any(phrase(title,t) for t in s["disease_terms"]))
            if code in cur.get("context_codes",[]):status="reviewed_context_not_primary_scope"
            elif code in cur.get("target_codes",[]):status="source_reviewed_study_scope"
            elif cat["non_disease_or_special"]:status="special_scope_review"
            elif title_terms:status="literal_title_anchor_review"
            elif mesh_terms:status="exact_mesh_anchor_review"
            elif narrow:status="reference_scheme_disease_title_review"
            else:status="query_link_only_scope_unresolved"
            row={"pmid":pmid,"code":code,"source":p["source"],"status":status,"raw_query_link":code in raw_codes,
                 "title_anchor_terms":title_terms,"mesh_anchor_terms":mesh_terms,"reference_scheme_title_anchors":narrow,
                 "source_review":cur if code in cur.get("target_codes",[])+cur.get("context_codes",[]) else None,
                 "validated_category_equivalence":False}
            rows.append(row);pair[(pmid,code)]=row
            if status=="source_reviewed_study_scope":reviewed.append(row)
    allowed={"source_reviewed_study_scope","literal_title_anchor_review","exact_mesh_anchor_review","reference_scheme_disease_title_review"}
    dossier=[];supported=C.defaultdict(set);axis_support=C.defaultdict(set)
    for r in subtypes["paper_evidence"]:
        pmid=r["pmid"];p=papers[pmid];rs=p.get("research_structure") or {}
        codes=set(r["query_linked_codes"])|set(manual.get(pmid,{}).get("target_codes",[]))
        supported_codes=sorted(c for c in codes if pair[(pmid,c)]["status"] in allowed)
        axes=sorted({a for s in r["typing_sections"] for a in s["axis_cues"]})
        for code in supported_codes:
            for a in axes:axis_support[(code,a)].add(pmid)
        dossier.append({"pmid":pmid,"source":p["source"],"title":p["title"],"query_linked_codes":r["query_linked_codes"],
            "scope_anchored_codes":supported_codes,"scope_statuses":{c:pair[(pmid,c)]["status"] for c in sorted(codes)},
            "axis_cues":axes,"design_cues":rs.get("design_cues",[]),"sample_mentions":rs.get("sample_size_mentions",[]),
            "publication_types":p.get("publication_types",[]),"outcome_cues":rs.get("outcome_cues",[]),
            "limitation_cues":p.get("limitation_term_cues",[]),"study_local_cluster_labels":r["study_local_cluster_labels"],
            "source_abstract_sha256":r.get("source_abstract_sha256"),
            "reference_schemes_from_exact_publication":[s["id"] for s in subtypes["reference_schemes"] if pmid in s["source_pmids"]],
            "review_status":"scope_anchored_cue_review" if supported_codes else "scope_review_required",
            "remaining_gates":["primary_disease_definition","assay_and_classifier","cohort_and_subtype_counts","effect_direction","external_replication","dataset_feasibility"],
            "validated_subtype_assignment":False,"validated_novelty":False})
    # Only scope-anchored abstract term cues feed the new cross-chapter hypothesis layer.
    # Same PMID shared across diseases must be distinguished from separate studies.
    by=C.defaultdict(dict)
    for r in mechanisms["mechanisms"]:
        c=r["code"]
        if cats[c]["non_disease_or_special"]:continue
        ids={i for i in r["abstract_cue_pmids"] if pair[(i,c)]["status"] in allowed}
        if ids:by[r["mechanism"]][c]=ids
    groups=[]
    for tag,cs in sorted(by.items()):
        chapters={cats[c]["chapter"] for c in cs}
        if len(chapters)<2:continue
        all_ids=set().union(*cs.values())
        multi=C.Counter(i for ids in cs.values() for i in ids)
        groups.append({"mechanism":tag,"codes":sorted(cs),"chapters":sorted(chapters),
            "per_code_pmids":{c:sorted(ids,key=int) for c,ids in sorted(cs.items())},
            "distinct_pmids":len(all_ids),"pmids_shared_across_codes":sum(n>1 for n in multi.values()),
            "status":"scope_anchored_term_cues_hypothesis_only","independent_cohorts_verified":False,"validated_shared_mechanism":False})
    # Compare identical reported molecular features without asserting equivalence.
    feature_groups=C.defaultdict(list)
    for label in detail["labels"]:
        for f in label["feature_evidence"]:feature_groups[(f["feature_type"],f["feature"].casefold())].append((label,f))
    overlaps=[]
    for (kind,name),items in sorted(feature_groups.items()):
        sids={l["scheme_id"] for l,_ in items};codes={c for l,_ in items for c in l["codes"]}
        if len(sids)<2 or len({cats[c]["chapter"] for c in codes})<2:continue
        overlaps.append({"feature_type":kind,"feature":name,"codes":sorted(codes),"scheme_ids":sorted(sids),
            "source_pmids":sorted({f["source_pmid"] for _,f in items},key=int),"status":"reported_feature_name_overlap_review",
            "validated_equivalence":False})
    return {"summary":{"enriched_paper_code_pairs":len(rows),"scope_status_counts":dict(C.Counter(r["status"] for r in rows)),
        "scope_anchored_pairs":sum(r["status"] in allowed for r in rows),"source_reviewed_primary_pairs":len(reviewed),
        "typing_paper_dossiers":len(dossier),"scope_anchored_typing_dossiers":sum(bool(r["scope_anchored_codes"]) for r in dossier),
        "scope_anchored_typing_axis_slots":len(axis_support),"scope_anchored_cross_chapter_cue_groups":len(groups),
        "cross_chapter_reported_feature_overlaps":len(overlaps),"source_reviewed_cross_disease_studies":len(cross_studies),
        "validated_category_equivalence":0,"validated_shared_mechanisms":0,"validated_novelty":0},
        "paper_scope_links":rows,"subtype_paper_dossiers":dossier,"cross_chapter_cue_hypotheses":groups,
        "reported_feature_overlaps":overlaps,"cross_disease_studies":cross_studies}
