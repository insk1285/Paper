"""Pinned WHO inclusion/exclusion and concept-level MeSH scope review.

Only prepare held discovery alternatives. Inclusion terms and child diagnoses
are not equivalent to their parent ICD category; exclusions are never queries.
"""
import argparse,collections as C,gzip,hashlib,io,json,re,urllib.request,zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_baseline_followup import keyed,phrase
from icd_mapping_expansion import historical,text_variants
from icd_mesh_candidates import normalize,URL as MESH_URL
from icd_literature_screen import WHO
from icd_full_scope import grouped_queries
from icd_precision_screen import queries
from icd_checkpoint_collect import make_tasks
from icd_staged_expansion import baseline_metric
from icd_offline_batch import inputs,O
from icd_paper_corpus import hash_text,write

BASE=("total","2016_2020","2021_2025","2026_ytd")
def get(url,limit,expected):
    if url not in {WHO,MESH_URL}:raise ValueError("unreviewed official source")
    req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0"})
    with urllib.request.urlopen(req,timeout=90) as f:raw=f.read(limit+1)
    if len(raw)>limit or hashlib.sha256(raw).hexdigest()!=expected:
        raise ValueError("official source size/hash mismatch")
    return raw

def who_scopes(raw,manifest):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        xml=[f for f in z.infolist() if f.filename.lower().endswith(".xml")]
        if len(xml)!=1 or xml[0].file_size>100_000_000:raise ValueError("unexpected WHO archive")
        root=ET.fromstring(z.read(xml[0]))
    for e in root.iter():e.tag=e.tag.rsplit("}",1)[-1]
    classes={}
    for el in root.iter("Class"):
        code=el.get("code")
        if not code:continue
        if code in classes:raise ValueError("duplicate WHO class")
        classes[code]=el
    children=C.defaultdict(list)
    for c,e in classes.items():
        for s in e.findall("SuperClass"):
            if s.get("code"):children[s.get("code")].append(c)
    def text(e):return " ".join("".join(e.itertext()).split())
    def preferred(e):
        label=e.find("./Rubric[@kind='preferred']/Label")
        return text(label) if label is not None else ""
    result={}
    for row in manifest["rows"]:
        code=row["code"];e=classes[code]
        if e.get("kind")!="category" or preferred(e)!=row["label"]:
            raise ValueError("WHO preferred scope mismatch "+code)
        rubrics=[]
        for rubric in e.findall("Rubric"):
            kind=rubric.get("kind","")
            if kind=="preferred":continue
            for label in rubric.findall("Label"):
                value=text(label)
                if value:rubrics.append({"kind":kind,"text":value,
                    "references":sorted({r.get("code") for r in label.iter("Reference") if r.get("code")})})
        descendants=[{"code":c,"label":preferred(classes[c])} for c in sorted(set(children[code])) if preferred(classes[c])]
        result[code]={"code":code,"label":row["label"],"chapter":row["chapter"],"parent":row["parent"],
            "non_disease_or_special":row["non_disease_or_special"],"rubrics":rubrics,"immediate_subcategories":descendants,
            "source_sha256":manifest["source_sha256"],"mapping_validated":False}
    return result

def mesh_concepts(raw):
    term_index=C.defaultdict(set);concepts={};descriptors=set()
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as f:
        for _,e in ET.iterparse(f,events=("end",)):
            if e.tag!="DescriptorRecord":continue
            uid=e.findtext("DescriptorUI");name=e.findtext("DescriptorName/String")
            if not uid or not name or uid in descriptors:raise ValueError("MeSH descriptor identity")
            descriptors.add(uid);trees=[t.text for t in e.findall("TreeNumberList/TreeNumber") if t.text]
            for concept in e.findall("ConceptList/Concept"):
                cid=concept.findtext("ConceptUI");cname=concept.findtext("ConceptName/String")
                if not cid or not cname:continue
                key=(uid,cid)
                if key in concepts:raise ValueError("duplicate MeSH concept")
                terms=sorted({cname}|{t.text for t in concept.findall("TermList/Term/String") if t.text})
                concepts[key]={"mesh_id":uid,"mesh_label":name,"concept_id":cid,"concept_label":cname,
                    "preferred_concept":concept.get("PreferredConceptYN")=="Y","trees":trees,"terms":terms}
                for term in terms:
                    n=normalize(term)
                    if n:term_index[n].add(key)
            e.clear()
    return term_index,concepts,len(descriptors)

def exact_anchor(label,term_index,concepts):
    hits=term_index.get(normalize(label),set())
    if len(hits)!=1:return None
    c=concepts[next(iter(hits))]
    if not any(t.startswith(("C","F03")) for t in c["trees"]):return None
    return c

def candidate_anchors(who,term_index,concepts):
    # Exact normalized full label matches are stronger than inclusion or child
    # matches. The latter stay explicitly scoped to their subphenotypes.
    out=[];seen=set()
    terms=[("full_category_label",v["term"]) for v in text_variants(who["label"])]
    for r in who["rubrics"]:
        if r["kind"]=="inclusion" and not r["references"]:
            terms.append(("WHO_inclusion_term",r["text"]))
    terms.extend(("WHO_child_label",r["label"]) for r in who["immediate_subcategories"])
    for basis,term in terms:
        if len(term)>160:continue
        c=exact_anchor(term,term_index,concepts)
        if not c:continue
        k=(basis,c["mesh_id"],c["concept_id"],normalize(term))
        if k in seen:continue
        seen.add(k)
        out.append({"basis":basis,"matched_term":term,"mesh_id":c["mesh_id"],
            "mesh_label":c["mesh_label"],"concept_id":c["concept_id"],"concept_label":c["concept_label"],
            "preferred_concept":c["preferred_concept"],
            "same_concept_terms":c["terms"],"parent_equivalence_validated":False,
            "review_status":"full_label_exact_concept_review" if basis=="full_category_label" else "subphenotype_only_review"})
    return out

def safe_synonym_bases(packet,anchors):
    if packet["scope_flags"]:return []
    full=[a for a in anchors if a["basis"]=="full_category_label"]
    ids={(a["mesh_id"],a["concept_id"]) for a in full}
    if len(ids)!=1:return []
    a=full[0]
    # Never automatically combine all terms from a descriptor or from a
    # nonpreferred/narrow concept. Exclude abbreviations and original terms.
    if not a["preferred_concept"]:return []
    original={normalize(v["term"]) for v in text_variants(packet["label"])}
    out=[]
    for t in [a["concept_label"],a["mesh_label"]]+a["same_concept_terms"]:
        if normalize(t) in original or len(t)<5 or len(t)>160 or t.isupper():continue
        if t not in a["same_concept_terms"] or not re.search(r"[A-Za-z]",t):continue
        try:q=phrase(t,"tiab")
        except ValueError:continue
        if any(x["query_base"]==q for x in out):continue
        out.append({"query_base":q,"term":t,"mesh_id":a["mesh_id"],"concept_id":a["concept_id"],
            "basis":"exact_full_label_same_preferred_concept","review_status":"synonym_equivalence_and_sample_precision_review"})
        if len(out)>=3:break
    return out

def build_review(manifest,who,term_index,concepts,repair,scope,known_hashes,archive_hashes):
    packets=keyed(repair["repair_packets"]);scopes=keyed(scope["codes"])
    held=keyed(repair["held_precision_codes"])
    used=set(known_hashes)|set(archive_hashes)
    reviews=[];families=[];drafts=[];precision=[]
    for code,p in sorted(packets.items()):
        w=who[code];anchors=candidate_anchors(w,term_index,concepts)
        full=[a for a in anchors if a["basis"]=="full_category_label"]
        bases=safe_synonym_bases(p,anchors) if p["next_action"]=="source_synonym_review_required" else []
        accepted=[]
        for b in bases:
            qs={m:q for m,q in queries(b,manifest["snapshot_date"]).items() if m in BASE}
            hs=[hash_text(qs[m]) for m in BASE]
            if len(set(hs))!=4 or set(hs)&used:continue
            used.update(hs)
            family=b|{"code":code,"query_hashes":hs,"dispatch_authorized":False,"mapping_validated":False}
            accepted.append(family);families.append(family)
            drafts.extend({"code":code,"metric":m,"query":qs[m],"query_sha256":h,"family_basis":b["basis"],
                "mesh_id":b["mesh_id"],"concept_id":b["concept_id"],"dispatch_authorized":False}
                for m,h in zip(BASE,hs))
        # Use the original literal baseline (including every qualifier), not
        # an ontology synonym or child. These plans stay held even if clean.
        if code in held:
            literal=scopes[code].get("literal_counts",{})
            if any(type(literal.get(m)) is not int for m in BASE):
                raise ValueError("held precision baseline no longer clean")
            # Prefer the stored original literal query base, never reconstruct
            # from a shortened MeSH term.
            qbase=next((v for v in text_variants(w["label"]) if v["basis"]=="WHO_label_literal_syntax_normalized"),None)
            if qbase:
                try:qbase=phrase(qbase["term"],"tiab")
                except ValueError:qbase=None
            if qbase:
                for q in grouped_queries({"code":code,"query_base":qbase},manifest["snapshot_date"]):
                    if baseline_metric(q) is not None:continue
                    h=q["query_sha256"]
                    status="historical_or_planned_review" if h in used else "new_held_precision_query"
                    used.add(h)
                    precision.append(q|{"evidence_status":status,"scope_flags":p["scope_flags"],"dispatch_authorized":False})
        reviews.append({"code":code,"label":p["label"],"prior_action":p["next_action"],"scope_flags":p["scope_flags"],
            "ontology_status":p["ontology_status"],"official_scope":w,"anchors":anchors,"alternative_families":accepted,
            "full_label_exact_concepts":len({(a["mesh_id"],a["concept_id"]) for a in full}),
            "next_action":"same_concept_synonym_review" if accepted else "subphenotype_scope_review" if anchors else "official_scope_and_literature_review",
            "mapping_validated":False,"dispatch_authorized":False})
    return {"summary":{"official_categories":len(who),"categories_with_inclusions":sum(any(r["kind"]=="inclusion" for r in w["rubrics"]) for w in who.values()),
        "categories_with_exclusions":sum(any(r["kind"]=="exclusion" for r in w["rubrics"]) for w in who.values()),
        "categories_with_children":sum(bool(w["immediate_subcategories"]) for w in who.values()),
        "held_disease_codes_reviewed":len(reviews),"codes_with_exact_concept_anchor":sum(r["full_label_exact_concepts"]>0 for r in reviews),
        "codes_with_any_official_concept_anchor":sum(bool(r["anchors"]) for r in reviews),
        "synonym_review_target_codes":sum(r["prior_action"]=="source_synonym_review_required" for r in reviews),
        "synonym_target_codes_with_new_families":len({r["code"] for r in families}),
        "new_synonym_families":len(families),"new_synonym_baseline_queries":len(drafts),
        "clean_baseline_semantic_hold_codes":len(held),"held_precision_codes":len({r["code"] for r in precision}),
        "held_precision_queries":len(precision),"held_precision_query_status_counts":dict(C.Counter(r["evidence_status"] for r in precision)),
        "validated_mappings":0,"dispatch_authorized":0,"new_pubmed_requests":0},
        "official_scope_review":reviews,"synonym_baseline_families":families,"synonym_baseline_queries":drafts,
        "held_precision_queries":precision}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("review","plan","checkpoint","output"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    root=Path("migration/evidence")
    manifest,_,_,_=inputs(root)
    lex=json.loads((root/O/"icd-ontology-crosswalk/out/lexical/mesh_candidates.json").read_text())
    if lex["icd_sha256"]!=manifest["source_sha256"]:raise ValueError("WHO and MeSH lineage mismatch")
    who_raw=get(WHO,32_000_000,manifest["source_sha256"])
    mesh_raw=get(MESH_URL,100_000_000,lex["mesh_sha256"])
    who=who_scopes(who_raw,manifest)
    terms,concepts,n=mesh_concepts(mesh_raw)
    if n!=31110:raise ValueError("unexpected MeSH descriptor count")
    def read(name):return json.loads((a.review/name).read_text())
    repair=read("scope_repair_evidence_review.json");scope=read("full_scope_exact_reuse_review.json")
    lp=read("additional_literal_scope_plan.json");rp=read("repair_discovery_plan.json")
    known={hash_text(r["query"]) for r in make_tasks(a.plan)}
    known|={json.loads(l)["query_sha256"] for l in (a.checkpoint/"expansion/query_reconciliation.jsonl").read_text().splitlines()}
    known|={r["query_sha256"] for r in lp["literal_query_plan"]+lp["baseline_repair_plan"]+repair["alternative_baseline_queries"]+(rp["rows"] if rp else [])}
    archived={hash_text(q) for _,q in historical(root,manifest)}
    result=build_review(manifest,who,terms,concepts,repair,scope,known,archived)
    result["summary"].update(who_source_sha256=manifest["source_sha256"],mesh_source_sha256=lex["mesh_sha256"],
        mesh_descriptors=n,mesh_concepts=len(concepts))
    write(a.output/"official_who_scope_registry.json",list(who.values()))
    write(a.output/"official_scope_synonym_review.json",result)
    write(a.output/"summary.json",result["summary"])
    print("ICD_OFFICIAL_SCOPE_REVIEW",json.dumps(result["summary"],ensure_ascii=False),flush=True)
if __name__=="__main__":main()
