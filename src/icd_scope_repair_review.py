"""Prepare evidence-linked repair alternatives without releasing held queries.

Alternative search syntax is a discovery hypothesis, not a disease mapping.
Never remove a qualifier or reuse a warned query as a new query.
"""
import collections as C
import re
from icd_baseline_followup import keyed,phrase
from icd_mapping_expansion import historical,packet,text_variants
from icd_precision_screen import queries as precision_queries
from icd_paper_corpus import hash_text
from icd_mesh_candidates import normalize
from icd_offline_batch import inputs,mapping,O
from icd_baseline_followup import read_json

BASE=("total","2016_2020","2021_2025","2026_ytd")
STOP={"a","an","the","and","or","of","in","on","to","by","for","with","without","not","as","at"}
def alternatives(row,p,lex,ont):
    if row["non_disease_or_special"] or "reserved_code_no_disease_query" in p["scope_flags"]:
        return []
    bases={}
    def add(base,basis,level,source):
        if base and base!=p["literal_draft"]:
            bases.setdefault(base,{"query_base":base,"basis":basis,"review_level":level,"source":source})
    if not p["scope_flags"]:
        for v in text_variants(row["label"]):
            if v["basis"]=="orthographic_variant_only":
                add(phrase(v["term"],"tiab"),"WHO_label_spelling_variant","orthographic_scope_review","WHO_ICD10_label")
        # A conjunction is deliberately broader than a phrase. Keep every
        # lexical token, and require a precision/sample review before use.
        label=row["label"].strip()
        words=label.split()
        if (2<=len(words)<=6 and re.fullmatch(r"[A-Za-z][A-Za-z0-9 -]*",label)
            and all(len(v)>=3 and v.casefold() not in STOP for v in words)
            and len(set(v.casefold() for v in words))==len(words)):
            add(" AND ".join(phrase(v,"tiab") for v in words),"all_literal_tokens_conjunction",
                "sample_precision_review","WHO_ICD10_label")
    # Archived descriptor identity is useful as a candidate anchor only.
    # Require a single exact lexical descriptor and no contradictory chain.
    hits=lex["mesh_candidates"]
    if len(hits)==1:
        h=hits[0]
        chain=set(ont["ontology_mesh_ids"])
        if not chain or chain=={h["mesh_id"]}:
            semantic_flags=set(p["scope_flags"])-{"ontology_or_lexical_conflict"}
            if not semantic_flags and ont["status"] not in {"ontology_ambiguous","ontology_lexical_conflict"}:
                try:
                    add(phrase(h["mesh_label"],"MeSH Terms:noexp"),"archived_unique_descriptor_anchor",
                        "descriptor_equivalence_and_indexing_review",h["mesh_id"])
                except ValueError:pass
    return list(bases.values())

def run(root,manifest,scope,literal_plan,tasks,done,expanded,active_literal=None,expansion_records=None,literal_records=None):
    m,counts,quality,queue=inputs(root)
    if m["source_sha256"]!=manifest["source_sha256"]:raise ValueError("WHO inventory mismatch")
    plan,_,_,_=mapping(root,m,counts);ready=keyed(plan["rows"])
    base=root/O/"icd-ontology-crosswalk"
    lexical=read_json(base/"out/lexical/mesh_candidates.json")
    ontology=read_json(base/"results/ontology_crosswalk.json")
    if lexical["mesh_sha256"]!=ontology["mesh_sha256"]:raise ValueError("ontology snapshot mismatch")
    lex=keyed(lexical["rows"]);ont=keyed(ontology["rows"]);audit=keyed(queue)
    labels=keyed(manifest["rows"])
    hist=historical(root,manifest)
    known_hashes={hash_text(r["query"]) for r in tasks}|{r["query_sha256"] for r in expanded}
    if active_literal:known_hashes|={r["query_sha256"] for r in active_literal["rows"]}
    known_hashes|={r["query_sha256"] for r in literal_plan["literal_query_plan"]}
    archived_hashes={hash_text(q) for _,q in hist}
    diagnoses=C.defaultdict(C.Counter)
    for row in quality:
        diagnoses[row["code"]][row["classification"]]+=1
    for row in done.values():
        if row["status"]=="query_warning":
            diagnoses[row["code"]]["current_query_warning"]+=1
    for row in list((expansion_records or {}).values())+list((literal_records or {}).values()):
        if row["status"]=="query_warning":
            diagnoses[row["code"]]["current_query_warning"]+=1
    all_scope=keyed(scope["codes"]);seen=set();repairs=[];held_precision=[];drafts=[]
    additional=literal_plan["codes"]
    for item in additional:
        state=item["status"];code=item["code"]
        if state not in {"baseline_repair_or_discovery","semantic_scope_review","no_literal_scope"}:continue
        row=labels[code]
        if row["non_disease_or_special"]:continue
        p=packet(row,lex[code],ont[code],ready.get(code),audit[code])
        candidates=alternatives(row,p,lex[code],ont[code])
        variant_status=[]
        for alt in candidates:
            rows=[]
            for metric,query in precision_queries(alt,manifest["snapshot_date"]).items():
                if metric not in BASE:continue
                h=hash_text(query)
                status="already_planned" if h in known_hashes else "historical_query_review" if h in archived_hashes else "duplicate_alternative" if h in seen else "new_review_only"
                if status=="new_review_only":seen.add(h)
                rows.append({"code":code,"metric":metric,"query":query,"query_sha256":h,"evidence_status":status,
                    "basis":alt["basis"],"review_level":alt["review_level"],"source":alt["source"],
                    "dispatch_authorized":False,"validated_mapping":False})
            # A coherent query family is required, not just one new period.
            if len(rows)!=4:raise ValueError("alternative baseline metric inventory")
            complete=all(r["evidence_status"]=="new_review_only" for r in rows)
            variant_status.append(alt|{"all_four_queries_new":complete,"query_hashes":[r["query_sha256"] for r in rows]})
            drafts.extend(rows)
        scope_status=all_scope[code]["baseline_status"]
        if scope_status=="technical_baseline_pass" and p["scope_flags"]:
            held_precision.append({"code":code,"label":row["label"],"scope_flags":p["scope_flags"],
                "reason":"technically_clean_literal_baseline_not_semantically_validated",
                "required_review":["official_category_definition","query_scope_and_qualifiers","paper_sample_precision"],
                "dispatch_authorized":False})
        action=("review_alternate_baseline_family" if any(v["all_four_queries_new"] for v in variant_status)
                else "review_semantic_scope" if p["scope_flags"] else "source_synonym_review_required")
        repairs.append({"code":code,"label":row["label"],"chapter":row["chapter"],"prior_status":state,
            "scope_flags":p["scope_flags"],"ontology_status":p["ontology_status"],"ontology_mesh_ids":p["archived_ontology_mesh_ids"],
            "lexical_candidates":p["archived_lexical_candidates"],"subcategory_evidence":p["archived_subcategory_evidence"],
            "baseline_status":scope_status,"warning_classes":dict(diagnoses[code]),"alternatives":variant_status,
            "next_action":action,"validated_mapping":False,"dispatch_authorized":False})
    candidate_codes={r["code"] for r in repairs if any(v["all_four_queries_new"] for v in r["alternatives"])}
    return {"summary":{"additional_disease_codes_reviewed":len(repairs),"review_state_counts":dict(C.Counter(r["prior_status"] for r in repairs)),
        "action_counts":dict(C.Counter(r["next_action"] for r in repairs)),
        "codes_with_alternative_baseline_families":len(candidate_codes),
        "alternative_query_families":sum(v["all_four_queries_new"] for r in repairs for v in r["alternatives"]),
        "alternative_query_rows":len(drafts),"query_evidence_status_counts":dict(C.Counter(r["evidence_status"] for r in drafts)),
        "clean_baseline_semantic_hold_codes":len(held_precision),
        "warning_classes":dict(C.Counter({k:sum(r["warning_classes"].get(k,0) for r in repairs) for k in {k for r in repairs for k in r["warning_classes"]}})),
        "pinned_mesh_sha256":lexical["mesh_sha256"],"validated_mappings":0,"dispatch_authorized":0,"new_pubmed_requests":0},
        "repair_packets":repairs,"alternative_baseline_queries":drafts,"held_precision_codes":held_precision}
