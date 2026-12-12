"""Reference-specific subtype features and full-scope discovery drafts.

Literature-reported features are not established causal gene claims. Numbered
classes and similar pathway names do not imply cross-scheme equivalence.
"""
import collections as C
import hashlib,json
from pathlib import Path

QUESTIONS={
    "reproduce_assignment":"Can the reported scheme be reproduced with the original assay and an independent cohort?",
    "mechanism_and_biomarkers":"Which features distinguish this label from the other labels under the same scheme after adjustment for composition, confounding and multiplicity?",
    "clinical_translation":"Does this label add information beyond clinical variables for a prespecified endpoint, including longitudinal stability and independent validation?",
}
TYPING='("molecular subtype"[tiab] OR "molecular subtypes"[tiab] OR endotype*[tiab] OR "molecular stratification"[tiab] OR "molecular classification"[tiab] OR "molecular heterogeneity"[tiab] OR "molecular taxonomy"[tiab])'
def h(x):return hashlib.sha256(x.encode()).hexdigest()
def load_features():
    path=Path(__file__).resolve().parents[1]/"research/icd/molecular_subtype_features.json"
    return json.loads(path.read_text(encoding="utf-8"))
def build(manifest,packets,subtypes,features,known_hashes=()):
    cats={x["code"]:x for x in manifest["rows"]};p={x["code"]:x for x in packets}
    if set(cats)!=set(p):raise ValueError("subtype discovery scope mismatch")
    schemes={s["id"]:s for s in subtypes["reference_schemes"]}
    refs=C.defaultdict(list);seen=set()
    for f in features:
        s=schemes[f["scheme_id"]]
        key=(f["scheme_id"],f["label"],f["feature_type"],f["feature"],f["relationship"],f["source_pmid"])
        if key in seen or f["label"] not in s["labels"] or f["source_pmid"] not in s["source_pmids"]:
            raise ValueError("feature lineage mismatch")
        if any(f.get(k) is not False for k in ("validated_gene_claim","causal_effect_validated","patient_assignment_validated")):
            raise ValueError("unreviewed claim promotion")
        seen.add(key);refs[(f["scheme_id"],f["label"])].append(f)
    labels=[];questions=[];by_code=C.defaultdict(list)
    for sid,s in sorted(schemes.items()):
        for code in s["codes"]:by_code[code].append(sid)
        for label in s["labels"]:
            ident=sid+":"+h(label)[:16]
            f=refs[(sid,label)]
            labels.append({"id":ident,"scheme_id":sid,"label":label,"codes":s["codes"],"child_code":s.get("child_code"),
                          "scope":s["scope"],"scheme_type":s["scheme_type"],"axis":s["axis"],"assay":s["assay"],
                          "source_pmids":s["source_pmids"],"feature_evidence":f,"feature_count":len(f),
                          "classifier_version":s.get("study_version"),"specimen":s.get("specimen"),
                          "validated_assignment":False,"cross_scheme_equivalence_validated":False})
            for q,text in QUESTIONS.items():
                questions.append({"subtype_id":ident,"scheme_id":sid,"label":label,"codes":s["codes"],"question_type":q,
                                  "question":text,"status":"hypothesis_template_not_gap_evidence",
                                  "remaining_gates":["source_classifier_definition","population_and_specimen_harmonization","related_literature_overlap",
                                  "dataset_access","sample_size_and_replication","endpoint_applicability"],"validated_novelty":False})
    comparisons=[]
    for code,sids in sorted(by_code.items()):
        sids=sorted(set(sids))
        for i,a in enumerate(sids):
            for b in sids[i+1:]:
                comparisons.append({"code":code,"scheme_a":a,"scheme_b":b,"status":"independent_taxonomies_do_not_merge",
                                    "required":["same_population","same_specimen","same_assay_or_validated_transfer","paired_assignment_concordance"],
                                    "equivalence_validated":False})
    # Category queries are deliberately separated from named subtype queries.
    # Preserve full category qualifiers; do not promote a literal into a mapping.
    grouped=C.defaultdict(list);inventory=[];used=set(known_hashes)
    for code,cat in sorted(cats.items()):
        row=p[code];base=row.get("literal_draft")
        q=None
        if cat["non_disease_or_special"]:status="underlying_disease_or_special_scope_review"
        elif not base:status="no_literal_scope"
        elif row["scope_flags"]:status="qualified_disease_scope_review"
        else:
            q="("+base+") AND "+TYPING
            status="known_exact_query_review" if h(q) in used else "new_category_subtype_discovery_held"
            grouped[h(q)].append(code)
        inventory.append({"code":code,"label":cat["label"],"scope_flags":row["scope_flags"],
                          "scheme_ids":by_code.get(code,[]),"query":q,"query_sha256":h(q) if q else None,
                          "status":status,"dispatch_authorized":False,"validated_mapping":False})
    unique=[{"query_sha256":key,"codes":codes,"query":next(x["query"] for x in inventory if x["query_sha256"]==key),
             "dispatch_authorized":False,"status":"known_exact_query_review" if key in used else "new_category_subtype_discovery_held"} for key,codes in sorted(grouped.items())]
    if len(inventory)!=len(cats) or len({x["id"] for x in labels})!=len(labels):raise ValueError("subtype inventory mismatch")
    summary={"codes":len(cats),"reference_schemes":len(schemes),"reference_labels":len(labels),
             "codes_with_schemes":sum(bool(x["scheme_ids"]) for x in inventory),
             "feature_rows":len(features),"labels_with_features":sum(bool(x["feature_count"]) for x in labels),
             "gene_or_variant_feature_rows":sum(x["feature_type"] in {"gene","variant"} for x in features),
             "label_research_question_templates":len(questions),"cross_scheme_comparisons":len(comparisons),
             "discovery_scope_counts":dict(C.Counter(x["status"] for x in inventory)),
             "distinct_category_discovery_queries":len(unique),"validated_gene_claims":0,
             "validated_assignments":0,"validated_novelty":0,"new_pubmed_requests":0}
    return {"summary":summary,"labels":labels,"feature_evidence":features,"research_questions":questions,
            "cross_scheme_review":comparisons,"category_discovery_inventory":inventory,"distinct_category_queries":unique}
