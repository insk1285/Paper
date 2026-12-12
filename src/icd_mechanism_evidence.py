"""Disease mechanism evidence matrix and appropriate special-scope questions.

A query link is not proof that an abstract establishes a disease mechanism.
The registry retains direct PMID provenance and all missing evidence states.
"""
import collections as C
from icd_biological_review import CUES,TISSUES,cue_matches,gate
from icd_full_scope import SPECIAL_TRACKS

TRACK_QUESTIONS={
 "symptom_phenotype":[("etiology","Which etiologies and biological phenotypes explain the symptom?"),("diagnosis","Which tests distinguish the underlying causes?"),("prognosis","Which measured features predict persistence, progression or clinical outcomes?")],
 "injury_poisoning_sequelae":[("exposure_response","How do injury mechanism, agent, dose or severity relate to outcomes?"),("repair_mechanism","Which biological repair or toxicity pathways are relevant?"),("functional_recovery","Which factors predict recovery, disability or sequelae?")],
 "external_cause_prevention_exposure":[("exposure_outcome","Which defined exposure and health outcome are associated?"),("prevention","Which preventive intervention reduces the defined injury or disease outcome?"),("risk_context","How do environment and population context modify risk?")],
 "health_status_services":[("care_access","Which populations experience barriers to care or service use?"),("care_outcome","Which defined care pathways relate to patient outcomes?"),("implementation","What is the effectiveness or equity of the service or intervention?")],
 "special_purpose_scope_review":[("definition","What is the official code definition and valid phenotype or population?"),("surveillance","What verified surveillance or clinical question is applicable?"),("outcome","Which validated disease or health outcome can be studied?")],
}
def special_registry(manifest,scope,coverage):
    info={r["code"]:r for r in scope["codes"]};by={r["code"]:r for r in coverage}
    rows=[]
    for r in manifest["rows"]:
        if not r["non_disease_or_special"]:continue
        code=r["code"];track=SPECIAL_TRACKS[r["chapter"]];flags=info[code]["scope_flags"]
        reserved="reserved_code_no_disease_query" in flags
        for name,question in TRACK_QUESTIONS[track]:
            rows.append({"code":code,"label":r["label"],"chapter":r["chapter"],"track":track,
                "research_question_type":name,"question_template":None if reserved else question,
                "status":"official_definition_required" if reserved else "endpoint_and_population_review_required",
                "required_fields":["official_code_definition"] if reserved else ["population","exposure_or_intervention","comparator","measurable_outcome","study_design","source_evidence"],
                "sampled_pmids":by[code]["sampled_pmids"],"scope_flags":flags,"query_dispatched":False,
                "validated_applicability":False,"validated_novelty":False})
    expected=sum(r["non_disease_or_special"] for r in manifest["rows"])*3
    if len(rows)!=expected or len({(r["code"],r["research_question_type"]) for r in rows})!=expected:
        raise ValueError("special scope inventory mismatch")
    return {"summary":{"codes":expected//3,"question_slots":expected,
        "reserved_definition_slots":sum(r["status"]=="official_definition_required" for r in rows),
        "track_counts":dict(C.Counter(r["track"] for r in rows if r["status"]!="official_definition_required")),
        "validated_questions":0,"new_pubmed_requests":0},"questions":rows}

def mechanism_registry(manifest,index,records):
    labels={r["code"]:r for r in manifest["rows"]}
    linked=C.defaultdict(set);abstracts=C.defaultdict(set);mech=C.defaultdict(set);tissues=C.defaultdict(set)
    sources=C.defaultdict(list)
    for pmid,p in records.items():
        if pmid not in index:raise ValueError("paper identity missing")
        codes={x["code"] for x in index[pmid]["links"]}
        if not codes<=set(labels):raise ValueError("paper linked outside ICD scope")
        for code in codes:
            linked[code].add(pmid)
            if not p.get("abstract_available"):continue
            abstracts[code].add(pmid)
            for tag in set(p.get("abstract_mechanism_cues",[])) & set(CUES):mech[(code,tag)].add(pmid)
            for tag in set(p.get("abstract_tissue_cues",[])) & set(TISSUES):tissues[(code,tag)].add(pmid)
    rows=[];cross=C.defaultdict(set);tissue_rows=[]
    for code,r in sorted(labels.items()):
        label_tags={x["tag"] for x in cue_matches(r["label"],CUES)}
        for tag in CUES:
            pmids=sorted(mech[(code,tag)],key=int)
            if pmids:cross[tag].add(code)
            rows.append({"code":code,"chapter":r["chapter"],"mechanism":tag,"label_cue":tag in label_tags,
                "abstract_cue_pmids":pmids,"abstract_cue_count":len(pmids),"linked_abstracts":len(abstracts[code]),
                "status":"abstract_cue_review_required" if pmids else "label_cue_only" if tag in label_tags else "no_cue_in_sample" if abstracts[code] else "abstract_evidence_missing",
                "validated_mechanism":False,"validated_gene_link":False})
        for tag in TISSUES:
            ids=sorted(tissues[(code,tag)],key=int)
            if ids:tissue_rows.append({"code":code,"tissue":tag,"abstract_cue_pmids":ids,"validated_tissue_association":False})
    if len(rows)!=len(labels)*len(CUES):raise ValueError("mechanism matrix mismatch")
    groups=[{"mechanism":tag,"codes":sorted(cs),"chapters":dict(C.Counter(labels[c]["chapter"] for c in cs)),
        "interpretation":"shared_abstract_term_cue_only","validated_shared_mechanism":False} for tag,cs in sorted(cross.items())]
    return {"summary":{"codes":len(labels),"mechanism_slots":len(rows),"status_counts":dict(C.Counter(r["status"] for r in rows)),
        "codes_with_abstracts":sum(bool(v) for v in abstracts.values()),
        "codes_with_mechanism_abstract_cues":len({r["code"] for r in rows if r["abstract_cue_count"]}),
        "mechanism_cue_slots":sum(bool(r["abstract_cue_count"]) for r in rows),"tissue_cue_slots":len(tissue_rows),
        "cross_chapter_cue_groups":sum(len(g["chapters"])>1 for g in groups),"validated_mechanisms":0,"validated_gene_links":0},
        "mechanisms":rows,"tissues":tissue_rows,"cross_chapter_cue_groups":groups}
