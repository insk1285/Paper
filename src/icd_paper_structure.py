"""Source-limited abstract structure, not inferred study results or gene claims."""
import collections as C
import re

VERSION=1
SECTIONS={
    "objective":r"\b(aims?|objectives?|purpose|background and aims|research question)\b",
    "background":r"\b(background|introduction|context)\b",
    "methods":r"\b(methods?|methodology|materials|design|participants|setting|interventions?)\b",
    "results":r"\b(results?|findings)\b",
    "conclusions":r"\b(conclusions?|interpretation|implications)\b",
    "limitations":r"\b(limitations?|strengths and weaknesses)\b",
}
DESIGNS={
    "randomized_trial":r"\b(randomi[sz]ed (?:controlled |clinical )?trial|randomi[sz]ed controlled)\b",
    "cohort":r"\b(cohort study|prospective cohort|retrospective cohort|population.based cohort)\b",
    "case_control":r"\bcase.control(?: study| design)?\b",
    "cross_sectional":r"\bcross.sectional\b",
    "systematic_review":r"\b(systematic review|meta.analysis)\b",
    "gwas":r"\b(gwas|genome.wide association)\b",
    "mendelian_randomization":r"\bmendelian randomi[sz]ation\b",
    "animal_model":r"\b(mouse model|murine model|rat model|animal model|mice)\b",
    "in_vitro":r"\bin vitro\b",
    "single_cell":r"\b(single.cell RNA|single.nucleus RNA|scrna.seq|snrna.seq)\b",
    "spatial":r"\bspatial transcriptom\w*\b",
}
OUTCOMES={
    "mortality":r"\b(mortality|death|deaths|fatality)\b",
    "survival":r"\b(survival|overall survival|progression.free survival)\b",
    "disease_risk":r"\b(disease risk|incidence|susceptibility|odds ratio)\b",
    "progression":r"\b(progression|disease severity|recurrence|relapse)\b",
    "treatment_response":r"\b(treatment response|therapeutic response|response rate|remission)\b",
    "diagnosis":r"\b(diagnostic accuracy|diagnostic performance|sensitivity and specificity|AUC|area under the curve)\b",
    "expression":r"\b(differential expression|gene expression|transcriptional changes)\b",
    "functional":r"\b(functional outcome|functional recovery|neurological outcome|quality of life)\b",
    "biomarker":r"\bbiomarkers?\b",
    "adverse_events":r"\b(adverse events?|adverse effects?|toxicity)\b",
}
STATS={
    "regression":r"\b(logistic regression|linear regression|cox regression|proportional hazards)\b",
    "multiple_testing":r"\b(false discovery rate|multiple testing|bonferroni|FDR)\b",
    "validation":r"\b(external validation|independent validation|independent cohort|replication cohort)\b",
    "confounder_adjustment":r"\b(adjusted for|multivariable|multivariate|propensity score)\b",
    "meta_analysis":r"\bmeta.analysis\b",
    "differential_expression":r"\bdifferential(?:ly)? express\w*\b",
    "colocalization":r"\b(colocali[sz]ation|coloc)\b",
}
SAMPLE=re.compile(r"\b([1-9]\d{0,2}(?:,\d{3})+|[1-9]\d{0,8})\s+(participants?|patients?|subjects?|individuals?|controls?|cases?|samples?|donors?|mice|rats)\b",re.I)
EXPLICIT_N=re.compile(r"\b[nN]\s*=\s*([1-9]\d{0,2}(?:,\d{3})+|[1-9]\d{0,8})\b")
def tags(s,rules):return sorted(k for k,v in rules.items() if re.search(v,s,re.I))
def sample_mentions(sections):
    result=set()
    for kind,text in sections:
        for m in SAMPLE.finditer(text):
            result.add((int(m.group(1).replace(",","")),m.group(2).lower(),kind))
        for m in EXPLICIT_N.finditer(text):
            result.add((int(m.group(1).replace(",","")),"unspecified_n",kind))
    return [{"count":n,"unit_cue":u,"section":s,"interpretation":"mention_not_confirmed_cohort_size"} for n,u,s in sorted(result)[:100]]

def extract(record):
    grouped=[]
    labels=[]
    for section in record.get("abstract_sections",[]):
        text=section.get("text","").strip()
        if not text:continue
        label=section.get("label","").strip()
        labels.append(label[:120])
        # Mixed labels may refer to several concepts; do not copy text or infer facts.
        matches=tags(label,SECTIONS)
        kind=matches[0] if len(matches)==1 else "mixed_label" if matches else "unstructured"
        grouped.append((kind,text))
    full=" ".join(t for _,t in grouped)
    kinds={k for k,_ in grouped}
    methods=" ".join(t for k,t in grouped if k=="methods")
    from icd_molecular_subtype import extract as extract_subtypes
    return {"molecular_subtyping":extract_subtypes(record),"version":VERSION,"status":"section_cues_extracted" if full else "no_abstract_returned",
            "section_labels":labels,"explicit_sections":sorted(kinds-{"unstructured","mixed_label"}),
            "objective_cue":bool(re.search(r"\b(aim(?:ed)? to|objective(?: was)? to|we sought to|we investigated|we examined)\b",full,re.I)),
            "design_cues":tags(full,DESIGNS),"method_section_design_cues":tags(methods,DESIGNS),
            "outcome_cues":tags(full,OUTCOMES),"statistical_method_cues":tags(full,STATS),
            "sample_size_mentions":sample_mentions(grouped),
            "result_direction_cues":tags(" ".join(t for k,t in grouped if k=="results"),{
                "increase":r"\b(increased|higher|upregulated|positive association)\b",
                "decrease":r"\b(decreased|lower|downregulated|negative association)\b",
                "null":r"\b(no significant|not significantly|no association)\b"}),
            "human_review_required":True,"study_design_validated":False,
            "endpoint_validated":False,"gene_claims_validated":False,"novelty_validated":False}

def summarize(index,records):
    rows=[];by=C.defaultdict(set)
    for pmid in sorted(records,key=int):
        record=records[pmid];data=record.get("research_structure")
        if data:
            status=data["status"]
        else:status="legacy_cues_only" if record.get("abstract_available") else "no_abstract_recorded"
        codes=sorted({r["code"] for r in index[pmid]["links"]})
        for code in codes:by[code].add(pmid)
        rows.append({"pmid":pmid,"source":record["source"],"codes":codes,"title":record["title"],
            "abstract_available":bool(record.get("abstract_available")),"structure_status":status,
            "publication_types":record.get("publication_types",[]),"mesh_terms":record.get("mesh",[]),
            "method_cues":record.get("method_term_cues",[]),"mechanism_cues":record.get("abstract_mechanism_cues",[]),
            "limitation_cues":record.get("limitation_term_cues",[]),"research_structure":data,
            "validated_study_claim":False,"validated_novelty":False})
    stats=dict(C.Counter(r["structure_status"] for r in rows))
    return {"summary":{"records":len(rows),"status_counts":stats,
        "legacy_abstracts_requiring_content_retrieval":stats.get("legacy_cues_only",0),
        "structured_abstract_records":stats.get("section_cues_extracted",0),
        "codes_with_enriched_records":len(by),"validated_study_claims":0},
        "papers":rows}
