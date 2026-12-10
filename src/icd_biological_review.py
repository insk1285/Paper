"""All-code biological review. Label cues and review requirements, not causal evidence."""
import argparse, collections as C, json, re, csv
from pathlib import Path
from icd_offline_batch import inputs, mapping, O
from icd_baseline_followup import keyed, read_json, write_csv
from icd_mapping_expansion import packet
from icd_full_scope import METHODS
from icd_question_counts import QUESTIONS

CUES={
 "inflammation":r"\b(?:inflammat\w*|synovitis|vasculitis)\b",
 "immune_response":r"\b(?:immun\w*|allerg\w*)\b",
 "autoimmunity":r"\bautoimmun\w*\b",
 "energy_metabolism":r"\b(?:mitochondri\w*|energy metabolism|glycogen\w*)\b",
 "lipid_metabolism":r"\b(?:lipid\w*|dyslipid\w*|hyperlipid\w*)\b",
 "oxidative_stress":r"\boxidative stress\b",
 "mitochondrial_function":r"\bmitochondri\w*\b",
 "cell_death":r"\b(?:apoptos\w*|necros\w*|ferroptos\w*)\b",
 "senescence":r"\b(?:senescen\w*|cellular aging)\b",
 "fibrosis":r"\b(?:fibros\w*|fibrotic|cirrhos\w*)\b",
 "vascular_function":r"\b(?:vascular|ischaem\w*|ischem\w*|atherosclero\w*|thromb\w*)\b",
 "signal_transduction":r"\b(?:signal transduction|signalling|signaling)\b",
 "genomic_instability":r"\b(?:genomic instability|chromosomal instability)\b",
 "epigenetics":r"\b(?:epigenet\w*|methylation)\b",
 "proteostasis":r"\b(?:proteostasis|protein folding|protein aggregation)\b",
 "microbiome":r"\b(?:microbiom\w*|microbiot\w*|dysbiosis)\b",
}
TISSUES={
 "brain_cns":r"\b(?:brain|cerebr\w*|spinal cord|central nervous system)\b",
 "heart":r"\b(?:heart|cardiac|myocard\w*)\b",
 "kidney":r"\b(?:kidney\w*|renal|nephr\w*)\b",
 "lung_airway":r"\b(?:lung\w*|pulmon\w*|bronch\w*|airway\w*)\b",
 "liver":r"\b(?:liver|hepat\w*)\b",
 "eye":r"\b(?:eye|ocular|retin\w*|cornea\w*)\b",
 "skin":r"\b(?:skin|cutaneous|dermat\w*)\b",
 "gut":r"\b(?:intestin\w*|colon\w*|gastr\w*|bowel)\b",
 "bone_joint":r"\b(?:bone\w*|joint\w*|arthr\w*)\b",
 "blood":r"\b(?:blood|haemat\w*|hemat\w*)\b",
 "muscle":r"\b(?:muscle\w*|muscular|myopath\w*)\b",
 "pancreas":r"\bpancrea\w*\b",
}
GENETIC={"gwas","mr","gwas_eas","gwas_eur_eas","pqtl_mr","mr_coloc","eqtl_tissue","gwas_single_cell","drug_target_mr"}
TISSUE_REQUIRED={"single_cell","spatial","single_cell_spatial","gwas_single_cell","eqtl_tissue"}
def cue_matches(label,rules):
    return [{"tag":tag,"literal":m.group(),"span":[m.start(),m.end()],"source":"WHO_ICD10_label","validated":False}
            for tag,pat in rules.items() for m in re.finditer(pat,label,re.I)]
def gate(p,method):
    req=["phenotype_scope","method_applicability","source_review","dataset_access"]
    track=p["research_track"]
    if "reserved_code_no_disease_query" in p["scope_flags"]:
        return "reserved_definition_required",req+["official_code_definition"]
    if track!="disease_mechanism_clinical":req+=["track_specific_population_and_outcome"]
    if method in GENETIC:req+=["ancestry","genetic_trait_definition","sample_overlap"]
    if method in TISSUE_REQUIRED:req+=["tissue_cell_type","assay_design","sample_quality"]
    if method in {"biomarker_prognosis","olink_biomarker","omics_independent_validation"}:
        req+=["clinical_endpoint","independent_validation"]
    if method in {"mr","pqtl_mr","mr_coloc","drug_target_mr"}:
        req+=["instrument_strength","pleiotropy","colocalization"]
    if method in {"multiomics","proteomics_metabolomics","single_cell_spatial"}:
        req+=["paired_or_linkable_modalities"]
    if track in {"external_cause_prevention_exposure","health_status_services"} and method in GENETIC:
        return "define_biological_endpoint_first",req+["avoid_coding_event_as_biological_trait"]
    return "manual_applicability_review",req
def run(root,out):
    m,counts,_,queue=inputs(root);plan,_,_,_=mapping(root,m,counts);ready=keyed(plan["rows"])
    base=root/O/"icd-ontology-crosswalk"
    lex=keyed(read_json(base/"out/lexical/mesh_candidates.json")["rows"])
    ont=keyed(read_json(base/"results/ontology_crosswalk.json")["rows"]);audit=keyed(queue)
    tags=[];slots=[];methods=[];genes=[];groups=C.defaultdict(set)
    # Claims require explicit ICD code, PMID/DOI and adjudication; current gene KB may be empty.
    with Path("gene_kb/claims.tsv").open(encoding="utf-8",newline="") as f:
        claims=list(csv.DictReader(f,delimiter="\t"))
    claim_index=C.defaultdict(list)
    for cl in claims:
        if cl.get("icd_code") and (cl.get("pmid") or cl.get("doi")):
            claim_index[cl["icd_code"]].append(cl.get("claim_id"))
    for r in m["rows"]:
        c=r["code"];p=packet(r,lex[c],ont[c],ready.get(c),audit[c])
        mech=cue_matches(r["label"],CUES);tissue=cue_matches(r["label"],TISSUES)
        hits={x["tag"] for x in mech}
        for x in mech+tissue:groups[x["tag"]].add((c,r["chapter"]))
        tags.append({"code":c,"label":r["label"],"chapter":r["chapter"],"mechanism_label_cues":mech,
                     "tissue_label_cues":tissue,"mechanism_validated":False})
        for tag in CUES:
            slots.append({"code":c,"tag":tag,"label_cue_present":tag in hits,
                "status":"literal_cue_review" if tag in hits else "not_evaluated",
                "source_pmid":"","mechanism_validated":False})
        for kind,items in (("question",QUESTIONS),("technology",METHODS)):
            for name in items:
                state,req=gate(p,name)
                methods.append({"code":c,"track":p["research_track"],"kind":kind,"item":name,
                    "review_status":state,"requirements":";".join(req),"applicability_validated":False})
        genes.append({"code":c,"claim_ids_for_review":claim_index[c],
            "status":"hold_gene_specific_evidence_review","validated_gene_link":False})
    shared=[{"tag":tag,"codes":sorted(c for c,_ in members),
             "chapters":dict(C.Counter(ch for _,ch in members)),
             "status":"lexical_similarity_only","validated_mechanism":False}
            for tag,members in sorted(groups.items())]
    assert len(tags)==len(genes)==2090 and len(slots)==33440 and len(methods)==41800
    assert len({(r["code"],r["tag"]) for r in slots})==len(slots)
    for name,data in (("label_cues.json",tags),("cross_chapter_cue_groups.json",shared),("gene_handoff.json",genes)):
        (out/name).write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    for name,data in (("mechanism_review_registry.csv",slots),("method_applicability.csv",methods)):
        write_csv(out/name,data,list(data[0]))
    return {"mode":"biology","categories":len(tags),"mechanism_slots":len(slots),
      "categories_with_mechanism_label_cues":sum(bool(r["mechanism_label_cues"]) for r in tags),
      "categories_with_tissue_label_cues":sum(bool(r["tissue_label_cues"]) for r in tags),
      "literal_mechanism_cue_slots":sum(r["label_cue_present"] for r in slots),
      "cross_chapter_cue_groups":sum(len(r["chapters"])>1 for r in shared),
      "method_slots":len(methods),"review_status_counts":dict(C.Counter(r["review_status"] for r in methods)),
      "gene_handoff_codes":len(genes),"existing_icd_claim_candidates":sum(bool(r["claim_ids_for_review"]) for r in genes),
      "validated_mechanisms":0,"validated_applicability":0,"validated_gene_links":0,"new_pubmed_requests":0}
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    s=run(Path("migration/evidence"),a.output)
    (a.output/"summary.json").write_text(json.dumps(s,indent=2)+"\n")
    print("BIOLOGY_REVIEW_SUMMARY",json.dumps(s))
