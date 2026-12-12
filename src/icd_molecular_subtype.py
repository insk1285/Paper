"""Versioned molecular-subtype evidence, distinct from clinical ICD subcategories.

A named label, biomarker, cluster, or pathway mention is not a patient-level
classification. Only record source-linked cues, never infer mechanism or
treatment effects. Registry covers every category, including explicit holds
for non-disease/special ICDs.
"""
import collections as C
import functools
import hashlib
import json
import re
from pathlib import Path

VERSION=2
AXES={
 "germline":r"\b(germline|genotyp\w*|genetic variant\w*|pathogenic variant\w*|allele\w*|inherited mutation\w*|CFTR)\b",
 "somatic":r"\b(somatic mutation\w*|somatic variant\w*|copy.number alteration\w*|mutational signature\w*|tumou?r mutation\w*|fusion gene\w*)\b",
 "epigenetic":r"\b(epigen\w*|DNA methylation|chromatin accessibility|histone modification\w*)\b",
 "transcriptome":r"\b(transcriptom\w*|gene expression profil\w*|RNA.seq|RNA sequencing|expression signature\w*|PAM50)\b",
 "proteome":r"\b(proteom\w*|protein signature\w*|Olink|SomaScan|phosphoproteom\w*)\b",
 "metabolome":r"\b(metabolom\w*|metabolic signature\w*|lipidom\w*|metabotype\w*)\b",
 "immune":r"\b(immunophenotyp\w*|immune signature\w*|inflammatory endotype\w*|type.2.high|type.2.low|interferon signature\w*|cytokine profil\w*)\b",
 "cell_spatial":r"\b(cell.of.origin|single.cell|single.nucleus|scRNA.seq|snRNA.seq|spatial transcriptom\w*|cell state\w*|cellular heterogeneity)\b",
 "pathogen":r"\b(pathogen genotype\w*|viral genotype\w*|bacterial strain\w*|viral lineage\w*|serotyp\w*|microbial strain\w*|pathogen genomic\w*)\b",
 "multiomics":r"\b(multi.omics|multiomics|integrat\w+ omics|integrat\w+ multi.modal)\b",
}
TYPING=re.compile(r"\b(subtyp\w*|endotyp\w*|molecular stratifi\w*|molecular classifi\w*|molecular taxonom\w*|molecular heterogeneity|unsupervised cluster\w*|consensus cluster\w*|latent class\w*|molecular subgroup\w*)\b",re.I)
CLUSTER=re.compile(r"\b(?:molecular\s+)?(?:subtype|endotype|cluster|class)\s+([1-9][0-9]?|[A-D])\b",re.I)
CONTEXT={
 "discovery_clustering":r"\b(unsupervised|consensus cluster\w*|latent class\w*|clustering)\b",
 "external_validation":r"\b(external validation|independent cohort|replication cohort|independent validation)\b",
 "longitudinal_state":r"\b(longitudinal|time.point|serial sampling|temporal|disease activity)\b",
 "treatment_response":r"\b(treatment response|therapeutic response|drug response|response to treatment|non.responder\w*)\b",
 "clinical_outcome":r"\b(prognos\w*|survival|mortality|progression|relapse|flare)\b",
 "assay_or_classifier":r"\b(classifier|classification algorithm|gene signature|PAM50|assay|biomarker panel)\b",
}
REQUIRED=["disease_and_inclusion_definition","subtype_definition_and_classifier_version","assay_and_specimen","cohort_and_sample_count","assignment_threshold_and_unclassified","independent_replication","temporal_and_tissue_stability","clinical_endpoint_or_mechanistic_validation"]
# Only aliases explicitly associated with a reviewed scheme. Do not scan
# unqualified gene symbols or generic numbered clusters as shared subtype IDs.
ALIASES={
 "breast_intrinsic_expression":{"Luminal A":r"\bluminal[ -]A\b","Luminal B":r"\bluminal[ -]B\b","HER2-enriched":r"\bHER2[ -]enriched\b","Basal-like":r"\bbasal[ -]like\b"},
 "crc_consensus_molecular":{f"CMS{i}":rf"\bCMS\s*{i}\b" for i in range(1,5)},
 "dlbcl_cell_of_origin":{"Germinal center B-cell-like":r"\b(germinal cent(?:er|re) B.cell.like|GCB)\b","Activated B-cell-like":r"\b(activated B.cell.like|ABC.DLBCL)\b"},
 "asthma_type2_endotype":{"Type 2-high":r"\b(type[ -]?2|T2|Th2)[ -]high\b","Type 2-low":r"\b(type[ -]?2|T2|Th2)[ -]low\b"},
}

@functools.lru_cache(maxsize=1)
def references():
    path=Path(__file__).resolve().parents[1]/"research/icd/molecular_subtype_reference.json"
    rows=json.loads(path.read_text(encoding="utf-8"))
    if len({r["id"] for r in rows})!=len(rows):raise ValueError("duplicate subtype scheme")
    for r in rows:
        if r["axis"] not in AXES or not r["source_pmids"] or any(not p.isdigit() for p in r["source_pmids"]):
            raise ValueError("invalid subtype reference")
        if not set(r.get("aliases",{}))<=set(r["labels"]):raise ValueError("unknown subtype alias")
        if r["clinical_assignment_validated"] or len(set(r["labels"]))!=len(r["labels"]):
            raise ValueError("unreviewed clinical classification")
    return rows

def tags(text,rules):
    return sorted(k for k,v in rules.items() if re.search(v,text,re.I))

def mention(text,term):
    return bool(re.search(r"(?<!\w)"+re.escape(term)+r"(?!\w)",text,re.I))

def extract(record,schemes=None):
    schemes=references() if schemes is None else schemes
    sections=[("title",record.get("title",""))]
    sections.extend(("abstract:"+str(s.get("label") or "unstructured")[:80],s.get("text",""))
                    for s in record.get("abstract_sections",[]))
    rows=[];named=[];cluster_ids=[]
    for section,text in sections:
        if not text:continue
        axes=tags(text,AXES)
        has_typing=bool(TYPING.search(text))
        # Retain axes only as co-mentions with typing language in the same
        # section; simple omics/pathway mentions are not subtype evidence.
        if has_typing:
            rows.append({"section":section,"axis_cues":axes,"context_cues":tags(text,CONTEXT),
                         "evidence":"typing_language_same_section_cooccurrence"})
            cluster_ids.extend({"section":section,"label":m.group(0).lower(),
                                "scope":"study_local_only"} for m in CLUSTER.finditer(text))
        for scheme in schemes:
            if not any(mention(text,d) for d in scheme["disease_terms"]):continue
            # Only seed-specific aliases with disease context in same section.
            aliases=ALIASES.get(scheme["id"],{})|{label:r"(?<!\w)"+re.escape(alias)+r"(?!\w)" for label,alias in scheme.get("aliases",{}).items()}
            matched=[label for label,pat in aliases.items() if re.search(pat,text,re.I)]
            if matched:
                named.append({"scheme_id":scheme["id"],"labels":sorted(matched),"section":section,
                              "evidence":"named_label_and_disease_comention"})
    return {"version":VERSION,"status":"abstract_cues_extracted" if any(k!="title" and t.strip() for k,t in sections) else "title_only",
            "typing_sections":rows,"named_mentions":named,"study_local_cluster_labels":cluster_ids[:50],
            "validated_subtype_assignment":False,"validated_mechanism":False,"validated_novelty":False}

def complete(record):
    m=(record.get("research_structure") or {}).get("molecular_subtyping")
    return bool(m and m.get("version")==VERSION and m.get("status")=="abstract_cues_extracted")

def registry(manifest,index,records,phenotype=None,schemes=None):
    schemes=references() if schemes is None else schemes
    categories={r["code"]:r for r in manifest["rows"]}
    by=C.defaultdict(list)
    for s in schemes:
        for code in s["codes"]:
            if code not in categories or categories[code]["non_disease_or_special"]:
                raise ValueError("reference outside disease scope")
            by[code].append(s)
    links=C.defaultdict(set);paper_rows=[];axis_refs=C.defaultdict(set);named_refs=C.defaultdict(set)
    evaluated=set()
    for pmid,p in sorted(records.items(),key=lambda x:int(x[0])):
        codes=sorted({l["code"] for l in index[pmid]["links"]})
        if not set(codes)<=set(categories):raise ValueError("unknown subtype ICD link")
        data=(p.get("research_structure") or {}).get("molecular_subtyping")
        status="abstract_cues_extracted" if complete(p) else "title_only_abstract_backfill_pending" if p.get("abstract_available") else "title_only_no_abstract"
        if not complete(p):data=extract({"title":p.get("title","")},schemes)
        else:evaluated.add(pmid)
        axes={a for sec in data["typing_sections"] for a in sec["axis_cues"]}
        # Do not attach a named subtype to every query-linked disease.
        mentions=[]
        for hit in data["named_mentions"]:
            for s in schemes:
                if s["id"]!=hit["scheme_id"]:continue
                for code in sorted(set(s["codes"])&set(codes)):
                    mentions.append(hit|{"code":code,"child_code":s.get("child_code")})
                    named_refs[(code,s["id"])].add(pmid)
        for code in codes:
            links[code].add(pmid)
            if not categories[code]["non_disease_or_special"]:
                for a in axes:axis_refs[(code,a)].add(pmid)
        if data["typing_sections"] or mentions:
            paper_rows.append({"pmid":pmid,"source":p.get("source","https://pubmed.ncbi.nlm.nih.gov/"+pmid+"/"),
                               "query_linked_codes":codes,"status":status,"typing_sections":data["typing_sections"],
                               "named_mentions":mentions,"study_local_cluster_labels":data["study_local_cluster_labels"],
                               "source_abstract_sha256":p.get("abstract_sha256") if complete(p) else None,
                               "validated_subtype_assignment":False})
    rows=[];code_rows=[]
    for code,cat in sorted(categories.items()):
        ids=links[code];special=cat["non_disease_or_special"]
        abstract_ids={p for p in ids if records[p].get("abstract_available")}
        extracted=ids&evaluated
        anchors=by.get(code,[])
        for axis in AXES:
            refs=sorted(axis_refs[(code,axis)],key=int)
            seed=[s["id"] for s in anchors if s["axis"]==axis]
            status=("special_scope_requires_underlying_disease" if special else "source_reviewed_scheme_reference" if seed else
                    "typing_cue_review_required" if refs else "no_typing_cue_in_extracted_sample" if extracted else "abstract_subtype_evidence_pending")
            rows.append({"code":code,"axis":axis,"status":status,"scheme_ids":seed,"cue_pmids":refs,
                         "linked_abstract_count":len(abstract_ids),"subtype_extracted_abstract_count":len(extracted),
                         "validated_subtypes":0,"validated_novelty":False})
        code_rows.append({"code":code,"label":cat["label"],"chapter":cat["chapter"],"non_disease_or_special":special,
                          "scheme_ids":[s["id"] for s in anchors],"linked_papers":len(ids),
                          "linked_abstracts":len(abstract_ids),"subtype_extracted_abstracts":len(extracted),
                          "axes_with_cues":sum(bool(axis_refs[(code,a)]) for a in AXES),
                          "required_review_fields":REQUIRED if not special else ["underlying_disease_or_defined_phenotype","clinical_scope_applicability"],
                          "validated_novelty":False})
    # Phenotype search links are not parent-category subtype assignments.
    phenotype_rows=[{"query_sha256":r["query_sha256"],"parent_codes":r["parent_codes"],
                     "phenotype_ids":[x["phenotype_id"] for x in r["phenotypes"]],
                     "sample_pmids":r.get("sample_pmids",[]),"status":"clinical_or_subphenotype_scope_review_not_molecular_assignment"}
                    for r in (phenotype or {}).get("rows",[])]
    summary={"codes":len(categories),"disease_codes":sum(not r["non_disease_or_special"] for r in categories.values()),
             "special_codes":sum(r["non_disease_or_special"] for r in categories.values()),"axis_slots":len(rows),
             "axis_status_counts":dict(C.Counter(r["status"] for r in rows)),
             "reviewed_reference_schemes":len(schemes),"codes_with_reference_schemes":sum(bool(r["scheme_ids"]) for r in code_rows),
             "reference_labels":sum(len(s["labels"]) for s in schemes),"reference_pmids":len({p for s in schemes for p in s["source_pmids"]}),
             "papers_scanned":len(records),"papers_with_typing_or_named_cues":len(paper_rows),
             "codes_with_typing_axis_cues":sum(r["axes_with_cues"]>0 for r in code_rows),
             "abstracts_with_subtype_extraction":len(evaluated),
             "abstracts_pending_subtype_extraction":sum(bool(p.get("abstract_available")) and not complete(p) for p in records.values()),
             "paper_named_scheme_links":sum(len(v) for v in named_refs.values()),"separate_subphenotype_queries":len(phenotype_rows),
             "validated_subtype_assignments":0,"validated_mechanisms":0,"validated_novelty":0}
    return {"summary":summary,"reference_schemes":schemes,"categories":code_rows,"axis_evidence":rows,
            "paper_evidence":paper_rows,"separate_subphenotype_evidence":phenotype_rows}
