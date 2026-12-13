"""Offline ICD mapping review packets and exact PubMed query reconciliation.

No automatic mapping validation, query broadening or live PubMed requests.
"""
import argparse
import collections as C
import hashlib
import json
import re
from pathlib import Path
from icd_offline_batch import inputs, mapping, O
from icd_baseline_followup import keyed, read_json, phrase, write_csv
from icd_full_scope import SPECIAL_TRACKS, grouped_queries
from icd_mesh_candidates import normalize
from icd_checkpoint_collect import make_tasks, digest
import icd_scope

RESIDUAL=re.compile(r"\b(other|unspecified|not elsewhere classified|not elsewhere specified|multiple|ill-defined|unknown)\b",re.I)
COMPOSITE=re.compile(r"\b(and|or|with|without|due to|following|associated with|in diseases classified elsewhere)\b",re.I)
RESERVED=re.compile(r"^Emergency use of U[0-9]{2}$|^Reserved(?: for .*)?$|^Code not used$",re.I)
REFERENCE=re.compile(r"(?<![A-Za-z])[A-Z][0-9]{2}\.[0-9A-Z-]+[+*†]?(?=\s|$|[),])")
SPELL={"anaemia":"anemia","anaemias":"anemias","haemorrhage":"hemorrhage",
       "haemorrhagic":"hemorrhagic","haematological":"hematological","haematopoietic":"hematopoietic",
       "haemoglobin":"hemoglobin","haematuria":"hematuria","haemolytic":"hemolytic",
       "oedema":"edema","tumour":"tumor","tumours":"tumors","foetus":"fetus",
       "foetal":"fetal","leukaemia":"leukemia","leucocytes":"leukocytes","ischaemic":"ischemic",
       "ischaemia":"ischemia","paediatric":"pediatric","diarrhoea":"diarrhea",
       "oesophagus":"esophagus","oesophageal":"esophageal","goitre":"goiter",
       "dyslipidaemia":"dyslipidemia","hyperlipidaemia":"hyperlipidemia","hypoglycaemia":"hypoglycemia"}

def text_variants(label):
    # Do not strip qualifiers, split composites or automatically use abbreviations alone.
    cleaned=" ".join(label.replace("["," ").replace("]"," ").split())
    if any(x in cleaned for x in '"\r\n') or not normalize(cleaned):return []
    variants=[{"term":cleaned,"basis":"WHO_label_literal_syntax_normalized","validated":False}]
    changed=re.sub(r"\b[a-zA-Z]+\b",lambda m:SPELL.get(m.group(0).lower(),m.group(0)),cleaned)
    if changed.casefold()!=cleaned.casefold():
        variants.append({"term":changed,"basis":"orthographic_variant_only","validated":False})
    return variants

def packet(row,lex,ont,existing,audit,scope_v2=False):
    # scope_v2 applies icd_scope corrections; frozen collection stages keep the v1 default.
    who_label=row["label"]
    if scope_v2:row=icd_scope.corrected(row)
    c=row["code"];label=row["label"];special=row["non_disease_or_special"]
    flags=[]
    if RESIDUAL.search(label):flags.append("residual_or_unspecified_scope")
    if COMPOSITE.search(label):flags.append("compound_or_qualified_scope")
    if REFERENCE.search(label) or re.search(r"[A-Z][0-9]{2}\.-",label):flags.append("cross_reference_review")
    if "[" in label or "]" in label:flags.append("bracket_scope_review")
    if ont["status"] in ("ontology_lexical_conflict","ontology_ambiguous","lexical_scope_review"):
        flags.append("ontology_or_lexical_conflict")
    if special:flags.append("track_specific_applicability")
    reserved=row["placeholder"] if scope_v2 else bool(RESERVED.fullmatch(label.strip()))
    if reserved:flags.append("reserved_code_no_disease_query")
    if scope_v2 and label!=who_label:flags.append("search_label_replaces_placeholder_who_label")
    variants=[] if reserved else text_variants(label)
    draft=None
    if variants and "cross_reference_review" not in flags:
        # Draft literal only. Never equate variants with a verified disease mapping.
        draft=phrase(variants[0]["term"],"tiab")
    direct=[]
    for h in lex["mesh_candidates"]:
        direct.append({"mesh_id":h["mesh_id"],"mesh_label":h["mesh_label"],"basis":"archived_lexical_match","validated":False})
    status=("existing_provisional_mapping" if existing else ("placeholder_excluded" if scope_v2 else "reserved_scope_review") if reserved else
            "special_track_review" if special else "manual_scope_review" if flags else
            "ontology_evidence_review" if direct or ont["mondo_ids"] or ont["ontology_mesh_ids"] or ont["subcategory_evidence"] else
            "literal_candidate_review")
    extra={"who_label":who_label,"scope_version":icd_scope.SCOPE_VERSION,"in_denominator":not reserved} if scope_v2 else {}
    return {"code":c,"label":label,**extra,"chapter":row["chapter"],"block":row.get("parent"),
        "research_track":SPECIAL_TRACKS[row["chapter"]] if special or reserved else "disease_mechanism_clinical",
        "mapping_status":status,"baseline_decision":audit["decision"],"scope_flags":flags,
        "literal_variants":variants,"literal_draft":draft,"existing_provisional_query":existing["query_base"] if existing else None,
        "archived_lexical_candidates":direct,"archived_mondo_ids":ont["mondo_ids"],
        "archived_ontology_mesh_ids":ont["ontology_mesh_ids"],"archived_exact_chains":ont["exact_chains"],
        "archived_subcategory_evidence":ont["subcategory_evidence"],"ontology_status":ont["status"],
        "dispatch_status":"hold_pending_mapping_and_source_review","validated_mapping":False,
        "verified_zero":False,"novelty_validated":False}

def packets(root,out,track):
    m,counts,_,queue=inputs(root);plan,review,_,_=mapping(root,m,counts)
    base=root/O/"icd-ontology-crosswalk"
    lex=keyed(read_json(base/"out/lexical/mesh_candidates.json")["rows"])
    ont=keyed(read_json(base/"results/ontology_crosswalk.json")["rows"])
    ready=keyed(plan["rows"]);audit=keyed(queue)
    if set(keyed(m["rows"]))!=set(lex) or set(lex)!=set(ont):raise ValueError("source coverage mismatch")
    scope=icd_scope.check_counts(m["rows"])
    every=[packet(r,lex[r["code"]],ont[r["code"]],ready.get(r["code"]),audit[r["code"]],scope_v2=True) for r in m["rows"]]
    rows=[r for r in every if r["research_track"]==track]
    if not rows:raise ValueError("empty track")
    (out/"mapping_packets.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    flat=[{k:v for k,v in r.items() if not isinstance(v,list)}|{"scope_flags":";".join(r["scope_flags"]),
        "variant_count":len(r["literal_variants"]),"lexical_candidates":len(r["archived_lexical_candidates"]),
        "ontology_mesh_ids":";".join(r["archived_ontology_mesh_ids"])} for r in rows]
    write_csv(out/"mapping_review_queue.csv",flat,list(flat[0]))
    return {"mode":"mapping_packets","track":track,"scope_version":icd_scope.SCOPE_VERSION,"inventory_scope_counts":scope,
        "categories":len(rows),"active_categories":sum(r["in_denominator"] for r in rows),
        "placeholder_codes":sum(not r["in_denominator"] for r in rows),"existing_provisional":sum(bool(r["existing_provisional_query"]) for r in rows),
        "new_literal_drafts":sum(bool(r["literal_draft"]) and not r["existing_provisional_query"] for r in rows),
        "new_codes_with_ontology_or_lexical_evidence":sum(not r["existing_provisional_query"] and bool(r["archived_lexical_candidates"] or r["archived_mondo_ids"] or r["archived_ontology_mesh_ids"] or r["archived_subcategory_evidence"]) for r in rows),
        "orthographic_variant_codes":sum(len(r["literal_variants"])>1 for r in rows),
        "reserved_codes":sum("reserved_code_no_disease_query" in r["scope_flags"] for r in rows),
        "codes_without_literal_draft":sum(not r["literal_draft"] for r in rows),
        "status_counts":dict(C.Counter(r["mapping_status"] for r in rows)),
        "validated_mappings":0,"new_pubmed_requests":0}

ARCHIVE_SOURCES=(("48265583773","full-icd-part-*/part-*.jsonl"),
                 ("48261013954","icd-part-*/part-*.jsonl"),
                 ("48262035004","question-part-*/question-*.jsonl"))

def historical(root,manifest):
    result=C.defaultdict(list)
    for run,pattern in ARCHIVE_SOURCES:
        files=sorted((root/run).glob(pattern))
        if not files:raise ValueError("missing archive shards "+run)
        for path in files:
            for line in path.read_text(encoding="utf-8").splitlines():
                r=json.loads(line)
                if r.get("source_sha256",r.get("icd_sha256"))!=manifest["source_sha256"] or r["snapshot_date"]!=manifest["snapshot_date"]:
                    raise ValueError("archive source mismatch")
                result[(r["code"],r["query"])].append({"run":run,"metric":r["metric"],"status":r["status"],
                    "count":r.get("count"),"retrieved_at":r.get("retrieved_at"),
                    "clean":r["status"]=="ok" and type(r.get("count")) is int and r["count"]>=0 and
                        not any(r.get("warnings",{}).values()) and not any(r.get("query_errors",{}).values())})
    return result

def disposition(history,reserved):
    if reserved:return "existing_checkpoint_plan"
    clean=[r for r in history if r["clean"]]
    if len({r["count"] for r in clean})>1:return "archive_count_conflict"
    if clean and len(clean)==len(history):return "archive_clean_reuse_review"
    if history:return "archive_warning_or_error_review"
    return "no_archived_match"

def reconcile(root,out,plan_root):
    m,counts,_,_=inputs(root);plan,_,_,_=mapping(root,m,counts)
    h=historical(root,m);tasks=make_tasks(plan_root);sha=digest(tasks)
    if sha!="2113d64fd2d1bd7b93cd02e9ce151dbd16b373b40cef1374b1b5b337a69d3de5":
        raise ValueError("pinned checkpoint plan changed")
    existing=C.defaultdict(list)
    for t in tasks:existing[(t["code"],t["query"])].append(t["kind"]+":"+t["metric"])
    rows=[]
    for mapped in plan["rows"]:
        for q in grouped_queries(mapped,plan["snapshot_date"]):
            k=(q["code"],q["query"]);hits=h.get(k,[]);reserved=existing.get(k,[])
            rows.append({**q,"archive_matches":hits,"checkpoint_metrics":reserved,
                "reconciliation_status":disposition(hits,reserved),"dispatch_status":"hold_pending_live_checkpoint_and_mapping_review"})
    assert len(rows)==8288 and len({(r["code"],r["query"]) for r in rows})==len(rows)
    (out/"query_reconciliation.jsonl").write_text("".join(json.dumps(r,ensure_ascii=False)+"\n" for r in rows),encoding="utf-8")
    return {"mode":"reconcile","planned_exact_queries":len(rows),"checkpoint_planned":len(tasks),
        "checkpoint_plan_sha256":sha,"archive_exact_keys":len(h),
        "archive_matched_queries":sum(bool(r["archive_matches"]) for r in rows),
        "checkpoint_overlapping_queries":sum(bool(r["checkpoint_metrics"]) for r in rows),
        "status_counts":dict(C.Counter(r["reconciliation_status"] for r in rows)),
        "validated_mappings":0,"new_pubmed_requests":0}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=Path("migration/evidence"))
    p.add_argument("--output",type=Path,required=True);p.add_argument("--track")
    p.add_argument("--plan-root",type=Path);a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    if bool(a.track)==bool(a.plan_root):p.error("select track or pinned plan root")
    s=packets(a.root,a.output,a.track) if a.track else reconcile(a.root,a.output,a.plan_root)
    (a.output/"summary.json").write_text(json.dumps(s,indent=2)+"\n",encoding="utf-8")
    print("MAPPING_EXPANSION_SUMMARY",json.dumps(s))
if __name__=="__main__":main()
