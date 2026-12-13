"""Triage all available priority abstracts into nonexclusive scope/role cues.

An exact phrase is a navigation aid, not a disease-scope adjudication.
Unmatched titles/abstracts remain in the queue. No cap or novelty inference.
"""
import argparse, collections as C, json, re, unicodedata
from pathlib import Path
from icd_other_linked_learning_inventory import rows,load,write,hash_file

# Narrow reviewed phenotype aliases. A match never validates an entire parent code.
ALIASES={
"A17":["tuberculous meningitis"],"D76":["hemophagocytic lymphohistiocytosis","haemophagocytic lymphohistiocytosis"],
"C84":["peripheral t cell lymphoma","cutaneous t cell lymphoma","mycosis fungoides","sezary syndrome"],
"C54":["endometrial cancer","endometrial carcinoma"],"E71":["methylmalonic acidemia","methylmalonic acidaemia","propionic acidemia","propionic acidaemia"],
"Q44":["biliary atresia"],"G60":["charcot marie tooth"],"A01":["typhoid fever","paratyphoid fever","salmonella typhi","typhoid conjugate vaccine"],
"B65":["schistosomiasis","schistosome"],"D72":["hypereosinophilic syndrome"],
"E72":["primary hyperoxaluria"],"Q85":["neurofibromatosis type 1","plexiform neurofibroma"],
"C88":["waldenstrom macroglobulinemia","waldenstrom macroglobulinaemia"],
"D66":["hemophilia a","haemophilia a"],"D67":["hemophilia b","haemophilia b"],"G70":["myasthenia gravis"],
"M30":["eosinophilic granulomatosis with polyangiitis","churg strauss syndrome"],
"E76":["hunter syndrome","mucopolysaccharidosis ii","mucopolysaccharidosis type ii"],
"J62":["silicosis"],"I87":["post thrombotic syndrome"],"I48":["atrial fibrillation","atrial flutter"],
"C71":["glioblastoma","glioma"],"F17":["nicotine dependence","tobacco use disorder","smoking cessation"],
"F10":["alcohol use disorder","alcohol dependence"],"F11":["opioid use disorder","opioid dependence"],
"F43":["post traumatic stress disorder","posttraumatic stress disorder","adjustment disorder"],
"K05":["periodontitis","gingivitis"],"N40":["benign prostatic hyperplasia"],"A39":["meningococcal infection","meningococcal disease"],
"A83":["japanese encephalitis"],"B02":["herpes zoster"],"A80":["poliomyelitis","poliovirus vaccine"],
"K91":["pouchitis"],"Q87":["prader willi syndrome"],"G23":["progressive supranuclear palsy","multiple system atrophy"],
"C49":["soft tissue sarcoma"],"F53":["postpartum depression","postnatal depression"],"O60":["preterm birth","preterm labour","preterm labor"],
"M79":["fibromyalgia"],"D47":["essential thrombocythemia","essential thrombocythaemia"],"E22":["acromegaly","hyperprolactinemia"],
"E23":["hypopituitarism"],"B08":["molluscum contagiosum"],"G31":["dementia with lewy bodies"],
"A30":["leprosy","hansen disease"],"A84":["tick borne encephalitis"],"N87":["cervical dysplasia","cervical intraepithelial neoplasia"],
"C96":["systemic mastocytosis"],"D68":["von willebrand disease"],"G72":["inclusion body myositis"],
"H18":["keratoconus"],"M61":["fibrodysplasia ossificans progressiva"],"Q78":["osteogenesis imperfecta"],
"H90":["sensorineural hearing loss","conductive hearing loss"],"H72":["tympanic membrane perforation"],
"L57":["actinic keratosis"],"I62":["subdural hematoma"],"G50":["trigeminal neuralgia"],
"B01":["varicella","chickenpox"],"J00":["common cold"],"C10":["oropharyngeal cancer","oropharyngeal carcinoma"],
"J30":["allergic rhinitis"],"N76":["bacterial vaginosis"],"P22":["neonatal respiratory distress syndrome"],
"D74":["methemoglobinemia","methaemoglobinaemia"],"E34":["carcinoid syndrome"],"H43":["vitreous hemorrhage","vitreous haemorrhage"],
"L89":["pressure ulcer","pressure injury"],"I73":["peripheral arterial disease","critical limb ischemia"],"M77":["lateral epicondylitis"],
"I47":["ventricular tachycardia","supraventricular tachycardia"],"F63":["gambling disorder"],"F14":["cocaine use disorder"],
"F12":["cannabis use disorder"],"F34":["persistent depressive disorder","dysthymia"],"F40":["social anxiety disorder","specific phobia"],
"F41":["generalized anxiety disorder","panic disorder"],"N25":["renal tubular acidosis"],"N23":["renal colic"],
"Q82":["pseudoxanthoma elasticum"],"C23":["gallbladder cancer","gallbladder carcinoma"],"N60":["cyclic mastalgia"],
}
def normalize(s):
    s=unicodedata.normalize("NFKD",s or "").casefold()
    return " "+" ".join(re.findall(r"[a-z0-9]+","".join(c for c in s if not unicodedata.combining(c))))+" "
def matches(text,terms):
    return [t for t in terms if normalize(t).strip() and normalize(t) in text]
def anchors(c,label):
    terms=list(ALIASES.get(c,[]))
    # Avoid generic residual categories, broad labels and qualified fragments.
    if not re.search(r"\b(other|unspecified|elsewhere|multiple|not|due to)\b",label,re.I) and not re.search(r"[\[\](),;]",label) and len(normalize(label).strip())>=8:
        terms.append(label)
    return list(dict.fromkeys(terms))
def role_cues(m,title,abstract):
    p={v.casefold() for v in m.get("publication_types",[])}
    cues=[]
    if any(v in p for v in ("retracted publication","retraction of publication","published erratum","expression of concern")):cues.append("integrity_review")
    if "protocol" in title or "clinical trial protocol" in p:cues.append("protocol_candidate")
    if p&{"systematic review","meta-analysis","review"}:cues.append("synthesis_candidate")
    if "randomized controlled trial" in p:cues.append("randomized_trial_candidate")
    elif any("clinical trial" in v for v in p):cues.append("clinical_trial_candidate")
    if re.search(r"\b(post hoc|posthoc|subgroup analysis|secondary analysis|ancillary|extension study|long term follow up)\b",title):cues.append("nested_or_followup_candidate")
    if re.search(r"\b(gene expression|transcriptom\w*|proteom\w*|metabolom\w*|single cell|spatial transcriptom\w*|genotyp\w*|molecular|biomarker\w*)\b",title+" "+abstract):cues.append("mechanistic_or_marker_candidate")
    return cues or ["other_unclassified"]
def build(scope,acq,metadata,out):
    cats=load(scope/"category_abstract_candidates.json")
    a={r["pmid"]:r for r in rows(acq/"abstract_records.jsonl") if r["abstract_sections"]}
    meta={r["pmid"]:r for r in rows(metadata) if r["pmid"] in a}
    if set(meta)!=set(a):raise ValueError("missing metadata")
    out.mkdir(parents=True,exist_ok=True)
    per=[];total=C.Counter();roles=C.Counter();seen=set()
    with (out/"scope_triage_queue.jsonl").open("w",encoding="utf-8",newline="\n") as f:
        for cat in cats:
            c=cat["code"];terms=anchors(c,cat["label"]);counts=C.Counter()
            for i in cat["abstract_candidate_pmids"]:
                if (c,i) in seen:raise ValueError("duplicate code PMID")
                seen.add((c,i))
                m=meta[i];r=a[i];title=normalize(m["title"]);ab=normalize(" ".join(s["text"] for s in r["abstract_sections"]))
                tm=matches(title,terms);am=matches(ab,terms)
                route="title_anchor_candidate" if tm else "abstract_anchor_candidate" if am else "no_anchor_manual_scope_review" if terms else "alias_curation_required"
                cues=role_cues(m,title,ab);roles.update(cues);counts[route]+=1
                rec={"code":c,"pmid":i,"title":m["title"],"title_anchors":tm,"abstract_anchors":am,"scope_cue":route,"role_cues":cues,"source_xml_sha256":r["source_xml_sha256"],"scope_validated":False,"scientific_claim_validated":False}
                f.write(json.dumps(rec,ensure_ascii=False,separators=(",",":"))+"\n")
            if counts:
                total.update(counts);per.append({"code":c,"label":cat["label"],"acquisition_aware_route":cat["acquisition_aware_route"],"anchors":terms,"cue_counts":dict(counts)})
    if {i for c,i in seen}!=set(a):raise ValueError("lost abstracts")
    summary={"unique_abstracts":len(a),"code_pmid_pairs":len(seen),"codes_with_abstracts":len(per),"scope_cue_counts":dict(total),"role_cue_counts_nonexclusive":dict(roles),"explicit_alias_codes":len(ALIASES),"codes_with_any_anchor_cue":sum(bool(x["cue_counts"].get("title_anchor_candidate") or x["cue_counts"].get("abstract_anchor_candidate")) for x in per),"validated_scopes":0,"discarded_abstracts":0,"validated_novelty":0,"notes":"Narrow phrase matches are not relevance or subtype classification. Unmatched records retained. Trial and mechanistic role cues may overlap. No count cap.","source_hashes":{"scope":hash_file(scope/"category_abstract_candidates.json"),"abstracts":hash_file(acq/"abstract_records.jsonl"),"metadata":hash_file(metadata)}}
    write(out/"summary.json",summary);write(out/"category_triage.json",per)
    print(json.dumps(summary,sort_keys=True),flush=True)
    return summary
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("scope","acq","metadata","out"):p.add_argument("--"+n,type=Path,required=True)
    v=p.parse_args();build(v.scope,v.acq,v.metadata,v.out)
