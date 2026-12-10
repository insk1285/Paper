"""Validate and compile existing-evidence research concepts without network requests."""
import csv,hashlib,json
from pathlib import Path
A=Path("migration/evidence")
R=Path("research/icd/archived_concepts_v1.json")
def read(p):return json.loads(p.read_text(encoding="utf-8"))
def main():
    registry=read(R)
    source=read(A/"48296872962/icd-abstract-review-pilot/abstract_review.json")
    geo=read(A/"48296062006/icd-public-data-evidence/geo_pilot.json")
    gaps=read(A/"48365495817/icd-archived-review/archived_review.json")
    protocols=read(A/"48301488143/icd-analysis-protocols/analysis_protocols.json")
    papers={(p["code"],r["pmid"]):r for p in source for group in p["papers"] for r in group["records"]}
    series={(p["code"],r["accession"]):r for p in geo for r in p["sampled_series"]}
    pidx={(r["code"],r["question"]):r for r in protocols["protocols"]}
    gidx={(r["code"],scope,r.get("technology") or r["question"]):r for scope,rows in (("technology",gaps["technology_gaps"]),("question",gaps["question_gaps"])) for r in rows}
    concepts=registry["concepts"]
    assert len(concepts)==len({c["id"] for c in concepts})==6
    output=[]
    for c in concepts:
        assert all(c.get(k) for k in ("hypothesis","population","comparison","exposure","endpoint","analysis","required_data","stop_rules","novelty_question","evidence_limit","next_step"))
        assert c["status"]=="hold_pending_review"
        assert not any(c[k] for k in ("novelty_validated","dataset_access_verified","analysis_executed"))
        p=pidx[c["code"],c["question"]]
        refs=[papers[c["code"],pmid] for pmid in c["pmids"]]
        data=[series[c["code"],acc] for acc in c["geo_accessions"]]
        anchor=c["gap_anchor"]
        gap=gidx[c["code"],anchor["scope"],anchor["name"]] if anchor else None
        if c["basis"]=="gap_screen_only":assert gap and not refs and not data
        elif c["basis"]=="archived_paper_metadata":assert refs
        elif c["basis"]=="archived_geo_metadata":assert data
        else:raise ValueError("unsupported basis")
        output.append(dict(c,source_papers=[{k:r.get(k) for k in ("pmid","doi","title","source","priority")} for r in refs],
            source_geo=[{k:r.get(k) for k in ("accession","title","sample_count","url")} for r in data],
            source_gap=gap,protocol_anchor=p["primary_method"],protocol_anchor_is_not_exact_design=True,
            power_required_inputs=p["power_required_inputs"],power_result=None))
    summary=dict(concepts=len(output),p0=sum(c["priority"]=="P0" for c in output),paper_anchored=sum(bool(c["source_papers"]) for c in output),geo_anchored=sum(bool(c["source_geo"]) for c in output),gap_only=sum(c["basis"]=="gap_screen_only" for c in output),unique_pmid_references=len({r["pmid"] for c in output for r in c["source_papers"]}),geo_accession_references=len({r["accession"] for c in output for r in c["source_geo"]}),validated_novelty_claims=0,verified_dataset_access=0,new_literature_requests=0)
    out=Path("result");out.mkdir(exist_ok=True)
    (out/"research_dossiers.json").write_text(json.dumps({"summary":summary,"source_registry_sha256":hashlib.sha256(R.read_bytes()).hexdigest(),"concepts":output},ensure_ascii=False,indent=2)+"\n")
    with (out/"review_queue.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["id","code","title","priority","basis","endpoint","evidence_limit","next_step","status"]);w.writeheader()
        for c in output:w.writerow({k:c[k] for k in w.fieldnames})
    print("CONCEPT_SUMMARY",json.dumps(summary))
if __name__=="__main__":main()
