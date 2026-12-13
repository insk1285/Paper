"""Acquire licensed, version-verified JATS from the NLM PMC Cloud Dataset.
Separate from Europe PMC REST lookup. No attempts on unresolved PMID mappings.
Store actual XML locally, and only receipts in the research repository.
"""
import argparse, collections as C, hashlib, json, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_source_access import inventory, read, write, sha, now, normdoi, xml_receipt

HOST="https://pmc-oa-opendata.s3.amazonaws.com/"
NS={"s":"http://s3.amazonaws.com/doc/2006-03-01/"}
ALLOWED={"CC BY","CC BY-SA","CC0"}
MAX_META=1024*1024
MAX_XML=16*1024*1024
DATASET="NIH NLM NCBI PubMed Central (PMC) Article Datasets - Full-Text Biomedical and Life Sciences Journal Articles on AWS"
DOCUMENTATION="https://pmc-oa-opendata.s3.amazonaws.com/README.txt"

def fetch(url,limit):
    u=urllib.parse.urlsplit(url)
    if u.scheme!="https" or u.netloc!="pmc-oa-opendata.s3.amazonaws.com":raise ValueError("unexpected source")
    with urllib.request.urlopen(url,timeout=25) as f:
        final=urllib.parse.urlsplit(f.geturl())
        if final.scheme!="https" or final.netloc!=u.netloc:raise ValueError("unexpected redirect")
        raw=f.read(limit+1)
    if len(raw)>limit:raise ValueError("source response limit")
    return raw

def version_prefix(pmcid,raw):
    if not re.fullmatch(r"PMC[1-9]\d*",pmcid) or b"<!ENTITY" in raw.upper():raise ValueError("invalid version lookup")
    x=ET.fromstring(raw)
    if x.findtext("s:IsTruncated",namespaces=NS)!="false":raise ValueError("incomplete version listing")
    prefixes=[z.text for z in x.findall("s:CommonPrefixes/s:Prefix",NS)]
    if any(not re.fullmatch(re.escape(pmcid)+r"\.[1-9]\d*/",v or "") for v in prefixes):raise ValueError("unexpected version prefix")
    if len(prefixes)!=len(set(prefixes)):raise ValueError("duplicate version")
    return max(prefixes,key=lambda k:int(k.rstrip("/").rsplit(".",1)[1])) if prefixes else None

def evaluate(record,prefix,m):
    pmc=record["pmcid"];version=int(prefix.rstrip("/").rsplit(".",1)[1])
    if str(m["pmid"])!=record["pmid"] or m["pmcid"]!=pmc or m["version"]!=version:raise ValueError("cloud metadata identity mismatch")
    if record.get("doi") and normdoi(m.get("doi"))!=normdoi(record["doi"]):raise ValueError("cloud DOI mismatch")
    if m.get("is_retracted") is not False:return "retraction_review",None
    if m.get("is_pmc_openaccess") is not True:return "not_oa_subset_manual_review",None
    if m.get("license_code") not in ALLOWED:return "license_review_required",None
    url=urllib.parse.urlsplit(m["xml_url"])
    expected="/"+prefix+prefix.rstrip("/")+".xml"
    if url.scheme!="s3" or url.netloc!="pmc-oa-opendata" or url.path!=expected or url.fragment:raise ValueError("unexpected XML path")
    q=urllib.parse.parse_qs(url.query)
    if set(q)!={"md5"} or len(q["md5"])!=1 or not re.fullmatch(r"[0-9a-f]{32}",q["md5"][0]):raise ValueError("missing XML MD5")
    return "permitted_xml",{"url":HOST+expected.lstrip("/"),"md5":q["md5"][0]}

def acquire(record,store):
    pmc=record["pmcid"]
    url=HOST+"?"+urllib.parse.urlencode({"list-type":"2","prefix":pmc+".","delimiter":"/","max-keys":100})
    raw=fetch(url,MAX_META);prefix=version_prefix(pmc,raw)
    rec={"pmid":record["pmid"],"pmcid":pmc,"source_evidence_sha256":record["source_evidence_sha256"],"source_dataset":DATASET,"source_documentation":DOCUMENTATION,"retrieved_at":now(),"version_listing_sha256":sha(raw),"saved":False,"full_text_reviewed":False}
    if not prefix:return rec|{"status":"cloud_version_unavailable"}
    time.sleep(.25)
    meta_url=HOST+prefix+prefix.rstrip("/")+".json"
    raw=fetch(meta_url,MAX_META);m=json.loads(raw)
    status,xml=evaluate(record,prefix,m)
    rec.update(version=m["version"],metadata_url=meta_url,metadata_sha256=sha(raw),license_code=m.get("license_code"),status=status)
    if not xml:return rec
    time.sleep(.25)
    raw=fetch(xml["url"],MAX_XML)
    if hashlib.md5(raw).hexdigest()!=xml["md5"]:raise ValueError("XML checksum mismatch")
    r=xml_receipt(record|{"xml_fetch_allowed":True,"version":m["version"]},raw)
    rec.update(r,xml_url=xml["url"],xml_md5=xml["md5"],source_evidence_sha256=record["source_evidence_sha256"],saved=False)
    if r["status"]!="oa_xml_retrieved_sections_indexed":return rec
    # Both metadata license and exact XML license must allow declared use.
    expected={"CC BY":"by","CC BY-SA":"by-sa","CC0":"zero"}[m["license_code"]]
    if not all(("/licenses/"+expected+"/" in u if expected!="zero" else "/publicdomain/zero/" in u) for u in r["license_urls"]):
        return rec|{"status":"license_disagreement_review","saved":False}
    store.mkdir(parents=True,exist_ok=True)
    f=store/(prefix.rstrip("/")+".xml")
    if f.exists() and sha(f.read_bytes())!=r["xml_sha256"]:raise ValueError("local XML version conflict")
    f.write_bytes(raw)
    if sha(f.read_bytes())!=r["xml_sha256"]:raise ValueError("local XML readback mismatch")
    return rec|{"saved":True,"local_file_name":f.name}

def run(digest,access_checkpoint,output,store,seconds,live=False):
    source,items=inventory(digest);access=read(access_checkpoint)
    rows={r["pmid"]:r for r in items}
    candidates=[r for r in items if r["pmid"] in access["records"] and access["records"][r["pmid"]]["source_evidence_sha256"]==r["source_evidence_sha256"] and access["records"][r["pmid"]]["access_status"]=="oa_xml_candidate_license_check_required"]
    p=output/"checkpoint.json";cp=read(p) if p.exists() else {"version":1,"records":{},"cloud_hold":None}
    if live and cp["cloud_hold"]:raise ValueError("cloud source hold requires separate review")
    start=time.monotonic();attempted=0;stop="offline_only"
    if live:
        stop="complete"
        for item in candidates:
            pmid=item["pmid"];existing=cp["records"].get(pmid)
            if existing and existing["source_evidence_sha256"]==item["source_evidence_sha256"]:
                if existing.get("saved"):
                    f=store/existing["local_file_name"]
                    if not f.exists() or sha(f.read_bytes())!=existing["xml_sha256"]:raise ValueError("local source cache readback failed")
                continue
            if time.monotonic()-start>=seconds:stop="elapsed_budget";break
            attempted+=1
            try:
                r=acquire(access["records"][pmid],store)

            except ValueError as e:
                r={"pmid":pmid,"pmcid":access["records"][pmid]["pmcid"],"source_evidence_sha256":item["source_evidence_sha256"],"status":"article_verification_unresolved","message":str(e)[:200],"saved":False,"full_text_reviewed":False,"retrieved_at":now()}
            except Exception as e:
                cp["cloud_hold"]={"pmid":pmid,"type":type(e).__name__,"http_status":getattr(e,"code",None),"retry_after_present":bool(getattr(e,"headers",None) and e.headers.get("Retry-After")),"message":str(e)[:200],"at":now()}
                stop="cloud_hold";write(p,cp);break
            cp["records"][pmid]=r;write(p,cp)
            print("PMC_CLOUD_PROGRESS",json.dumps({"pmid":pmid,"status":r["status"],"saved":r["saved"],"license_code":r.get("license_code")}),flush=True)
            time.sleep(.5)
    current=[cp["records"][r["pmid"]] for r in candidates if r["pmid"] in cp["records"] and cp["records"][r["pmid"]]["source_evidence_sha256"]==r["source_evidence_sha256"]]
    s={"source_run":source,"candidate_pmids":len(candidates),"processed_pmids":len(current),"pending_pmids":len(candidates)-len(current),"attempted":attempted,"status_counts":dict(C.Counter(x["status"] for x in current)),"recorded_TH_xml_receipts":sum(x["saved"] for x in current),"recorded_TH_xml_bytes":sum(x["bytes"] for x in current if x["saved"]),"verified_local_xml":sum(x["saved"] for x in current) if live else 0,"verified_xml_bytes":sum(x["bytes"] for x in current if x["saved"]) if live else 0,"stop":stop,"cloud_hold":cp["cloud_hold"],"europe_pmc_hold_preserved":bool(access.get("source_hold")),"full_text_appraised":0,"validated_novelty":0}
    write(output/"summary.json",s);write(output/"receipts.json",current)
    print("PMC_CLOUD_ACQUISITION",json.dumps(s),flush=True)
    return s

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("digest","access-checkpoint","output","store"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--seconds",type=int,default=90);p.add_argument("--live",action="store_true")
    a=p.parse_args();s=run(a.digest,a.access_checkpoint,a.output,a.store,a.seconds,a.live)
    if s["stop"]=="cloud_hold":raise SystemExit(2)
if __name__=="__main__":main()
