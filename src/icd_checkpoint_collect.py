"""Checkpointed destination-only PubMed collection."""
import argparse, datetime as dt, hashlib, json, os, time
import urllib.error, urllib.parse, urllib.request
from pathlib import Path
from zoneinfo import ZoneInfo
from icd_precision_screen import queries

def key(t): return (t["kind"],t["code"],t["metric"],t["query"])
def in_window(now=None):
    tz=ZoneInfo("America/New_York")
    n=dt.datetime.now(tz) if now is None else now.astimezone(tz)
    return n.weekday()>=5 or n.hour>=21 or n.hour<5

def make_tasks(root):
    tasks=[]
    for p in sorted((root/"recovery").glob("recover-shard-*.json")):
        for r in json.loads(p.read_text()):
            if not r["special_scope"]:
                tasks.append(dict(kind="baseline",code=r["code"],metric=r["metric"],query=r["query"]))
    assert len(tasks)==648
    p=json.loads((root/"precision/priority_precision_manifest.json").read_text())
    assert len(p["rows"])==p["category_count"]==18
    assert all(not r["validated"] and not r["non_disease_or_special"] for r in p["rows"])
    priority=[dict(kind="precision",code=r["code"],metric=k,query=q) for r in p["rows"] for k,q in queries(r,p["snapshot_date"]).items()]
    assert len(priority)==234
    tasks=priority+tasks
    assert len(set(map(key,tasks)))==882
    return tasks

def digest(tasks):
    return hashlib.sha256(json.dumps(tasks,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()).hexdigest()

def restore(path,tasks,h):
    allowed=set(map(key,tasks));done={}
    for line in path.read_text().splitlines():
        r=json.loads(line)
        if r["plan_sha256"]!=h or key(r) not in allowed: raise ValueError("checkpoint mismatch")
        if r["status"] in ("ok","query_warning"):
            if type(r["count"]) is not int or r["count"]<0: raise ValueError("invalid count")
            done[key(r)]=r
    return done

def check_resume(summary, tasks, h, done):
    """Fail closed on mismatched or incomplete checkpoint metadata."""
    if summary.get("plan_sha256")!=h or summary.get("planned")!=len(tasks):
        raise ValueError("checkpoint summary plan mismatch")
    expected={"remaining":len(tasks)-len(done),
              "clean":sum(r["status"]=="ok" for r in done.values()),
              "warnings":sum(r["status"]=="query_warning" for r in done.values()),
              "baseline_returned":sum(r["kind"]=="baseline" for r in done.values()),
              "precision_returned":sum(r["kind"]=="precision" for r in done.values())}
    if any(summary.get(k)!=v for k,v in expected.items()):
        raise ValueError("checkpoint summary count mismatch")
    if summary.get("stop") not in {"complete","outside_ncbi_window","source_stop","source_reconciliation_required","batch_limit"}:
        raise ValueError("unknown prior stop reason")
    if (summary["stop"]=="complete")!=(expected["remaining"]==0):
        raise ValueError("checkpoint completion mismatch")

def scheduled_hold(summary):
    # Source errors and legacy-source uncertainty need explicit manual review.
    return summary is not None and summary["stop"] in {
        "source_stop", "source_reconciliation_required"}

def sample_ids(payload,count):
    ids=payload.get("idlist")
    if not isinstance(ids,list) or len(ids)>min(10,count) or any(not isinstance(x,str) or not x.isdigit() or int(x)<=0 for x in ids) or len(set(ids))!=len(ids):
        raise ValueError("invalid PMID sample")
    return ids

def esearch_shape(payload,raw,retry_after=None):
    """Classify structural failures without recording arbitrary source text."""
    def fail(category,**extra):
        return dict(status="source_stop",count=None,error_category=category,
            response_sha256=hashlib.sha256(raw).hexdigest(),retry_after=retry_after,**extra)
    if not isinstance(payload,dict):return fail("esearch_invalid_envelope")
    if any(k.lower() in {"error","errors","message"} for k in payload):
        return fail("esearch_source_reported_error")
    r=payload.get("esearchresult")
    if not isinstance(r,dict):return fail("esearch_missing_result")
    if "count" not in r:
        expected={"retmax","retstart","idlist","translationset","querytranslation","translationstack","warninglist","errorlist","querykey","webenv"}
        # Only a structurally recognizable response without explicit notices
        # qualifies for one bounded retry. Unknown/explicit errors stay held.
        retryable=(bool(set(r)&{"retmax","retstart","idlist"}) and set(r)<=expected
            and not r.get("warninglist") and not r.get("errorlist"))
        return fail("esearch_missing_count",retryable_shape=retryable)
    n=r["count"]
    if type(n) is not int and not (isinstance(n,str) and n.isascii() and n.isdecimal()):
        return fail("esearch_invalid_count")
    if int(n)<0:return fail("esearch_invalid_count")
    return None

def _fetch_once(q):
    params=dict(db="pubmed",term=q,retmode="json",retmax=10,sort="relevance",tool="ICDResearchEvidence")
    if os.environ.get("NCBI_EMAIL"):params["email"]=os.environ["NCBI_EMAIL"]
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+urllib.parse.urlencode(params)
    time.sleep(1.2)
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0"})
        with urllib.request.urlopen(req,timeout=45) as f:
            raw=f.read(2000001);retry_after=f.headers.get("Retry-After")
        if len(raw)>2000000:raise ValueError("oversized")
        d=json.loads(raw)
        failure=esearch_shape(d,raw,retry_after)
        if failure:return failure
        r=d["esearchresult"];n=int(r["count"])
        w=r.get("warninglist",{});e=r.get("errorlist",{})
        from icd_query_evidence import classify,only_no_items
        # For a candidate zero, validate the actual returned sample rather than
        # silently discarding IDs. Other warnings remain untrusted.
        ids=sample_ids(r,n) if (not w and not e) or (n==0 and only_no_items(w,e)) else []
        answer=dict(status="query_warning" if w or e else "ok",count=n,warnings=w,query_errors=e,query_translation=r.get("querytranslation",""),response_sha256=hashlib.sha256(raw).hexdigest(),sample_pmids=ids,sample_complete=not w and not e and n==len(ids),sample_sort="relevance")
        answer["count_evidence_status"]=classify(answer,q)[0]
        return answer
    except urllib.error.HTTPError as e:
        return dict(status="source_stop",count=None,http_status=e.code,retry_after=e.headers.get("Retry-After"))
    except (OSError,ValueError,KeyError,TypeError) as e:
        return dict(status="source_stop",count=None,error=str(e))

# A bounded retry applies only to read-only ESearch requests. Rate limits,
# Retry-After, explicit errors and identity failures remain hard holds.
TRANSIENT_HTTP={500,502,503,504}
TRANSIENT_DELAYS=(10,30)

def fetch(q):
    answer=_fetch_once(q)
    for i,delay in enumerate(TRANSIENT_DELAYS,1):
        http=answer.get("http_status") in TRANSIENT_HTTP
        shape=(i==1 and answer.get("error_category")=="esearch_missing_count" and answer.get("retryable_shape") is True)
        if (answer.get("status")!="source_stop" or not (http or shape)
            or answer.get("retry_after") is not None or not in_window()):
            break
        # An incomplete success envelope gets at most one delayed attempt.
        time.sleep(30 if shape else delay)
        if not in_window():break
        answer=_fetch_once(q)
        answer["transient_retries"]=i
    return answer

def cutover_diagnostic(receipt,workflow,history):
    if workflow.get("id")!=receipt["workflow_id"]:
        return {"ready":False,"reason":"workflow_identity_mismatch"}
    if workflow.get("state")!=receipt["required_state"]:
        return {"ready":False,"reason":"workflow_not_disabled","observed_state":workflow.get("state")}
    runs=history["workflow_runs"]
    if history["total_count"]!=len(runs) or any(r["status"]!="completed" for r in runs):
        return {"ready":False,"reason":"incomplete_or_active_history","returned":len(runs),"total":history["total_count"]}
    # Every non-PR event is conservatively treated as potentially live.
    observed={r["id"]:r for r in runs if r["event"]!="pull_request"}
    expected={r["id"]:r for r in receipt["reconciled_live_runs"]}
    if set(observed)!=set(expected):
        return {"ready":False,"reason":"unreviewed_run_history","observed_ids":sorted(observed),"expected_ids":sorted(expected)}
    if any(any(observed[k].get(f)!=r[f] for f in ("head_sha","status","conclusion")) for k,r in expected.items()):
        return {"ready":False,"reason":"reviewed_run_metadata_changed"}
    return {"ready":True,"reason":"verified_disabled_and_reconciled","reviewed_live_runs":sorted(expected)}

def cutover_ready(receipt,workflow,history):
    return cutover_diagnostic(receipt,workflow,history)["ready"]

def github_get(url,token):
    # Restrict credential use to GitHub's API; never follow redirects with it.
    if urllib.parse.urlsplit(url).netloc!="api.github.com" or not url.startswith("https://api.github.com/repos/kimtk94/Paper_AI_Assistant/actions/workflows/"):
        raise ValueError("unexpected GitHub API endpoint")
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self,*args,**kwargs):return None
    headers={"User-Agent":"ICDResearchEvidence/1.0","Accept":"application/vnd.github+json",
             "X-GitHub-Api-Version":"2022-11-28"}
    if token:headers["Authorization"]="Bearer "+token
    req=urllib.request.Request(url,headers=headers)
    with urllib.request.build_opener(NoRedirect()).open(req,timeout=30) as f:
        raw=f.read(2000001)
    if len(raw)>2000000:raise ValueError("GitHub response too large")
    return json.loads(raw)

def reconcile():
    receipt=json.loads((Path(__file__).resolve().parents[1]/"ops/icd_legacy_cutover.json").read_text())
    if receipt["original_plan_sha256"]!="2113d64fd2d1bd7b93cd02e9ce151dbd16b373b40cef1374b1b5b337a69d3de5" or receipt["baseline_plan_count"]!=648 or receipt["exact_matches_to_remaining_baseline"]!=0:
        print("LEGACY_SOURCE_GATE",json.dumps({"ready":False,"reason":"receipt_plan_mismatch"}),flush=True)
        return False
    base="https://api.github.com/repos/"+receipt["repository"]+"/actions/workflows/"+receipt["workflow"]
    token=os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN")
    stage="workflow"
    try:
        workflow=github_get(base,token)
        stage="history"
        history=github_get(base+"/runs?per_page=100",token)
        result=cutover_diagnostic(receipt,workflow,history)
    except urllib.error.HTTPError as exc:
        result={"ready":False,"reason":"github_api_http_error","stage":stage,"http_status":exc.code,
                "rate_remaining":exc.headers.get("X-RateLimit-Remaining") if exc.headers else None}
    except (OSError,ValueError,KeyError,TypeError):
        result={"ready":False,"reason":"github_api_or_schema_error","stage":stage}
    print("LEGACY_SOURCE_GATE",json.dumps(result|{"authenticated":bool(token)}),flush=True)
    return result["ready"]

def main():
    p=argparse.ArgumentParser();p.add_argument("--dry-run",action="store_true");p.add_argument("--scheduled",action="store_true");p.add_argument("--plan",type=Path,default=Path("plan"));p.add_argument("--output",type=Path,default=Path("result"));a=p.parse_args()
    assert os.environ.get("GITHUB_REPOSITORY") in (None,"insk1285/Paper")
    tasks=make_tasks(a.plan);h=digest(tasks);a.output.mkdir(exist_ok=True,parents=True)
    path=a.output/"checkpoint.jsonl"; prior_path=a.output/"summary.json"
    if path.exists()!=prior_path.exists():
        raise ValueError("checkpoint and summary must be restored together")
    prior=json.loads(prior_path.read_text()) if prior_path.exists() else None
    path.touch(exist_ok=True)
    done=restore(path,tasks,h)
    if prior is not None:check_resume(prior,tasks,h,done)
    if a.scheduled and scheduled_hold(prior):
        print("COLLECTION_HOLD",prior["stop"],"manual source review required",flush=True)
        return 0
    restored=len(done);attempts=0;stop="dry_run" if a.dry_run else "complete"
    baseline_allowed=False
    if not a.dry_run and in_window():
        try:baseline_allowed=reconcile()
        except (OSError,ValueError,KeyError):pass
    if not a.dry_run:
        started=time.monotonic()
        with path.open("a",encoding="utf-8") as f:
            for t in tasks:
                if key(t) in done:continue
                if attempts>=400 or time.monotonic()-started>=1200:stop="batch_limit";break
                if not in_window():stop="outside_ncbi_window";break
                if t["kind"]=="baseline" and not baseline_allowed:stop="source_reconciliation_required";break
                r=fetch(t["query"]);attempts+=1
                row=dict(t,plan_sha256=h,retrieved_at=dt.datetime.now(dt.timezone.utc).isoformat(),**r)
                f.write(json.dumps(row,ensure_ascii=False)+"\n");f.flush()
                if r["status"]=="source_stop":stop="source_stop";break
                done[key(t)]=row
                if attempts%25==0:print("COLLECTION_PROGRESS",len(done),len(tasks),flush=True)
    s=dict(planned=len(tasks),restored=restored,new_attempts=attempts,clean=sum(r["status"]=="ok" for r in done.values()),warnings=sum(r["status"]=="query_warning" for r in done.values()),baseline_returned=sum(r["kind"]=="baseline" for r in done.values()),precision_returned=sum(r["kind"]=="precision" for r in done.values()),remaining=len(tasks)-len(done),stop=stop,plan_sha256=h,validated_mappings=0,validated_novelty_claims=0)
    (a.output/"summary.json").write_text(json.dumps(s,indent=2)+"\n")
    print("COLLECTION_SUMMARY",json.dumps(s),flush=True)
    return 0 if a.dry_run or not s["remaining"] or stop in {"outside_ncbi_window","batch_limit"} else 2
if __name__=="__main__":raise SystemExit(main())
