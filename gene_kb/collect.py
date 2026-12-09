"""Build species-specific gene annotations and candidate literature links."""
import argparse, csv, datetime as dt, hashlib, json, pathlib, re, time
import urllib.parse as up
import urllib.request as ur
from collections import defaultdict

MYGENE="https://mygene.info/v3/query"
ELINK="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
EPMC="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
FIELDS="symbol,name,taxid,entrezgene,ensembl.gene,go,pathway,type_of_gene"
SCHEMA="1.0.0"

def seq(x):
    return x if isinstance(x,list) else ([] if x is None else [x])

def chunks(rows,n):
    for i in range(0,len(rows),n):
        yield rows[i:i+n]

def numeric(x):
    s=str(x)
    return s if re.fullmatch(r"[1-9][0-9]*",s) else None

def request(url,params,post=False):
    data=up.urlencode(params,doseq=True).encode("ascii")
    for attempt in range(4):
        try:
            if url==ELINK:
                time.sleep(0.8)
            req=ur.Request(url if post else url+"?"+data.decode("ascii"),
                data=data if post else None,headers={"User-Agent":"Paper-gene-kb/1.0","Accept":"application/json"})
            with ur.urlopen(req,timeout=45) as response:
                result=json.load(response)
            if isinstance(result,dict) and (result.get("error") or result.get("ERROR")):
                raise ValueError("API error")
            return result
        except (OSError,ValueError):
            if attempt==3: raise
            time.sleep(2**attempt)

def seeds(path):
    with open(path,encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    seen=set()
    out=[]
    for r in rows:
        s=r["symbol"].strip()
        t=int(r.get("taxid") or 9606)
        key=(t,s.casefold())
        if not re.fullmatch(r"[A-Za-z0-9_.-]+",s) or t<1 or key in seen:
            raise ValueError(f"Invalid or duplicate seed: {key}")
        seen.add(key)
        out.append({"symbol":s,"taxid":t,"tags":sorted(set(filter(None,(r.get("tags") or "").split(";"))))})
    return out

def choose(seed,hits):
    candidates={str(x["entrezgene"]):x for x in hits
        if x.get("symbol","").casefold()==seed["symbol"].casefold()
        and str(x.get("taxid"))==str(seed["taxid"]) and numeric(x.get("entrezgene"))}
    if len(candidates)==1:
        return "resolved",next(iter(candidates.values()))
    return ("ambiguous" if candidates else "unresolved"),None

def resolve(rows):
    groups=defaultdict(list)
    for s in rows: groups[s["taxid"]].append(s)
    for taxid,group in groups.items():
        for batch in chunks(group,25):
            data=request(MYGENE,{"q":",".join(s["symbol"] for s in batch),
                       "scopes":"symbol","species":taxid,"fields":FIELDS},post=True)
            if not isinstance(data,list): raise ValueError("Unexpected MyGene response")
            by_query=defaultdict(list)
            for x in data: by_query[str(x.get("query")).casefold()].append(x)
            for s in batch:
                status,hit=choose(s,by_query[s["symbol"].casefold()])
                if status=="unresolved":
                    q=request(MYGENE,{"q":"symbol:"+s["symbol"],"species":taxid,"fields":FIELDS,"size":20})
                    status,hit=choose(s,q["hits"])
                yield s,status,hit

def annotations(hit):
    go,pathways=[],[]
    for category,terms in (hit.get("go") or {}).items():
        for x in seq(terms):
            if not isinstance(x,dict) or not x.get("id"): continue
            refs=sorted({p for raw in seq(x.get("pubmed")) if (p:=numeric(raw))},key=int)
            go.append({"category":category,"id":x["id"],"term":x.get("term"),
                "evidence":x.get("evidence"),"qualifier":x.get("qualifier"),
                "pmids":refs,"source":"MyGene/GO"})
    for db,terms in (hit.get("pathway") or {}).items():
        for x in seq(terms):
            if isinstance(x,dict) and x.get("id"):
                pathways.append({"database":db,"id":x["id"],"name":x.get("name"),"source":"MyGene"})
    return go,pathways

def parse_links(data,ids):
    expected=set(map(str,ids))
    found={}
    for g in data.get("linksets",[]):
        raw=list(map(str,g.get("ids",[])))
        if len(raw)!=1 or raw[0] not in expected or raw[0] in found or g.get("error"):
            raise ValueError("ELink input mapping invalid")
        found[raw[0]]=sorted({p for d in g.get("linksetdbs",[]) if d.get("linkname")=="gene_pubmed"
           for x in d.get("links",[]) if (p:=numeric(x))},key=int)
    if set(found)!=expected: raise ValueError("ELink omitted IDs")
    return found

def linked_pmids(ids):
    out={}
    for batch in chunks(sorted(set(ids),key=int),5):
        data=request(ELINK,[("dbfrom","gene"),("db","pubmed"),("linkname","gene_pubmed"),
                     ("retmode","json"),("tool","paper_gene_kb")]+[("id",i) for i in batch])
        out.update(parse_links(data,batch))
    return out

def literature(ids):
    result={}
    for batch in chunks(sorted(set(ids),key=int),40):
        query="("+" OR ".join("EXT_ID:"+p for p in batch)+") AND SRC:MED"
        data=request(EPMC,{"query":query,"format":"json","resultType":"core","pageSize":100})
        if "resultList" not in data or data.get("hitCount",0)>100: raise ValueError("Unexpected Europe PMC response")
        for row in data["resultList"]["result"]:
            p=numeric(row.get("pmid"))
            if p in batch and row.get("source")=="MED":
                result[p]={"pmid":p,"title":row.get("title"),"doi":row.get("doi"),
                  "journal":row.get("journalTitle"),"year":row.get("pubYear"),
                  "pmcid":row.get("pmcid"),"source":"Europe PMC",
                  "url":"https://pubmed.ncbi.nlm.nih.gov/"+p+"/","review_status":"unreviewed"}
    return result

def write_rows(path,rows):
    with open(path,"w",encoding="utf-8",newline="\n") as f:
        for row in rows: f.write(json.dumps(row,ensure_ascii=False,sort_keys=True)+"\n")

def read_rows(path):
    with open(path,encoding="utf-8") as f:
        return [json.loads(x) for x in f if x.strip()]

def snapshot(out,genes,edges,papers,extra):
    out.mkdir(parents=True,exist_ok=True)
    files={"genes.jsonl":genes,"gene_paper_edges.jsonl":edges,"papers.jsonl":papers}
    hashes={}
    for name,rows in files.items():
        write_rows(out/name,rows)
        hashes[name]=hashlib.sha256((out/name).read_bytes()).hexdigest()
    selected={e["pmid"] for e in edges if e["metadata_selected"]}
    summary={"schema_version":SCHEMA,"created_at":dt.datetime.now(dt.timezone.utc).isoformat(),
        "input_genes":len(genes),"resolved":sum(g["status"]=="resolved" for g in genes),
        "ambiguous":sum(g["status"]=="ambiguous" for g in genes),
        "unresolved":sum(g["status"]=="unresolved" for g in genes),
        "go_records":sum(len(g.get("go",[])) for g in genes),
        "pathway_records":sum(len(g.get("pathways",[])) for g in genes),
        "gene_paper_edges":len(edges),"unique_pmids":len({e["pmid"] for e in edges}),
        "metadata_selected":len(selected),"papers":len(papers),
        "missing_metadata_pmids":sorted(selected-{p["pmid"] for p in papers},key=int),
        "curated_claims":0,"sha256":hashes,**extra}
    (out/"manifest.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary),flush=True)
    return summary

def collect(rows,out,limit):
    genes,edges,selected=[],[],set()
    stamp=dt.datetime.now(dt.timezone.utc).isoformat()
    for seed,status,hit in resolve(rows):
        g={**seed,"status":status,"retrieved_at":stamp,"tag_status":"seed_category_unvalidated"}
        if hit:
            go,pathways=annotations(hit)
            g.update(gene_id=str(hit["entrezgene"]),official_symbol=hit["symbol"],name=hit.get("name"),
                ensembl=hit.get("ensembl"),gene_type=hit.get("type_of_gene"),go=go,pathways=pathways)
        genes.append(g)
    links=linked_pmids([g["gene_id"] for g in genes if g["status"]=="resolved"])
    for g in genes:
        if g["status"]!="resolved": continue
        gid=g["gene_id"]
        link_ids=set(links[gid])
        go_ids={p for term in g["go"] for p in term["pmids"]}
        chosen=set((sorted(go_ids,key=int,reverse=True)+sorted(link_ids-go_ids,key=int,reverse=True))[:limit])
        selected.update(chosen)
        for p in sorted(link_ids|go_ids,key=int):
            sources=(["NCBI_Gene_PubMed"] if p in link_ids else [])+(["MyGene_GO_reference"] if p in go_ids else [])
            edges.append({"taxid":g["taxid"],"gene_id":gid,"pmid":p,"sources":sources,
                          "metadata_selected":p in chosen,"review_status":"unreviewed"})
        g.update(ncbi_link_count=len(link_ids),go_reference_count=len(go_ids))
    papers=literature(selected)
    return snapshot(out,genes,edges,[papers[p] for p in sorted(papers,key=int)],{"papers_per_gene":limit})

def verify(path):
    m=json.loads((path/"manifest.json").read_text(encoding="utf-8"))
    if m.get("schema_version")!=SCHEMA: raise ValueError("Unknown schema version")
    for name in ("genes.jsonl","gene_paper_edges.jsonl","papers.jsonl"):
        if hashlib.sha256((path/name).read_bytes()).hexdigest()!=m["sha256"][name]:
            raise ValueError(f"Hash mismatch: {name}")
    return m

def merge(root,out,expected):
    dirs=sorted(p.parent for p in root.glob("*/manifest.json"))
    if len(dirs)!=expected: raise ValueError(f"Expected {expected} shards; found {len(dirs)}")
    genes,edges,papers={},{},{}
    for d in dirs:
        verify(d)
        for g in read_rows(d/"genes.jsonl"):
            k=(g["taxid"],g["symbol"].casefold())
            if k in genes: raise ValueError(f"Duplicate seed {k}")
            genes[k]=g
        for e in read_rows(d/"gene_paper_edges.jsonl"):
            k=(e["taxid"],e["gene_id"],e["pmid"])
            if k in edges:
                e["sources"]=sorted(set(e["sources"]+edges[k]["sources"]))
                e["metadata_selected"]|=edges[k]["metadata_selected"]
            edges[k]=e
        for p in read_rows(d/"papers.jsonl"): papers[p["pmid"]]=p
    return snapshot(out,list(genes.values()),list(edges.values()),list(papers.values()),{"shards":len(dirs)})

def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="cmd",required=True)
    c=sub.add_parser("collect")
    c.add_argument("--seeds",type=pathlib.Path,default=pathlib.Path("gene_kb/seeds.tsv"))
    c.add_argument("--out",type=pathlib.Path,required=True)
    c.add_argument("--shard",type=int,default=0)
    c.add_argument("--shards",type=int,default=1)
    c.add_argument("--papers-per-gene",type=int,default=10)
    c.add_argument("--limit-genes",type=int)
    m=sub.add_parser("merge")
    m.add_argument("--root",type=pathlib.Path,required=True)
    m.add_argument("--out",type=pathlib.Path,required=True)
    m.add_argument("--expected",type=int,required=True)
    v=sub.add_parser("verify")
    v.add_argument("path",type=pathlib.Path)
    a=p.parse_args()
    if a.cmd=="collect":
        if not 0<=a.shard<a.shards<=100 or not 1<=a.papers_per_gene<=100 or (a.limit_genes is not None and a.limit_genes<1): p.error("Invalid arguments")
        rows=seeds(a.seeds)
        collect(rows[:a.limit_genes][a.shard::a.shards],a.out,a.papers_per_gene)
    elif a.cmd=="merge": merge(a.root,a.out,a.expected)
    else: print(json.dumps(verify(a.path)))
if __name__=="__main__": main()
