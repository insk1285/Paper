"""Bulk human gene knowledgebase: immutable source hashes and sharded evidence."""
import argparse, csv, datetime as dt, gzip, hashlib, json, pathlib, shutil, sqlite3, tempfile, time
import urllib.request as ur
from contextlib import ExitStack, closing
from collections import defaultdict, Counter
from gene_kb import collect as kb

HGNC="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
NCBI="https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
VERSION="2.0.0"

def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def digest(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()

def dump(path,value):
    path.write_text(json.dumps(value,indent=2,sort_keys=True)+"\n",encoding="utf-8")

def fetch(url,path):
    for attempt in range(3):
        try:
            with ur.urlopen(ur.Request(url,headers={"User-Agent":"Paper-gene-scale/2.0"}),timeout=90) as r,open(path,"wb") as f:
                expected=r.headers.get("Content-Length")
                modified=r.headers.get("Last-Modified")
                shutil.copyfileobj(r,f,1024*1024)
            if expected and path.stat().st_size!=int(expected): raise ValueError("Incomplete download")
            return {"url":url,"bytes":path.stat().st_size,"sha256":digest(path),"last_modified":modified,"retrieved_at":stamp()}
        except (OSError,ValueError):
            if attempt==2: raise
            time.sleep(2**attempt)

def catalog(path, pilot, size):
    with open(path,encoding="utf-8-sig",newline="") as f:
        rows=csv.DictReader(f,delimiter="\t")
        required={"hgnc_id","symbol","status","locus_group","entrez_id","ensembl_gene_id","gene_group"}
        if not required.issubset(rows.fieldnames or []): raise ValueError("HGNC columns changed")
        valid=[]
        skipped=Counter()
        for r in rows:
            if r["status"]!="Approved" or r["locus_group"]!="protein-coding gene": continue
            if not kb.numeric(r["entrez_id"]):
                skipped["no_entrez_id"]+=1
                continue
            valid.append({"taxid":9606,"symbol":r["symbol"],"gene_id":r["entrez_id"],
                "hgnc_id":r["hgnc_id"],"ensembl_gene_id":r["ensembl_gene_id"],
                "hgnc_gene_groups":sorted(filter(None,r["gene_group"].split("|"))),
                "previous_symbols":sorted(filter(None,(r.get("prev_symbol") or "").split("|"))),
                "tags":[]})
    counts=Counter(g["gene_id"] for g in valid)
    excluded=[g for g in valid if counts[g["gene_id"]]!=1]
    skipped["ambiguous_entrez_mapping"]=len(excluded)
    valid=[g for g in valid if counts[g["gene_id"]]==1]
    by_sym={g["symbol"]:g for g in valid}
    if len(by_sym)!=len(valid): raise ValueError("Duplicate approved symbol")
    if len({g["hgnc_id"] for g in valid})!=len(valid): raise ValueError("Duplicate HGNC ID")
    pilot_rows=[]
    previous=defaultdict(list)
    for g in valid:
        for old in g["previous_symbols"]: previous[old].append(g["symbol"])
    for s in pilot:
        symbol=s["symbol"]
        if s["taxid"]!=9606: raise ValueError("Invalid pilot species")
        if symbol in by_sym:
            official=symbol
        elif symbol not in {g["symbol"] for g in valid} and len(previous[symbol])==1 and previous[symbol][0] in by_sym:
            official=previous[symbol][0]
        else:
            raise ValueError("Pilot symbol not uniquely approved: "+symbol)
        row=by_sym.pop(official)
        pilot_rows.append({**row,"tags":s["tags"],"selection":"pilot","input_symbol":symbol,"symbol_mapping":"approved" if symbol==official else "unique_previous_symbol"})
    rest=sorted(by_sym.values(),key=lambda g:hashlib.sha256(("paper-v2:"+g["hgnc_id"]).encode()).hexdigest())
    result=pilot_rows+[{**g,"selection":"deterministic_coverage_sample"} for g in rest]
    if size<len(pilot_rows) or size>len(result): raise ValueError("Requested size outside eligible catalog")
    return result[:size],{"eligible":len(result),"excluded":dict(skipped),"selection":"pilot first, then stable HGNC ID hash; not disease priority"}

def partition_links(gz, lookup, handles):
    count=0
    with gzip.open(gz,"rt",encoding="ascii",newline="") as f:
        if f.readline().rstrip("\r\n")!="#tax_id\tGeneID\tPubMed_ID": raise ValueError("Unexpected NCBI header")
        for line in f:
            t,g,p=line.rstrip("\r\n").split("\t")
            if t=="9606" and g in lookup:
                if not kb.numeric(p): raise ValueError("Invalid PMID")
                handles[lookup[g]].write(g+"\t"+p+"\n")
                count+=1
    return count

def prepare(out,size,shards,seed_path,catalog_only=False):
    if not 1<=shards<=size: raise ValueError("Invalid shard count")
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as d:
        d=pathlib.Path(d)
        source={"hgnc":fetch(HGNC,d/"hgnc.tsv")}
        rows,stats=catalog(d/"hgnc.tsv",kb.seeds(seed_path),size)
        lookup={}
        for i in range(shards):
            folder=out/f"shard-{i}"
            folder.mkdir(exist_ok=True)
            group=rows[i::shards]
            kb.write_rows(folder/"catalog.jsonl",group)
            for g in group: lookup[g["gene_id"]]=i
        links=0
        if not catalog_only:
            source["ncbi"]=fetch(NCBI,d/"gene2pubmed.gz")
            with ExitStack() as stack:
                handles=[stack.enter_context(gzip.open(out/f"shard-{i}"/"links.tsv.gz","wt",encoding="ascii",newline="")) for i in range(shards)]
                links=partition_links(d/"gene2pubmed.gz",lookup,handles)
        manifest={"schema_version":VERSION,"created_at":stamp(),"size":size,"shards":shards,
            "source":source,"catalog":stats,"raw_link_rows":links,"catalog_only":catalog_only,
            "inputs":{f"shard-{i}":{p.name:digest(p) for p in sorted((out/f"shard-{i}").iterdir())} for i in range(shards)}}
        dump(out/"prepare.json",manifest)
        print(json.dumps(manifest),flush=True)

def tier(term):
    q=term.get("qualifier") or ""
    if "NOT" in __import__("re").findall(r"[A-Z_]+",str(q).upper()): return "negative_annotation"
    e=term.get("evidence")
    if e in {"EXP","IDA","IPI","IMP","IGI","IEP"}: return "experimental_annotation"
    if e in {"HTP","HDA","HMP","HGI","HEP"}: return "high_throughput_annotation"
    if e=="IEA": return "electronic_annotation"
    return "other_annotation"

def collect_shard(prepared,shard,out,limit):
    meta=json.loads((prepared/"prepare.json").read_text(encoding="utf-8"))
    if meta["catalog_only"]: raise ValueError("No NCBI source")
    key=f"shard-{shard}"
    folder=prepared/key
    for name,sha in meta["inputs"][key].items():
        if digest(folder/name)!=sha: raise ValueError("Prepared input hash mismatch")
    rows=kb.read_rows(folder/"catalog.jsonl")
    links=defaultdict(set)
    allowed={g["gene_id"] for g in rows}
    with gzip.open(folder/"links.tsv.gz","rt",encoding="ascii") as f:
        for line in f:
            g,p=line.rstrip("\r\n").split("\t")
            if g not in allowed or not kb.numeric(p): raise ValueError("Invalid partitioned link")
            links[g].add(p)
    genes,edges,selected,queue=[],[],set(),[]
    by_symbol={g["symbol"]:g for g in rows}
    for seed,status,hit in kb.resolve(rows):
        g=dict(by_symbol[seed["symbol"]])
        g.update(status="resolved",official_symbol=g["symbol"],retrieved_at=stamp(),
            tag_status="seed_category_unvalidated",annotation_status=status)
        if hit and str(hit["entrezgene"])==g["gene_id"]:
            g["go"],g["pathways"]=kb.annotations(hit)
            g.update(name=hit.get("name"),ensembl=hit.get("ensembl"),gene_type=hit.get("type_of_gene"))
        else:
            g.update(go=[],pathways=[],annotation_status="identity_conflict" if hit else status)
        refs=defaultdict(list)
        for term in g["go"]:
            term["evidence_tier"]=tier(term)
            for p in term["pmids"]:
                refs[p].append({"go_id":term["id"],"evidence":term["evidence"],
                                "qualifier":term["qualifier"],"tier":term["evidence_tier"]})
        ncbi=links[g["gene_id"]]
        def rank(p):
            ts={t["tier"] for t in refs.get(p,[])}
            priority=0 if "experimental_annotation" in ts else 1 if "high_throughput_annotation" in ts else 2 if ts else 3
            return priority,-int(p)
        chosen=set(sorted(ncbi|set(refs),key=rank)[:limit])
        selected.update(chosen)
        for p in sorted(ncbi|set(refs),key=int):
            edges.append({"taxid":9606,"gene_id":g["gene_id"],"pmid":p,
                "sources":(["NCBI_gene2pubmed"] if p in ncbi else [])+(["MyGene_GO_reference"] if p in refs else []),
                "metadata_selected":p in chosen,"review_status":"unreviewed"})
        for p in sorted(chosen,key=rank):
            queue.append({"taxid":9606,"gene_id":g["gene_id"],"pmid":p,
                "go_annotations":refs.get(p,[]),"priority":rank(p)[0],"review_status":"unreviewed",
                "claim_status":"not_curated"})
        g.update(ncbi_link_count=len(ncbi),go_reference_count=len(refs))
        genes.append(g)
    papers=kb.literature(selected)
    kb.snapshot(out,genes,edges,[papers[p] for p in sorted(papers,key=int)],
        {"scale_version":VERSION,"shard":shard,"source_prepare_sha256":digest(prepared/"prepare.json"),
         "annotation_status_counts":dict(Counter(g["annotation_status"] for g in genes)),
         "papers_per_gene":limit})
    kb.write_rows(out/"review_queue.jsonl",queue)
    dump(out/"queue_manifest.json",{"sha256":digest(out/"review_queue.jsonl"),"records":len(queue),"curated_claims":0})

def bundle(prepared,root,out):
    prep=json.loads((prepared/"prepare.json").read_text(encoding="utf-8"))
    if prep["catalog_only"]: raise ValueError("No NCBI source")
    out.mkdir(parents=True,exist_ok=True)
    stats=Counter()
    per_shard={}
    genes=set()
    anno=Counter()
    with tempfile.TemporaryDirectory() as temp, closing(sqlite3.connect(str(pathlib.Path(temp)/"counts.sqlite"))) as db:
        db.executescript("CREATE TABLE ids(p TEXT PRIMARY KEY, selected INTEGER, metadata INTEGER);")
        for i in range(prep["shards"]):
            key=f"shard-{i}"
            src=root/key
            m=kb.verify(src)
            qm=json.loads((src/"queue_manifest.json").read_text(encoding="utf-8"))
            if m["shard"]!=i or m["source_prepare_sha256"]!=digest(prepared/"prepare.json") or qm["sha256"]!=digest(src/"review_queue.jsonl"): raise ValueError("Shard provenance mismatch")
            expected={g["gene_id"] for g in kb.read_rows(prepared/key/"catalog.jsonl")}
            actual={g["gene_id"] for g in kb.read_rows(src/"genes.jsonl")}
            if expected!=actual or genes&actual: raise ValueError("Incomplete or duplicate catalog shard")
            genes.update(actual)
            for name in ("input_genes","resolved","go_records","pathway_records","gene_paper_edges"):
                stats[name]+=m[name]
            anno.update(m["annotation_status_counts"])
            stats["review_queue"]+=qm["records"]
            with open(src/"gene_paper_edges.jsonl",encoding="utf-8") as f:
                for batch in iter_batches(f,5000):
                    rows=[json.loads(x) for x in batch]
                    db.executemany("INSERT INTO ids VALUES (?, ?, 0) ON CONFLICT(p) DO UPDATE SET selected=max(selected,excluded.selected)",[(r["pmid"],int(r["metadata_selected"])) for r in rows])
            db.executemany("INSERT INTO ids VALUES (?, 0, 1) ON CONFLICT(p) DO UPDATE SET metadata=1",[(r["pmid"],) for r in kb.read_rows(src/"papers.jsonl")])
            dest=out/key
            shutil.copytree(src,dest,dirs_exist_ok=True)
            per_shard[key]={p.name:digest(p) for p in sorted(dest.iterdir()) if p.is_file()}
        unique,chosen,metadata,missing=db.execute("SELECT count(*),coalesce(sum(selected),0),coalesce(sum(metadata),0),coalesce(sum(selected=1 AND metadata=0),0) FROM ids").fetchone()
        if len(genes)!=prep["size"]: raise ValueError("Bundle size mismatch")
    manifest={"schema_version":VERSION,"created_at":stamp(),"source":prep["source"],
        "catalog":prep["catalog"],"prepare_sha256":digest(prepared/"prepare.json"),
        "shards":per_shard,"stats":{**stats,"unique_pmids":unique,"metadata_selected":chosen,
            "papers":metadata,"missing_metadata":missing,"curated_claims":0},
        "annotation_status_counts":dict(anno),"durability":"artifact; publication requires source terms review"}
    dump(out/"manifest.json",manifest)
    print(json.dumps(manifest["stats"]),flush=True)

def iter_batches(lines,n):
    batch=[]
    for line in lines:
        batch.append(line)
        if len(batch)==n:
            yield batch
            batch=[]
    if batch: yield batch

def verify_bundle(path):
    m=json.loads((path/"manifest.json").read_text(encoding="utf-8"))
    if m["schema_version"]!=VERSION: raise ValueError("Unknown bundle schema")
    for name,files in m["shards"].items():
        if not name.startswith("shard-") or not name[6:].isdigit(): raise ValueError("Invalid shard name")
        for fn,sha in files.items():
            if pathlib.Path(fn).name!=fn or digest(path/name/fn)!=sha: raise ValueError("Bundle hash mismatch")
        kb.verify(path/name)
    return m

def main():
    p=argparse.ArgumentParser()
    s=p.add_subparsers(dest="cmd",required=True)
    a=s.add_parser("prepare")
    a.add_argument("--out",required=True,type=pathlib.Path)
    a.add_argument("--size",type=int,required=True)
    a.add_argument("--shards",type=int,required=True)
    a.add_argument("--seeds",type=pathlib.Path,default=pathlib.Path("gene_kb/seeds.tsv"))
    a.add_argument("--catalog-only",action="store_true")
    c=s.add_parser("collect")
    c.add_argument("--prepared",required=True,type=pathlib.Path)
    c.add_argument("--shard",type=int,required=True)
    c.add_argument("--out",required=True,type=pathlib.Path)
    c.add_argument("--papers-per-gene",type=int,default=5)
    b=s.add_parser("bundle")
    b.add_argument("--prepared",required=True,type=pathlib.Path)
    b.add_argument("--root",required=True,type=pathlib.Path)
    b.add_argument("--out",required=True,type=pathlib.Path)
    v=s.add_parser("verify")
    v.add_argument("path",type=pathlib.Path)
    x=p.parse_args()
    if x.cmd=="prepare": prepare(x.out,x.size,x.shards,x.seeds,x.catalog_only)
    elif x.cmd=="collect":
        if not 1<=x.papers_per_gene<=100: p.error("Invalid metadata cap")
        collect_shard(x.prepared,x.shard,x.out,x.papers_per_gene)
    elif x.cmd=="bundle": bundle(x.prepared,x.root,x.out)
    else: print(json.dumps(verify_bundle(x.path)["stats"]))
if __name__=="__main__": main()
