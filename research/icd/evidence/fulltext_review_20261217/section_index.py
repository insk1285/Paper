"""Build a local-only section index from an immutable prefix of the TH PMC receipt log."""
from pathlib import Path
import hashlib, json, re, sys, datetime, collections, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

def sha(b):
    return hashlib.sha256(b).hexdigest()

def check(ok):
    if not ok:
        raise ValueError("identity or integrity mismatch")

def norm(node):
    return ' '.join(''.join(node.itertext()).split()) if node is not None else ''

signals = {
    'method':r'^(?:\d+[.\s]*)?(?:methods?|materials|patients|experimental|study design|participants|subjects|cohort|sample collection)\b',
    'results':r'^(?:\d+[.\s]*)?(?:results?|findings|outcomes)\b',
    'limitations':r'\b(?:limitations?|limited by|caveats?|shortcomings?)\b',
    'future':r'\b(?:future (?:studies|research|work)|further (?:investigation|studies|validation|research)|remains? (?:unclear|unknown|to be determined))\b',
}
def digest(root,r,scope,pmc):
    p=r['pmid']
    check(bool(re.fullmatch('[0-9]+',p)) and r['digest_run']==49764564201 and r['pmcid']==pmc[p])
    d=root/p
    check(json.loads((d/'receipt.json').read_bytes())==r and scope[p]['source_evidence_sha256']==r['source_evidence_sha256'])
    if r['status']=='hold':
        check('xml' not in r)
        return None
    check(r['status']=='xml' and r['license'] in ('CC BY','CC BY-SA','CC0'))
    check(bool(re.fullmatch(re.escape(r['pmcid'])+r'\.\d+',r['version'])))
    b=(d/(r['version']+'.xml')).read_bytes()
    check(sha(b)==r['xml'] and b'<!ENTITY' not in b)
    doc=ET.fromstring(b)
    ids={n.get('pub-id-type'):n.text for n in doc.findall('./front/article-meta/article-id')}
    check(ids.get('pmid')==p and any(ids.get(k) in (pmc[p],pmc[p][3:]) for k in ['pmc','pmcaid','pmcid']))
    check(doc.find('body') is not None)
    out={k:r[k] for k in ('pmid','version','xml','source_evidence_sha256','license')}
    out.update(title=scope[p]['title'],codes=sorted(set(t['code'] for t in scope[p]['scope_tasks'])),
               article_type=doc.get('article-type'),signals={},reviewed=False)
    secs=doc.findall('./body//sec')
    paths={}
    def label(node,parent=''):
        for sub in node.findall('sec'):
            t=parent+' / '+norm(sub.find('title'))
            paths[sub]=t.strip(' /')
            label(sub,t)
    label(doc.find('body'))
    for i,sec in enumerate(secs):
        path=paths.get(sec,norm(sec.find('title')))
        for j,para in enumerate(sec.findall('p')):
            text=norm(para)
            if len(text)<50:
                continue
            for k,rx in signals.items():
                if k in out['signals']:
                    continue
                target=path if k in ('results','method') else text
                match=re.search(rx,target,re.I)
                if match:
                    pos=0 if target==path else max(0,match.start()-90)
                    out['signals'][k]=dict(loc=f'{i}.{j}',section=path,sha256=sha(text.encode()),excerpt=text[pos:pos+550])
    return out

def main(root):
    scope={s['pmid']:s for s in json.loads((root/'scope.json').read_bytes())}
    pmc=json.loads((root/'mapped.json').read_bytes())
    lines=(root/'index.jsonl').read_bytes().splitlines(keepends=True)
    if lines and not lines[-1].endswith(b'\n'):
        lines.pop()
    records=list(map(json.loads,lines))
    check(len(records)==len({r['pmid'] for r in records})>0)
    local=root/'section_index_v1'
    local.mkdir(exist_ok=True)
    dest=local/(str(len(records))+'-'+sha(b''.join(lines))[:12]+'.jsonl')
    stats=collections.Counter()
    tmp=dest.with_suffix('.tmp')
    with ThreadPoolExecutor(3) as pool, tmp.open('x',encoding='utf-8',newline='\n') as f:
        for item in pool.map(lambda r:digest(root,r,scope,pmc),records):
            if item is None:
                stats['held']+=1
                continue
            stats['xml']+=1
            stats.update(item['signals'].keys())
            if {'method','results','limitations'}<=item['signals'].keys():
                stats['three_signals']+=1
            if not item['signals']:
                stats['no_signal']+=1
            f.write(json.dumps(item,ensure_ascii=False)+'\n')
    check(stats['held']+stats['xml']==len(records))
    tmp.replace(dest)
    summary=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows=len(records),
                 log_sha256=sha(b''.join(lines)),file=dest.name,sha256=sha(dest.read_bytes()),counts=dict(stats))
    dest.with_suffix('.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary),flush=True)
if __name__=='__main__':
    main(Path(sys.argv[1]))
