import sys,collections,time; sys.path.insert(0,'/tmp/w'); sys.path.insert(0,'/tmp/w/ld')
from gt import Panel
from concurrent.futures import ThreadPoolExecutor
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
IV={e:rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv') for e in ['na','k','cl','hco3']}
pos={}
for e,iv in IV.items():
    for k,x in iv.items(): pos[k]=x
byc=collections.defaultdict(list)
for k in pos: byc[k[0]].append(k)
res={}
def one(c):
    P=Panel('chr'+c); out={}
    for k in sorted(byc[c],key=lambda k:k[1]):
        found=[]
        try:
            for p,ln in P.lines(k[1],k[1]):
                if p==k[1]:
                    f=ln.split(b'\t',5); found.append((f[2].decode(),f[3].decode(),f[4].decode()))
        except Exception as ex: found=None
        out[k]=found
    return out
t=time.time()
with ThreadPoolExecutor(6) as ex:
    for o in ex.map(one,sorted(byc)): res.update(o)
cnt=collections.Counter()
for k,x in pos.items():
    f=res.get(k)
    if f is None: cnt['error']+=1; continue
    if not f: cnt['absent_at_position']+=1; continue
    snv=len(x['ea'])==1 and len(x['oa'])==1
    ok=[g for g in f if {g[1],g[2]}=={x['ea'],x['oa']}]
    rsok=any(g[0]==x['rs'] for g in f)
    if ok: cnt['present_alleles_match'+('' if snv else '_indel')]+=1
    else: cnt['present_but_alleles_differ']+=1
    if rsok: cnt['rsid_match']+=1
print(len(pos),dict(cnt),round(time.time()-t),'s')
import json; json.dump({f'{k[0]}:{k[1]}':v for k,v in res.items()},open('/tmp/w/g1000_cov.json','w'))
