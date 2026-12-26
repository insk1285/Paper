import sys,json,time; sys.path.insert(0,'/tmp/w/ld'); sys.path.insert(0,'/tmp/w')
from gt import Panel
from ldcheck import header, dosages
from collections import defaultdict
pop={}
for i,ln in enumerate(open('/tmp/w/ld/panel_full.txt')):
    f=ln.split()
    if i and len(f)>2: pop[f[0]]=f[2]
def cols(hdr,sp):
    s=hdr.split(b'\t'); return [j for j,n in enumerate(s) if j>=9 and pop.get(n.decode().strip())==sp]
exec(open('/tmp/w/atlas2.py').read().split('CONF=[')[0])
IV={e:rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv') for e in ['na','k','cl','hco3']}
bych=defaultdict(list)
for e,iv in IV.items():
    for (c,p),x in iv.items(): bych[c].append((p,e,x))
out=[]
for c in sorted(bych,key=lambda z:int(z) if z.isdigit() else 99):
    items=sorted(bych[c]); P=Panel('chr'+c); h=header(P)
    ce,cu=cols(h,'EAS'),cols(h,'EUR')
    want={p for p,_,_ in items}
    lines={}
    lo,hi=min(want),max(want)
    # fetch each position individually (sparse)
    for p,e,x in items:
        try:
            for q,ln in P.lines(p,p):
                if q!=p: continue
                f=ln.split(b'\t')
                ref,alt=f[3].decode(),f[4].decode()
                if ',' in alt or len(ref)>1 or len(alt)>1: break
                de=dosages(ln,ce); du=dosages(ln,cu)
                fe=sum(de)/(2*len(de)); fu=sum(du)/(2*len(du))
                if x['ea']==alt: pass
                elif x['ea']==ref: fe,fu=1-fe,1-fu
                else: break
                out.append(dict(exposure=e,rs=x['rs'],chrom=c,pos=p,eaf_mvp=x['eaf'],eaf_eur_1kg=fu,eaf_eas_1kg=fe,beta=x['b'],se=x['se']))
                break
        except Exception as ex:
            pass
    print(c,len(out),flush=True)
json.dump(out,open('/tmp/w/ss/eas_freq.json','w'))
