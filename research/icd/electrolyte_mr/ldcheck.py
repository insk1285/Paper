import sys,time,json; sys.path.insert(0,'/tmp/w/ld')
from gt import Panel
EURCOL=None
def eur_idx(hdr):
    s=hdr.split(b'\t'); import io
    pop={}
    for i,ln in enumerate(open('/tmp/w/ld/panel.txt')):
        f=ln.split()
        if i and len(f)>2: pop[f[0]]=f[2]
    return [j for j,n in enumerate(s) if j>=9 and pop.get(n.decode().strip())=='EUR']
def header(P):
    import urllib.request,gzip,struct
    from gt import _get,bgzf_blocks
    raw=_get(P.url,0,1<<20); dec,_=bgzf_blocks(raw)
    for ln in dec.split(b'\n'):
        if ln.startswith(b'#CHROM'): return ln
    raise RuntimeError('no header')
def dosages(ln,cols):
    f=ln.split(b'\t')
    out=[]
    for j in cols:
        g=f[j]
        out.append((g[0]-48)+(g[2]-48))
    return out
def r2(a,b):
    n=len(a); ma=sum(a)/n; mb=sum(b)/n
    va=sum((x-ma)**2 for x in a); vb=sum((x-mb)**2 for x in b)
    if va==0 or vb==0: return 0.0
    cov=sum((x-ma)*(y-mb) for x,y in zip(a,b))
    return cov*cov/(va*vb)
def load_iv(p):
    out=[]
    for ln in open(p):
        f=ln.rstrip('\n').split('\t')
        out.append(dict(c=f[0],pos=int(f[1]),ea=f[2],oa=f[3],b=float(f[4]),se=float(f[5]),eaf=float(f[6]),p=float(f[7]),rs=f[8]))
    return out
def run(path,win=10_000_000,thr=0.001):
    iv=load_iv(path)
    bychr={}
    for r in iv: bychr.setdefault(r['c'],[]).append(r)
    pairs=[]
    for c,rs in bychr.items():
        rs.sort(key=lambda r:r['pos'])
        for i in range(len(rs)):
            for j in range(i+1,len(rs)):
                if rs[j]['pos']-rs[i]['pos']>win: break
                pairs.append((c,rs[i],rs[j]))
    need={}
    for c,a,b in pairs:
        need.setdefault(c,set()).update([a['pos'],b['pos']])
    print(path,'instruments',len(iv),'| same-chr pairs within',win//10**6,'Mb:',len(pairs),'| positions to fetch:',sum(len(v) for v in need.values()))
    geno={}
    for c,poss in sorted(need.items()):
        P=Panel('chr'+c); cols=eur_idx(header(P))
        for pos in sorted(poss):
            for p,ln in P.lines(pos,pos):
                if p==pos:
                    f=ln.split(b'\t',5)
                    if len(f[3])==1 and len(f[4])==1: geno[(c,pos)]=dosages(ln,cols)
                    break
    drop=set(); hi=[]
    for c,a,b in pairs:
        ga,gb=geno.get((c,a['pos'])),geno.get((c,b['pos']))
        if ga is None or gb is None: continue
        v=r2(ga,gb)
        if v>=thr:
            hi.append((c,a['rs'],b['rs'],b['pos']-a['pos'],round(v,3)))
            drop.add((c, (a if a['p']>b['p'] else b)['pos']))
    print('  pairs with r2 >=',thr,':',len(hi))
    for x in sorted(hi,key=lambda x:-x[4])[:12]: print('   ',x)
    print('  dropped instruments:',len(drop),'| genotypes missing for',sum(1 for c,a,b in pairs if (c,a['pos']) not in geno or (c,b['pos']) not in geno),'pairs')
    keep=[r for r in iv if (r['c'],r['pos']) not in drop]
    out=path.replace('.tsv','_ld.tsv')
    open(out,'w').write(''.join(f"{r['c']}\t{r['pos']}\t{r['ea']}\t{r['oa']}\t{r['b']}\t{r['se']}\t{r['eaf']}\t{r['p']}\t{r['rs']}\n" for r in keep))
    print('  kept',len(keep),'->',out)
if __name__=='__main__':
    for p in sys.argv[1:]: run(p)
