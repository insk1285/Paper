import csv, gzip, math, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
DIUR={"SLC12A3","SLC12A1","SCNN1A","SCNN1B","SCNN1G","NR3C2","CA2","AVPR2","KCNJ1","SLC12A2"}
TUB={"WNK1","WNK4","KLHL3","CUL3","NEDD4L","HSD11B2","ATP1A1","SLC9A3","SLC22A6","SLC22A8","UMOD"}
W=100000
genes=[]
for l in open('genes_b37.tsv'):
    g,c,s,e=l.split()
    genes.append((g,c,int(s)-W,int(e)+W))
def hits(c,p):
    return {g for g,gc,s,e in genes if gc==c and s<=p<=e}
iv={r['rsid']:r for r in csv.DictReader(open('iv_k.tsv'),delimiter='\t')}
out={}
f=gzip.open('egfr.gz','rt'); f.readline()
for l in f:
    p=l.split()
    if p[2] in iv: out[p[2]]=dict(ea=p[3].upper(),oa=p[4].upper(),b=float(p[6]),se=float(p[7]),p=float(p[8]))
def sign(e,o):
    if (o['ea'],o['oa'])==(e['ea'],e['oa']): return 1
    if (o['ea'],o['oa'])==(e['oa'],e['ea']): return -1
    return 0
R=[]
for rs,e in iv.items():
    o=out.get(rs)
    if not o: continue
    eaf=float(e['eaf'])
    if COMP.get(e['ea'])==e['oa'] and 0.42<eaf<0.58: continue
    s=sign(e,o)
    if not s: continue
    bx=float(e['beta']); sg=np.sign(bx)
    g=hits(e['chr'],int(e['pos']))
    R.append(dict(rs=rs,bx=bx*sg,sx=float(e['se']),by=s*o['b']*sg,sy=o['se'],py=o['p'],genes=g))
def mr(Rs,lab):
    if len(Rs)<4: print(f"{lab}\tn={len(Rs)} too few"); return
    bx=np.array([r['bx'] for r in Rs]);sx=np.array([r['sx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);sy=np.array([r['sy'] for r in Rs]);n=len(Rs);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    p=2*stats.norm.sf(abs(b/se))
    r=by/bx; vw=(sy/bx)**2; o=np.argsort(r); cw=np.cumsum(1/vw[o]); tot=cw[-1]
    k=np.searchsorted(cw,tot/2); wm=r[o][min(k,n-1)]
    bs=[]
    rng=np.random.default_rng(1)
    for _ in range(1000):
        byb=rng.normal(by,sy); rb=byb/bx; ob=np.argsort(rb); cb=np.cumsum(1/vw[ob]); kb=np.searchsorted(cb,cb[-1]/2)
        bs.append(rb[ob][min(kb,n-1)])
    wse=np.std(bs); wp=2*stats.norm.sf(abs(wm/wse))
    sl,ic,_,_,_=stats.linregress(bx,by)
    X=np.vstack([np.ones(n),bx]).T; Wm=np.diag(w)
    cov=np.linalg.inv(X.T@Wm@X); beta=cov@X.T@Wm@by
    res=by-X@beta; s2=float(res@Wm@res)/(n-2); covs=cov*max(1,s2)
    ep=2*stats.norm.sf(abs(beta[1]/math.sqrt(covs[1,1]))); ip=2*stats.norm.sf(abs(beta[0]/math.sqrt(covs[0,0])))
    print(f"{lab}\tn={n}\tIVW {b:+.5f} ({se:.5f}) p={p:.2e}\tWM {wm:+.5f} p={wp:.2e}\tEgger {beta[1]:+.5f} p={ep:.2e} int p={ip:.2e}")
print("# K -> eGFR, diuretic-target loci")
mr(R,"all                       ")
mr([r for r in R if not (r['genes'] & DIUR)],"drop diuretic targets     ")
mr([r for r in R if not (r['genes'] & (DIUR|TUB))],"drop diuretic+tubular     ")
mr([r for r in R if r['genes'] & DIUR],"only diuretic targets     ")
mr([r for r in R if r['genes'] & (DIUR|TUB)],"only diuretic+tubular     ")
print()
from collections import Counter
c=Counter()
for r in R:
    for g in r['genes']: c[g]+=1
print("instruments within 100 kb of each gene:", dict(c))
print("total", len(R), "| in diuretic targets", sum(1 for r in R if r['genes'] & DIUR), "| in diuretic+tubular", sum(1 for r in R if r['genes'] & (DIUR|TUB)))
