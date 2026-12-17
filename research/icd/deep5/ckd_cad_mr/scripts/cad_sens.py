import csv, gzip, math, sys, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
iv={r['rsid']:r for r in csv.DictReader(open('iv_twb_cr.tsv'),delimiter='\t')}
cad={}
f=gzip.open('cad_iv2.txt.gz','rt'); h=f.readline().rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(h)}
for l in f:
    p=l.rstrip('\n').split('\t'); cad[p[ix['SNPID']]]=dict(ea=p[ix['Allele2']].upper(),oa=p[ix['Allele1']].upper(),eaf=float(p[ix['AF_Allele2']]),b=float(p[ix['BETA']]),se=float(p[ix['SE']]),p=float(p[ix['p.value']]))
bun={}
f=open('bun_iv.tsv'); h=f.readline().rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(h)}
for l in f:
    p=l.rstrip('\n').split('\t'); bun[p[ix['rs_id']]]=dict(ea=p[ix['effect_allele']].upper(),oa=p[ix['other_allele']].upper(),b=float(p[ix['beta']]),se=float(p[ix['standard_error']]),p=float(p[ix['p_value']]))
def align(e,o):
    ea,oa=e['ea'],e['oa']
    if (o['ea'],o['oa'])==(ea,oa): return 1
    if (o['ea'],o['oa'])==(oa,ea): return -1
    return 0
rows=[]
for rs,e in iv.items():
    o=cad.get(rs)
    if not o: continue
    ea,oa,eaf=e['ea'],e['oa'],float(e['eaf'])
    if COMP.get(ea)==oa and 0.42<eaf<0.58: continue
    s=align(e,o)
    if s==0: continue
    bx=float(e['beta']); sx=float(e['se']); by=s*o['b']; sy=o['se']
    oeaf=o['eaf'] if s==1 else 1-o['eaf']
    bb=bun.get(rs); bbun=pbun=float('nan')
    if bb:
        t=align(e,bb)
        if t: bbun=t*bb['b']; pbun=bb['p']
    sg=np.sign(bx)
    rows.append(dict(rs=rs,chr=e['chr'],pos=e['pos'],bx=bx*sg,sx=sx,by=by*sg,sy=sy,py=o['p'],bun=bbun*sg,pbun=pbun,dfreq=abs(eaf-oeaf)))
def mr(R,label):
    bx=np.array([r['bx'] for r in R]); sx=np.array([r['sx'] for r in R]); by=np.array([r['by'] for r in R]); sy=np.array([r['sy'] for r in R]); n=len(R)
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); sefe=math.sqrt(1/np.sum(w*bx**2)); Q=float(np.sum(w*(by-b*bx)**2)); se=sefe*math.sqrt(max(1,Q/(n-1))); p=2*stats.norm.sf(abs(b/se))
    X=np.column_stack([np.ones(n),bx]); W=np.diag(w); A=X.T@W@X; c=np.linalg.solve(A,X.T@W@by); r=by-X@c; s2=max(1,float(r@W@r)/(n-2)); cv=np.linalg.inv(A)*s2; se2=np.sqrt(np.diag(cv))
    pe=2*stats.t.sf(abs(c[1]/se2[1]),n-2); pi=2*stats.t.sf(abs(c[0]/se2[0]),n-2)
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); bs=[wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]; sw=float(np.std(bs)); pw=2*stats.norm.sf(abs(bw/sw))
    print(f"{label}\tn={n}\tIVW OR={math.exp(b):.3f} ({math.exp(b-1.96*se):.3f}-{math.exp(b+1.96*se):.3f}) p={p:.2e}\tQ={Q:.0f}/{n-1} p={stats.chi2.sf(Q,n-1):.1e}\tWM OR={math.exp(bw):.3f} p={pw:.2e}\tEgger OR={math.exp(c[1]):.3f} p={pe:.2e} int p={pi:.2f}")
    return b
R=rows
print("SNPs", len(R))
mr(R,"A all")
K=[r for r in R if not math.isnan(r['bun']) and r['bun']>0 and r['pbun']<0.05]
mr(K,"B BUN-supported (same direction, p<0.05)")
K2=[r for r in R if not math.isnan(r['bun']) and r['bun']>0 and r['pbun']<5e-4]
mr(K2,"B2 BUN-supported p<5e-4")
NK=[r for r in R if r not in K]
mr(NK,"B3 not BUN-supported")
F=[r for r in R if r['dfreq']<0.15]
mr(F,"C freq diff <0.15")
P=[r for r in R if r['py']>5e-8]
mr(P,"D drop SNPs with CAD p<5e-8")
def outl(Rs,label):
    Rs=list(Rs)
    while True:
        bx=np.array([r['bx'] for r in Rs]); by=np.array([r['by'] for r in Rs]); sy=np.array([r['sy'] for r in Rs]); w=1/sy**2
        b=np.sum(w*bx*by)/np.sum(w*bx**2); q=w*(by-b*bx)**2; thr=stats.chi2.isf(0.05/len(Rs),1)
        i=int(np.argmax(q))
        if q[i]<thr: break
        Rs.pop(i)
    mr(Rs,label+f" outliers removed (-{len(rows if label.startswith('E') else K)-len(Rs)})")
outl(R,"E all,")
outl(K,"F BUN-supported,")
print()
print("rs\tchr:pos\tbx\tbun\tpbun\tby\tpy\tdfreq")
for r in sorted(R,key=lambda r:r['py'])[:15]:
    print(f"{r['rs']}\t{r['chr']}:{r['pos']}\t{r['bx']:.3f}\t{r['bun']:.3f}\t{r['pbun']:.1e}\t{r['by']:.3f}\t{r['py']:.1e}\t{r['dfreq']:.2f}")
