import csv, gzip, math, sys, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
ivf, of = sys.argv[1:3]
iv={r['rsid']:r for r in csv.DictReader(open(ivf),delimiter='\t')}
out={}
f=gzip.open(of,'rt'); f.readline()
for l in f:
    p=l.split()
    if p[2] in iv: out[p[2]]=dict(ea=p[3].upper(),oa=p[4].upper(),eaf=float(p[5]),b=float(p[6]),se=float(p[7]),p=float(p[8]))
R=[]
for rs,e in iv.items():
    o=out.get(rs)
    if not o: continue
    ea,oa,eaf=e['ea'],e['oa'],float(e['eaf'])
    if COMP.get(ea)==oa and 0.42<eaf<0.58: continue
    s=1 if (o['ea'],o['oa'])==(ea,oa) else -1 if (o['ea'],o['oa'])==(oa,ea) else 0
    if not s: continue
    bx=float(e['beta']); sg=np.sign(bx)
    R.append(dict(rs=rs,chr=e['chr'],pos=e['pos'],bx=bx*sg,sx=float(e['se']),by=s*o['b']*sg,sy=o['se'],py=o['p']))
def mr(Rs,lab):
    if len(Rs)<4: print(lab,"too few"); return
    bx=np.array([r['bx'] for r in Rs]);sx=np.array([r['sx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);sy=np.array([r['sy'] for r in Rs]);n=len(Rs);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    X=np.column_stack([np.ones(n),bx]);W=np.diag(w);A=X.T@W@X;c=np.linalg.solve(A,X.T@W@by);r=by-X@c;s2=max(1,float(r@W@r)/(n-2));se2=np.sqrt(np.diag(np.linalg.inv(A)*s2))
    pe=2*stats.t.sf(abs(c[1]/se2[1]),n-2); pi=2*stats.t.sf(abs(c[0]/se2[0]),n-2)
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); sw=float(np.std([wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]))
    print(f"{lab}\tn={n}\tIVW {b:+.4f} se {se:.4f} p={2*stats.norm.sf(abs(b/se)):.2e}\tQ p={stats.chi2.sf(Q,n-1):.1e}\tWM {bw:+.4f} p={2*stats.norm.sf(abs(bw/sw)):.2e}\tEgger {c[1]:+.4f} p={pe:.2f} int p={pi:.2f}")
    return b
print("matched", len(R))
mr(R,"A all")
mr([r for r in R if r['py']>5e-8],"B drop outcome p<5e-8")
mr([r for r in R if r['py']>1e-5],"C drop outcome p<1e-5")
Rs=list(R)
while True:
    bx=np.array([r['bx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);w=1/np.array([r['sy'] for r in Rs])**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);q=w*(by-b*bx)**2;i=int(np.argmax(q))
    if q[i]<stats.chi2.isf(0.05/len(Rs),1): break
    Rs.pop(i)
mr(Rs,f"D outliers removed (-{len(R)-len(Rs)})")
print("\ntop outcome-associated instruments")
print("rs\tchr:pos\tbx\tby\tpy")
for r in sorted(R,key=lambda r:r['py'])[:12]:
    print(f"{r['rs']}\t{r['chr']}:{r['pos']}\t{r['bx']:+.4f}\t{r['by']:+.4f}\t{r['py']:.1e}")
