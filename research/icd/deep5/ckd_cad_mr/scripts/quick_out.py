import csv,gzip,math,sys,numpy as np
from scipy import stats
ivf,of=sys.argv[1:3]
COMP={"A":"T","T":"A","C":"G","G":"C"}
iv={r['rsid']:r for r in csv.DictReader(open(ivf),delimiter='\t')}
f=gzip.open(of,'rt'); h=f.readline().rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(h)}
R=[]
for l in f:
    p=l.rstrip('\n').split('\t'); e=iv.get(p[ix['SNPID']])
    if not e: continue
    ea,oa,eaf=e['ea'],e['oa'],float(e['eaf'])
    if COMP.get(ea)==oa and 0.42<eaf<0.58: continue
    oe,oo=p[ix['Allele2']].upper(),p[ix['Allele1']].upper()
    s=1 if (oe,oo)==(ea,oa) else -1 if (oe,oo)==(oa,ea) else 0
    if not s: continue
    bx=float(e['beta']); sg=np.sign(bx)
    R.append((e['rsid'],e['chr']+':'+e['pos'],bx*sg,float(e['se']),s*float(p[ix['BETA']])*sg,float(p[ix['SE']]),float(p[ix['p.value']])))
def ivw(R,lab):
    bx=np.array([r[2] for r in R]);by=np.array([r[4] for r in R]);sy=np.array([r[5] for r in R]);sx=np.array([r[3] for r in R]);n=len(R);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); sw=float(np.std([wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]))
    print(f"{lab}\tn={n}\tIVW {b:.3f} se {se:.3f} p={2*stats.norm.sf(abs(b/se)):.2e}\tQ p={stats.chi2.sf(Q,n-1):.1e}\tWM {bw:.3f} p={2*stats.norm.sf(abs(bw/sw)):.2e}")
ivw(R,"all")
ivw([r for r in R if r[6]>5e-8],"drop CAD p<5e-8")
Rs=list(R)
while True:
    bx=np.array([r[2] for r in Rs]);by=np.array([r[4] for r in Rs]);w=1/np.array([r[5] for r in Rs])**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);q=w*(by-b*bx)**2;i=int(np.argmax(q))
    if q[i]<stats.chi2.isf(0.05/len(Rs),1): break
    print("  drop",Rs[i][0],Rs[i][1],f"CAD p={Rs[i][6]:.1e}"); Rs.pop(i)
ivw(Rs,"outliers removed")
