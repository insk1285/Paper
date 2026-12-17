import csv, gzip, math, sys, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
ivf, of, nx, ny, mode, lab = sys.argv[1:7]
nx=float(nx); ny=float(ny)
iv={r['rsid']:r for r in csv.DictReader(open(ivf),delimiter='\t')}
out={}
if mode=='ckdgen':
    f=gzip.open(of,'rt'); f.readline()
    for l in f:
        p=l.split()
        if p[2] in iv: out[p[2]]=dict(ea=p[3].upper(),oa=p[4].upper(),b=float(p[6]),se=float(p[7]),p=float(p[8]))
else:
    for r in csv.DictReader(open(of),delimiter='\t'):
        if r['rsid'] in iv: out[r['rsid']]=dict(ea=r['ea'],oa=r['oa'],b=float(r['beta']),se=float(r['se']),p=float(r['p']))
R=[]
for rs,e in iv.items():
    o=out.get(rs)
    if not o: continue
    ea,oa,eaf=e['ea'],e['oa'],float(e['eaf'])
    if COMP.get(ea)==oa and 0.42<eaf<0.58: continue
    s=1 if (o['ea'],o['oa'])==(ea,oa) else -1 if (o['ea'],o['oa'])==(oa,ea) else 0
    if not s: continue
    bx=float(e['beta']); sx=float(e['se']); sg=np.sign(bx)
    zx=(bx/sx)**2; zy=(o['b']/o['se'])**2
    R.append(dict(rs=rs,bx=bx*sg,sx=sx,by=s*o['b']*sg,sy=o['se'],r2x=zx/(zx+nx),r2y=zy/(zy+ny)))
def mr(Rs,l):
    if len(Rs)<4: print(l,"too few"); return
    bx=np.array([r['bx'] for r in Rs]);sx=np.array([r['sx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);sy=np.array([r['sy'] for r in Rs]);n=len(Rs);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); sw=float(np.std([wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]))
    print(f"{l}\tn={n}\tIVW {b:+.4f} se {se:.4f} p={2*stats.norm.sf(abs(b/se)):.2e}\tWM {bw:+.4f} p={2*stats.norm.sf(abs(bw/sw)):.2e}")
print(f"== {lab}: matched {len(R)}")
mr(R,"all")
S=[r for r in R if r['r2x']>r['r2y']]
mr(S,f"Steiger-correct ({len(S)}/{len(R)})")
W=[r for r in R if r['r2x']<=r['r2y']]
print(f"   wrong-direction SNPs: {len(W)}")
