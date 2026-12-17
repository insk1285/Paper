import csv, gzip, math, sys, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
ivf, outf, sbpf, dbpf, lab = sys.argv[1:6]
iv={r['rsid']:r for r in csv.DictReader(open(ivf),delimiter='\t')}
out={}
f=gzip.open(outf,'rt'); f.readline()
for l in f:
    p=l.split()
    if p[2] in iv: out[p[2]]=dict(ea=p[3].upper(),oa=p[4].upper(),b=float(p[6]),se=float(p[7]),p=float(p[8]))
def load(fn): return {r['rsid']:dict(ea=r['ea'],oa=r['oa'],b=float(r['beta']),se=float(r['se']),p=float(r['p'])) for r in csv.DictReader(open(fn),delimiter='\t')}
sbp=load(sbpf); dbp=load(dbpf)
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
    r=dict(rs=rs,bx=bx*sg,sx=float(e['se']),by=s*o['b']*sg,sy=o['se'],py=o['p'])
    for t,d in (('sbp',sbp),('dbp',dbp)):
        q=d.get(rs); r[t+'p']=q['p'] if q else float('nan')
    R.append(r)
def mr(Rs,l):
    if len(Rs)<4: print(f"{l}\tn={len(Rs)} too few"); return
    bx=np.array([r['bx'] for r in Rs]);sx=np.array([r['sx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);sy=np.array([r['sy'] for r in Rs]);n=len(Rs);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); sw=float(np.std([wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]))
    print(f"{l}\tn={n}\tIVW {b:+.5f} se {se:.5f} p={2*stats.norm.sf(abs(b/se)):.2e}\tWM {bw:+.5f} p={2*stats.norm.sf(abs(bw/sw)):.2e}")
print(f"=== {lab}")
mr(R,"all")
have=[r for r in R if not math.isnan(r['sbpp']) and not math.isnan(r['dbpp'])]
mr([r for r in have if r['sbpp']>5e-8 and r['dbpp']>5e-8],"drop BP p<5e-8")
mr([r for r in have if r['sbpp']>1e-5 and r['dbpp']>1e-5],"drop BP p<1e-5")
