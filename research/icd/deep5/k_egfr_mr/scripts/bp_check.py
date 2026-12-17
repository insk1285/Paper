import csv, gzip, math, numpy as np
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
iv={r['rsid']:r for r in csv.DictReader(open('iv_k.tsv'),delimiter='\t')}
out={}
f=gzip.open('egfr.gz','rt'); f.readline()
for l in f:
    p=l.split()
    if p[2] in iv: out[p[2]]=dict(ea=p[3].upper(),oa=p[4].upper(),b=float(p[6]),se=float(p[7]),p=float(p[8]))
def load(fn):
    d={}
    for r in csv.DictReader(open(fn),delimiter='\t'):
        d[r['rsid']]=dict(ea=r['ea'],oa=r['oa'],b=float(r['beta']),se=float(r['se']),p=float(r['p']))
    return d
sbp=load('sbp_iv.tsv'); dbp=load('dbp_iv.tsv')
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
    for tag,d in (('sbp',sbp),('dbp',dbp)):
        q=d.get(rs)
        if q and sign(e,q):
            r[tag]=sign(e,q)*q['b']*sg; r[tag+'_se']=q['se']; r[tag+'p']=q['p']
        else:
            r[tag]=float('nan'); r[tag+'_se']=float('nan'); r[tag+'p']=float('nan')
    R.append(r)
def mr(Rs,lab):
    if len(Rs)<4: print(f"{lab}\tn={len(Rs)} too few"); return
    bx=np.array([r['bx'] for r in Rs]);sx=np.array([r['sx'] for r in Rs]);by=np.array([r['by'] for r in Rs]);sy=np.array([r['sy'] for r in Rs]);n=len(Rs);w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2);Q=float(np.sum(w*(by-b*bx)**2));se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    def wm(bx,by,sy):
        be=by/bx; wt=(bx/sy)**2; o=np.argsort(be); be,wt=be[o],wt[o]; cw=np.cumsum(wt)-0.5*wt; cw/=wt.sum(); j=np.searchsorted(cw,0.5)-1; j=max(0,min(j,len(be)-2)); return be[j]+(be[j+1]-be[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
    bw=wm(bx,by,sy); rng=np.random.default_rng(1); sw=float(np.std([wm(rng.normal(bx,sx),rng.normal(by,sy),sy) for _ in range(2000)]))
    print(f"{lab}\tn={n}\tIVW {b:+.5f} se {se:.5f} p={2*stats.norm.sf(abs(b/se)):.2e}\tWM {bw:+.5f} p={2*stats.norm.sf(abs(bw/sw)):.2e}")
print("=== potassium -> eGFR (European), blood-pressure checks")
mr(R,"all")
have=[r for r in R if not math.isnan(r['sbp']) and not math.isnan(r['dbp'])]
print(f"with BP lookup: {len(have)}")
for thr,lab in ((5e-8,'5e-8'),(1e-5,'1e-5'),(1e-3,'1e-3')):
    keep=[r for r in have if r['sbpp']>thr and r['dbpp']>thr]
    mr(keep,f"drop SBP or DBP p<{lab}")
print("\n=== share of instruments that are blood-pressure variants")
for thr,lab in ((5e-8,'5e-8'),(1e-5,'1e-5')):
    k=sum(1 for r in have if r['sbpp']<=thr or r['dbpp']<=thr)
    print(f"  p<{lab}: {k}/{len(have)} ({100*k/len(have):.0f}%)")
print("\n=== MVMR: potassium + SBP -> eGFR (potassium instruments only)")
for second,nm in (('sbp','SBP'),('dbp','DBP')):
    Rs=[r for r in have]
    bx=np.array([r['bx'] for r in Rs]); b2=np.array([r[second] for r in Rs]); by=np.array([r['by'] for r in Rs]); sy=np.array([r['sy'] for r in Rs])
    s2=np.array([r[second+'_se'] for r in Rs]); n=len(Rs); w=1/sy**2
    X=np.column_stack([bx,b2]); W=np.diag(w); A=X.T@W@X; c=np.linalg.solve(A,X.T@W@by)
    r=by-X@c; phi=max(1,float(r@W@r)/(n-2)); cov=np.linalg.inv(A)*phi; se=np.sqrt(np.diag(cov))
    # conditional F for each exposure (approximate, Sanderson-Windmeijer style)
    d=np.linalg.lstsq(np.column_stack([b2,np.ones(n)]),bx,rcond=None)[0]
    res=bx-np.column_stack([b2,np.ones(n)])@d
    Fk=float(np.sum((res/np.array([r['sx'] for r in Rs]))**2)/(n-1))
    d2=np.linalg.lstsq(np.column_stack([bx,np.ones(n)]),b2,rcond=None)[0]
    res2=b2-np.column_stack([bx,np.ones(n)])@d2
    F2=float(np.sum((res2/s2)**2)/(n-1))
    print(f"  with {nm}: K {c[0]:+.5f} se {se[0]:.5f} p={2*stats.norm.sf(abs(c[0]/se[0])):.2e}\t{nm} {c[1]:+.6f} se {se[1]:.6f} p={2*stats.norm.sf(abs(c[1]/se[1])):.2e}\tcond F: K={Fk:.1f} {nm}={F2:.1f}")
