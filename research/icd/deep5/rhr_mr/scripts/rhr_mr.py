import os,sys,csv,math,gzip,collections,numpy as np,pysam,urllib.request
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
BASE="https://ftp.ebi.ac.uk/1000g/ftp/release/20130502/"
WORK="/home/user/mrdata/ref"; os.makedirs(WORK,exist_ok=True)
panel=WORK+"/panel.txt"
if not os.path.exists(panel):
    urllib.request.urlretrieve(BASE+"integrated_call_samples_v3.20130502.ALL.panel",panel)
eur=[l.split("\t")[0] for l in open(panel).read().splitlines()[1:] if l.split("\t")[2]=="EUR"]

EXP=sys.argv[1]            # instrument file: chr pos ea oa eaf beta se p  (tab)
OUTF=sys.argv[2]           # harmonised outcome file: chr pos rsid ea oa eaf beta se p n (space)
LABEL=sys.argv[3]
EXPLAB=sys.argv[4]
NEXP=float(sys.argv[5])
R2=float(sys.argv[6]) if len(sys.argv)>6 else 0.001
KB=int(sys.argv[7]) if len(sys.argv)>7 else 1000000

exp=[]
for l in open(EXP):
    f=l.split()
    if f[0]=='chr': continue
    exp.append(dict(c=f[0],pos=int(f[1]),ea=f[2].upper(),oa=f[3].upper(),eaf=float(f[4]),
                    bx=float(f[5]),sx=float(f[6]),px=float(f[7])))
exp.sort(key=lambda r:r['px'])
pruned=[]
for r in exp:
    if any(k['c']==r['c'] and abs(k['pos']-r['pos'])<KB for k in pruned): continue
    pruned.append(r)

out={}
for l in open(OUTF):
    f=l.split()
    if f[0]=='chr': continue
    out[(f[0],int(f[1]))]=dict(rs=f[2],ea=f[3].upper(),oa=f[4].upper(),eaf=float(f[5]),
                               by=float(f[6]),sy=float(f[7]),py=float(f[8]),ny=float(f[9]))
rows=[];nm=0;pal=0;mm=0
for e in pruned:
    o=out.get((e['c'],e['pos']))
    if not o: nm+=1; continue
    if COMP.get(e['ea'])==e['oa'] and 0.42<e['eaf']<0.58: pal+=1; continue
    if (o['ea'],o['oa'])==(e['ea'],e['oa']): s=1
    elif (o['ea'],o['oa'])==(e['oa'],e['ea']): s=-1
    elif (COMP.get(o['ea']),COMP.get(o['oa']))==(e['ea'],e['oa']): s=1
    elif (COMP.get(o['ea']),COMP.get(o['oa']))==(e['oa'],e['ea']): s=-1
    else: mm+=1; continue
    r=dict(e); r.update(rs=o['rs'],by=s*o['by'],sy=o['sy'],py=o['py'],ny=o['ny']); rows.append(r)

# long-range LD regions (GRCh37): keep only the strongest SNP in each
LRLD=[("6",25000000,34000000),("8",8000000,12000000),("17",43000000,46000000),("11",45000000,57000000),("2",85000000,100500000),("3",47500000,50000000)]
def region(r):
    for c,a,b in LRLD:
        if r['c']==c and a<=r['pos']<=b: return (c,a,b)
    return None
seen_reg=set(); stage=[]; lrld_dropped=0
for r in sorted(rows,key=lambda r:r['px']):
    g=region(r)
    if g is not None:
        if g in seen_reg: lrld_dropped+=1; continue
        seen_reg.add(g)
    stage.append(r)

# LD check for pairs within 2 Mb on one chromosome (beyond 2 Mb r2 is negligible outside LRLD)
import pickle
CACHE="/home/user/mrdata/ref/geno_cache.pkl"
_cache=pickle.load(open(CACHE,'rb')) if os.path.exists(CACHE) else {}
def geno(c,positions):
    url=BASE+f"ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    g={}
    positions=[p for p in positions if (c,p) not in _cache]
    for p in list(positions): pass
    if not positions: return g
    try:
        tb=pysam.TabixFile(url); hdr=tb.header[-1].split("\t"); idx=[hdr.index(s) for s in eur]
    except Exception as ex:
        print("# chr",c,"open failed:",ex,flush=True); return g
    for p in positions:
        for a in range(3):
            try:
                for line in tb.fetch(str(c),p-1,p):
                    f=line.split("\t",9)
                    if int(f[1])!=p or len(f[3])!=1 or len(f[4])!=1: continue
                    gg=line.rstrip("\n").split("\t")
                    g[p]=np.array([int(gg[i][0])+int(gg[i][2]) for i in idx],dtype=np.float32)
                break
            except Exception:
                continue
    return g
near=collections.defaultdict(set)
for i,a in enumerate(stage):
    for b in stage[i+1:]:
        if a['c']==b['c'] and abs(a['pos']-b['pos'])<2000000:
            near[a['c']].add(a['pos']); near[a['c']].add(b['pos'])
G={}
for c,ps in near.items():
    for p,v in geno(c,sorted(ps)).items(): _cache[(c,p)]=v
    for p in ps:
        if (c,p) in _cache: G[(c,p)]=_cache[(c,p)]
pickle.dump(_cache,open(CACHE,'wb'))
print(f"# genotype cache entries: {len(_cache)}",flush=True)
def r2(a,b):
    if a.std()==0 or b.std()==0: return 0.0
    return float(np.corrcoef(a,b)[0,1]**2)
kept=[];dropped=0
for r in stage:
    k=(r['c'],r['pos']); bad=False
    if k in G:
        for q in kept:
            kq=(q['c'],q['pos'])
            if kq in G and q['c']==r['c'] and abs(q['pos']-r['pos'])<2000000 and r2(G[k],G[kq])>=R2:
                bad=True; break
    if bad: dropped+=1; continue
    kept.append(r)

print(f"# exposure {EXPLAB}; outcome {LABEL}")
print(f"# genome-wide significant {len(exp)} -> distance-pruned ({KB/1e6:g} Mb) {len(pruned)}")
print(f"# matched in outcome {len(rows)}, unmatched {nm}, palindromic dropped {pal}, allele mismatch {mm}")
print(f"# long-range LD regions collapsed: {lrld_dropped} dropped; LD check within 2 Mb dropped {dropped} at r2>={R2} -> instruments {len(kept)}")

for r in kept:
    sg=np.sign(r['bx']); r['bx']*=sg; r['by']*=sg; r['eaf']=r['eaf'] if sg>0 else 1-r['eaf']
bx=np.array([r['bx'] for r in kept]); sx=np.array([r['sx'] for r in kept])
by=np.array([r['by'] for r in kept]); sy=np.array([r['sy'] for r in kept])
n=len(kept); w=1/sy**2
F=(bx/sx)**2
b=np.sum(w*bx*by)/np.sum(w*bx**2)
q=float(np.sum(w*(by-b*bx)**2))
se_fe=math.sqrt(1/np.sum(w*bx**2))
se=se_fe*math.sqrt(max(1.0,q/(n-1)))
p=2*stats.norm.sf(abs(b/se))
print(f"\nF: mean {F.mean():.1f}, min {F.min():.1f}; total {F.sum():.0f}")
print(f"IVW (multiplicative random effects): {b:+.6f} ({se:.6f})  p={p:.3g}")
print(f"  95% CI {b-1.96*se:+.6f} to {b+1.96*se:+.6f}")
print(f"  Cochran Q {q:.1f} on {n-1} df, p={stats.chi2.sf(q,n-1):.3g}, I2={max(0,1-(n-1)/q)*100 if q>0 else 0:.0f}%")

# weighted median
ratio=by/bx; wt=(bx**2)/(sy**2); o=np.argsort(ratio)
rr=ratio[o]; ww=wt[o]/wt.sum(); cs=np.cumsum(ww)-0.5*ww
k=np.searchsorted(cs,0.5)
k=min(max(k,1),n-1)
wm=rr[k-1]+(rr[k]-rr[k-1])*(0.5-cs[k-1])/(cs[k]-cs[k-1])
boot=[]
rng=np.random.default_rng(7)
for _ in range(1000):
    bys=rng.normal(by,sy); bxs=rng.normal(bx,sx)
    rt=bys/bxs; wtb=(bxs**2)/(sy**2); oo=np.argsort(rt)
    r2_=rt[oo]; w2=wtb[oo]/wtb.sum(); c2=np.cumsum(w2)-0.5*w2
    kk=min(max(np.searchsorted(c2,0.5),1),n-1)
    boot.append(r2_[kk-1]+(r2_[kk]-r2_[kk-1])*(0.5-c2[kk-1])/(c2[kk]-c2[kk-1]))
wse=float(np.std(boot))
print(f"Weighted median: {wm:+.6f} ({wse:.6f})  p={2*stats.norm.sf(abs(wm/wse)):.3g}")

# MR-Egger
X=np.vstack([np.ones(n),bx]).T; W=np.diag(w)
cov=np.linalg.inv(X.T@W@X); beta=cov@(X.T@W@by)
res=by-X@beta; s2=float(res@W@res)/(n-2); cov=cov*s2
print(f"MR-Egger slope: {beta[1]:+.6f} ({math.sqrt(cov[1,1]):.6f})  p={2*stats.t.sf(abs(beta[1]/math.sqrt(cov[1,1])),n-2):.3g}")
print(f"MR-Egger intercept: {beta[0]:+.6f} ({math.sqrt(cov[0,0]):.6f})  p={2*stats.t.sf(abs(beta[0]/math.sqrt(cov[0,0])),n-2):.3g}")

# Steiger
ny=np.array([r['ny'] for r in kept])
eaf=np.clip(np.array([r['eaf'] for r in kept]),0.001,0.999)
vx=2*eaf*(1-eaf)*bx**2
r2x=vx/(vx+2*eaf*(1-eaf)*sx**2*NEXP)
vy=2*eaf*(1-eaf)*by**2
r2y=vy/(vy+2*eaf*(1-eaf)*sy**2*ny)
print(f"Steiger: exposure r2 sum {r2x.sum()*100:.2f}%, instruments where outcome r2 > exposure r2: {(r2y>r2x).sum()}/{n}")
print(f"\nmean outcome n {ny.mean():.0f}")

# outlier-trimmed IVW (Bonferroni on per-SNP Q contribution)
qc=w*(by-b*bx)**2
thr=stats.chi2.isf(0.05/n,1)
m=qc<thr
if m.sum()<n:
    bx2,by2,sy2=bx[m],by[m],sy[m]; n2=int(m.sum()); w2=1/sy2**2
    b2=np.sum(w2*bx2*by2)/np.sum(w2*bx2**2)
    q2=float(np.sum(w2*(by2-b2*bx2)**2))
    se2=math.sqrt(1/np.sum(w2*bx2**2))*math.sqrt(max(1.0,q2/(n2-1)))
    print(f"\nOutliers removed {n-n2} (Q contribution > {thr:.1f}); instruments {n2}")
    print(f"IVW trimmed: {b2:+.6f} ({se2:.6f})  p={2*stats.norm.sf(abs(b2/se2)):.3g}")
    print(f"  95% CI {b2-1.96*se2:+.6f} to {b2+1.96*se2:+.6f}")
    print(f"  Cochran Q {q2:.1f} on {n2-1} df, I2={max(0,1-(n2-1)/q2)*100 if q2>0 else 0:.0f}%")
else:
    print("\nNo Q outliers at Bonferroni threshold")

tab=sorted(kept,key=lambda r:r['px'])[:12]
print("\nrsid\tchr:pos\tea/oa\teaf\tF\tbeta_exp\tbeta_out(SE)\tp_out\tratio")
for r in tab:
    print(f"{r['rs']}\t{r['c']}:{r['pos']}\t{r['ea']}/{r['oa']}\t{r['eaf']:.3f}\t{(r['bx']/r['sx'])**2:.0f}\t{r['bx']:+.4f}\t{r['by']:+.6f} ({r['sy']:.6f})\t{r['py']:.3g}\t{r['by']/r['bx']:+.6f}")
