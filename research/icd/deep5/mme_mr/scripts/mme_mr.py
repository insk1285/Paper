import os, csv, math, collections, numpy as np, pysam, urllib.request, sys
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
BASE="https://ftp.ebi.ac.uk/1000g/ftp/release/20130502/"
WORK="/home/user/mrdata/ref"; os.makedirs(WORK,exist_ok=True)
panel=WORK+"/panel.txt"
if not os.path.exists(panel):
    urllib.request.urlretrieve(BASE+"integrated_call_samples_v3.20130502.ALL.panel",panel)
eur=[l.split("\t")[0] for l in open(panel).read().splitlines()[1:] if l.split("\t")[2]=="EUR"]
cwd="/home/user/mrdata/mme"
PTHR=float(sys.argv[1]) if len(sys.argv)>1 else 5e-8
R2=float(sys.argv[2]) if len(sys.argv)>2 else 0.01
OUTF=sys.argv[3] if len(sys.argv)>3 else "out_egfr_mme.tsv"
LABEL=sys.argv[4] if len(sys.argv)>4 else "eGFR (CKDGen EUR, ln)"

exp=[r for r in csv.DictReader(open(cwd+'/cis_mme.tsv'),delimiter='\t') if float(r['p_value'])<PTHR]
out={}
for r in csv.DictReader(open(cwd+'/'+OUTF),delimiter=' '):
    out[r['rsid']]=r
def sign(e,o):
    if (o['ea'],o['oa'])==(e['effect_allele'].upper(),e['other_allele'].upper()): return 1
    if (o['ea'],o['oa'])==(e['other_allele'].upper(),e['effect_allele'].upper()): return -1
    return 0
rows=[]; nomatch=0; palin=0; flip=0
for e in exp:
    o=out.get(e['rs_id'])
    if not o: nomatch+=1; continue
    ea,oa=e['effect_allele'].upper(),e['other_allele'].upper()
    eaf=float(e['effect_allele_frequency'])
    if COMP.get(ea)==oa and 0.42<eaf<0.58: palin+=1; continue
    s=sign(e,o)
    if not s: flip+=1; continue
    rows.append(dict(rs=e['rs_id'],pos=int(e['base_pair_location']),ea=ea,oa=oa,eaf=eaf,
        bx=float(e['beta']),sx=float(e['standard_error']),px=float(e['p_value']),
        by=s*float(o['beta']),sy=float(o['se']),py=float(o['p'])))
print(f"# exposure MME protein (GCST90469914, n=47,745 EUR), p<{PTHR:g}; outcome {LABEL}")
print(f"# cis candidates {len(exp)}, matched {len(rows)}, no rsid match {nomatch}, palindromic dropped {palin}, allele mismatch {flip}")
if not rows: raise SystemExit("no overlap")
def geno_for(c,rows):
    url=BASE+f"ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    want=collections.defaultdict(list)
    for r in rows: want[r['pos']].append(r)
    for a in range(4):
        try:
            tb=pysam.TabixFile(url); hdr=tb.header[-1].split("\t"); idx=[hdr.index(s) for s in eur]
            lines=list(tb.fetch(str(c),min(want)-1,max(want))); break
        except Exception as ex:
            print("retry",ex,flush=True)
    else: return {}
    g={}
    for line in lines:
        f=line.split("\t",9); p=int(f[1])
        if p not in want: continue
        ref,alt=f[3],f[4]
        if len(ref)!=1 or len(alt)!=1: continue
        for r in want[p]:
            if {r['ea'],r['oa']}!={ref,alt}: continue
            gg=line.rstrip("\n").split("\t")
            g[r['rs']]=np.array([int(gg[i][0])+int(gg[i][2]) for i in idx],dtype=np.float32)
    return g
def r2(a,b):
    if a.std()==0 or b.std()==0: return 0.0
    return float(np.corrcoef(a,b)[0,1]**2)
g=geno_for(3,rows)
kept=[]
for r in sorted(rows,key=lambda r:r['px']):
    if r['rs'] not in g or g[r['rs']].std()==0: continue
    if any(r2(g[r['rs']],g[q['rs']])>=R2 for q in kept): continue
    kept.append(r)
print(f"# in 1000G EUR {sum(1 for r in rows if r['rs'] in g)}, independent at r2<{R2}: {len(kept)}")
for r in kept:
    sg=np.sign(r['bx']); r['bx']*=sg; r['by']*=sg
bx=np.array([r['bx'] for r in kept]); by=np.array([r['by'] for r in kept])
sy=np.array([r['sy'] for r in kept]); n=len(kept); w=1/sy**2
b=np.sum(w*bx*by)/np.sum(w*bx**2)
if n==1: se=kept[0]['sy']/abs(kept[0]['bx']); q=float('nan')
else:
    q=float(np.sum(w*(by-b*bx)**2)); se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,q/(n-1)))
p=2*stats.norm.sf(abs(b/se))
print(f"\nIVW/Wald per 1 SD higher MME protein: {b:+.5f} ({se:.5f})  p={p:.3g}" + (f"   Q={q:.1f} on {n-1} df" if n>1 else ""))
print(f"ARNI direction (per 1 SD lower MME protein): {-b:+.5f}")
print(f"95% CI: {b-1.96*se:+.5f} to {b+1.96*se:+.5f}")
print("\nrsid\tpos\tea/oa\teaf\tF\tbeta_MME\tbeta_out(SE)\tp_out\tWald")
for r in kept:
    print(f"{r['rs']}\t{r['pos']}\t{r['ea']}/{r['oa']}\t{r['eaf']:.3f}\t{(r['bx']/r['sx'])**2:.1f}\t{r['bx']:+.4f}\t{r['by']:+.5f} ({r['sy']:.5f})\t{r['py']:.3g}\t{r['by']/r['bx']:+.5f}")
