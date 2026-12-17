import os, csv, math, collections, numpy as np, pysam, urllib.request
from scipy import stats
COMP={"A":"T","T":"A","C":"G","G":"C"}
R2=0.01
BASE="https://ftp.ebi.ac.uk/1000g/ftp/release/20130502/"
WORK="/home/user/mrdata/ref"; os.makedirs(WORK,exist_ok=True)
panel=WORK+"/panel.txt"
if not os.path.exists(panel):
    urllib.request.urlretrieve(BASE+"integrated_call_samples_v3.20130502.ALL.panel",panel)
eur=[l.split("\t")[0] for l in open(panel).read().splitlines()[1:] if l.split("\t")[2]=="EUR"]
cwd="/home/user/mrdata/k"
exp=list(csv.DictReader(open(cwd+'/cis_k.tsv'),delimiter='\t'))
out={r['rsid']:r for r in csv.DictReader(open(cwd+'/cis_out.tsv'),delimiter='\t')}
def sign(e,o):
    if (o['ea'],o['oa'])==(e['ea'],e['oa']): return 1
    if (o['ea'],o['oa'])==(e['oa'],e['ea']): return -1
    return 0
bygene=collections.defaultdict(list)
for e in exp:
    o=out.get(e['rsid'])
    if not o: continue
    eaf=float(e['eaf'])
    if COMP.get(e['ea'])==e['oa'] and 0.42<eaf<0.58: continue
    s=sign(e,o)
    if not s: continue
    bygene[e['gene']].append(dict(rs=e['rsid'],chr=o['chr37'],pos=int(o['pos37']),ea=e['ea'],oa=e['oa'],
        bx=float(e['beta']),sx=float(e['se']),px=float(e['p']),by=s*float(o['beta']),sy=float(o['se']),py=float(o['p'])))
def geno_for(c,rows):
    url=BASE+f"ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    want=collections.defaultdict(list)
    for r in rows: want[r['pos']].append(r)
    tb=pysam.TabixFile(url); hdr=tb.header[-1].split("\t"); idx=[hdr.index(s) for s in eur]
    lo,hi=min(want)-1,max(want)
    for a in range(4):
        try: lines=list(tb.fetch(c,lo,hi)); break
        except Exception as ex:
            print("retry",c,ex,flush=True); tb=pysam.TabixFile(url)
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
print(f"# cis-MR, serum potassium -> eGFR, EUR 1000G clumping r2<{R2}, cis window gene +/-100 kb, exposure p<1e-4")
print("gene\tcand\tkept\testimate (SE)\tp\tinstruments")
for gene in sorted(bygene,key=lambda g:-len(bygene[g])):
    rows=bygene[gene]
    if rows[0]['chr'] in ('X','23'): continue
    g=geno_for(rows[0]['chr'],rows)
    kept=[]
    for r in sorted(rows,key=lambda r:r['px']):
        if r['rs'] not in g or g[r['rs']].std()==0: continue
        if any(r2(g[r['rs']],g[q['rs']])>=R2 for q in kept): continue
        kept.append(r)
    if not kept: print(f"{gene}\t{len(rows)}\t0\t-\t-\t-"); continue
    for r in kept:
        sg=np.sign(r['bx']); r['bx']*=sg; r['by']*=sg
    bx=np.array([r['bx'] for r in kept]); by=np.array([r['by'] for r in kept])
    sy=np.array([r['sy'] for r in kept]); n=len(kept); w=1/sy**2
    b=np.sum(w*bx*by)/np.sum(w*bx**2)
    if n==1:
        se=kept[0]['sy']/abs(kept[0]['bx'])
    else:
        Q=float(np.sum(w*(by-b*bx)**2)); se=math.sqrt(1/np.sum(w*bx**2))*math.sqrt(max(1,Q/(n-1)))
    p=2*stats.norm.sf(abs(b/se))
    names=",".join(f"{r['rs']}(F={(r['bx']/r['sx'])**2:.0f})" for r in kept[:4])
    print(f"{gene}\t{len(rows)}\t{n}\t{b:+.5f} ({se:.5f})\t{p:.2e}\t{names}")
