import sys,math,json,time; sys.path.insert(0,'/tmp/w/ld'); sys.path.insert(0,'/tmp/w')
from tbx import Tabix
from concurrent.futures import ThreadPoolExecutor
CL='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475194/harmonised/GCST90475194.h.tsv.gz'
FG='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz'
comp={'A':'T','T':'A','C':'G','G':'C'}
W=0.04; P1=1e-4; P2=1e-4; P12=1e-5
def labf(b,se):
    r=W/(W+se*se); z=b/se
    return 0.5*math.log(1-r)+0.5*r*z*z
def lsum(v):
    m=max(v); return m+math.log(sum(math.exp(x-m) for x in v))
def coloc(rows):
    l1=[labf(b1,s1) for b1,s1,b2,s2 in rows]
    l2=[labf(b2,s2) for b1,s1,b2,s2 in rows]
    l0=0.0
    h1=math.log(P1)+lsum(l1); h2=math.log(P2)+lsum(l2)
    h4=math.log(P12)+lsum([a+b for a,b in zip(l1,l2)])
    # H3: independent causal variants, different snps
    tot=lsum([a+b for a,b in zip(l1,l2)])
    s1_=lsum(l1); s2_=lsum(l2)
    h3=math.log(P1)+math.log(P2)+math.log(max(math.exp(s1_+s2_)-math.exp(tot),1e-300))
    v=[l0,h1,h2,h3,h4]; d=lsum(v)
    return [math.exp(x-d) for x in v]
loci=[]
for ln in open('/tmp/w/ss/cl_iv_ld.tsv'):
    f=ln.rstrip().split('\t'); loci.append((f[0],int(f[1]),f[8],float(f[7])))
loci.sort(key=lambda r:r[3])
top=[]
for c,p,rs,pv in loci:
    if any(c==c2 and abs(p-p2)<1_000_000 for c2,p2,_,_ in top): continue
    top.append((c,p,rs,pv))
    if len(top)>=12: break
TC=Tabix(CL,'/tmp/w/ld/gc_cl.tbi')
TO={o:Tabix(FG%o,f'/tmp/w/ld/fg_{o}.tbi') for o in ['I9_CHD','I9_MI_STRICT']}
def win(T,c,s,e,cat):
    d={}
    for q,ln in T.rows(c,s,e):
        f=ln.decode().split('\t')
        try:
            if cat: d[q]=(f[2],f[3],float(f[4]),float(f[5]))
            else: d[q]=(f[3],f[2],float(f[8]),float(f[9]))
        except (ValueError,IndexError): pass
    return d
def job(t):
    c,p,rs,pv=t; s,e=max(1,p-200000),p+200000
    a=win(TC,c,s,e,True); out={}
    for o,T in TO.items():
        b=win(T,c,s,e,False); rows=[]
        for q,(ea,oa,b1,s1) in a.items():
            z=b.get(q)
            if not z: continue
            ea2,oa2,b2,s2=z
            if {ea,oa}=={ea2,oa2}: sg=1 if ea==ea2 else -1
            elif len(ea)==1 and len(oa)==1 and {comp[ea],comp[oa]}=={ea2,oa2}: sg=1 if comp[ea]==ea2 else -1
            else: continue
            if s1<=0 or s2<=0: continue
            rows.append((b1,s1,sg*b2,s2))
        out[o]=(len(rows),coloc(rows) if len(rows)>=50 else None)
    return (c,p,rs,pv,len(a),out)
t0=time.time()
with ThreadPoolExecutor(6) as ex: R=list(ex.map(job,top))
print('locus              cl_p      nvar   outcome        nshared  PP0   PP1   PP2   PP3   PP4')
js=[]
for c,p,rs,pv,na,out in R:
    for o,(n,pp) in out.items():
        if pp: print(f'{rs:12s} {c}:{p:<10d} {pv:.1e} {na:5d}   {o:13s} {n:5d}   '+'  '.join(f'{x:.2f}' for x in pp))
        else:  print(f'{rs:12s} {c}:{p:<10d} {pv:.1e} {na:5d}   {o:13s} {n:5d}   too few shared')
        js.append(dict(rs=rs,chrom=c,pos=p,cl_p=pv,outcome=o,nshared=n,pp=pp))
json.dump(js,open('/tmp/w/ss/coloc.json','w'),indent=1)
print('elapsed',round(time.time()-t0),'s')
