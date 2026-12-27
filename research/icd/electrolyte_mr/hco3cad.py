import sys,math; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
CONF=['SBP','DBP','BMI','eGFR','HbA1c']
EXPC={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
def rd_med(p):
    d={}
    for ln in open(p):
        f=ln.rstrip('\n').split('\t')
        try: d[(f[0],int(f[1]))]=dict(ea=f[2],oa=f[3],b=float(f[4]),se=float(f[5]),p=float(f[7]))
        except ValueError: pass
    return d
cad=rd_med('/tmp/w/med/CAD_HCO3.rows')
iv=rd_iv('/tmp/w/ss/hco3_iv_ld.tsv')
T=[]
for k,x in iv.items():
    y=cad.get(k)
    if not y: continue
    if min(x['eaf'],1-x['eaf'])<0.01: continue
    if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
    s=sgn(x,y)
    if s is None: continue
    if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
    row=dict(rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],ex={}); ok=True
    for c in CONF:
        z=EXPC[c].get(k); s2=sgn(x,z) if z else None
        if s2 is None: ok=False;break
        row['ex'][c]=(s2*z['b'],z['se'],z['p'])
    if ok: T.append(row)
def est(T,label):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
    ei,eis,es_,ess=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
    print(f"{label:34s} k={k} IVW OR {math.exp(e):.3f} ({math.exp(e-1.96*se):.3f}-{math.exp(e+1.96*se):.3f}) p={z2p(e/se):.2g} | median OR {math.exp(med):.3f} p={z2p(med/ms):.2g} | Egger int p={z2p(ei/eis):.2g} | Q={Q:.0f}")
print('instruments with Aragam rows',len(cad),'; used',len(T))
est(T,'Aragam, all instruments')
est([t for t in T if all(t['ex'][c][2]>=5e-8 for c in CONF)],'Aragam, confounder loci removed')
m=mvmr(T,CONF); print(f"Aragam MVMR (SBP,DBP,BMI,eGFR,HbA1c): OR {math.exp(m[0]):.3f} p={z2p(m[0]/m[1]):.2g}")
