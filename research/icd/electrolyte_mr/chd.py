import sys,math,json; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas2.py').read().split('CONF=[')[0])
MED=['LDL','HDL','TG']
def rd_med(p):
    d={}
    for ln in open(p):
        f=ln.rstrip('\n').split('\t')
        try: d[(f[0],int(f[1]))]=dict(ea=f[2],oa=f[3],b=float(f[4]),se=float(f[5]),p=float(f[7]))
        except ValueError: pass
    return d
CONF=['SBP','DBP','BMI','eGFR','HbA1c']
E1={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
E2={m:rd_med(f'/tmp/w/med/{m}.rows') for m in MED}
ALL=CONF+MED; EXPC={**E1,**E2}
iv=rd_iv('/tmp/w/ss/cl_iv_ld.tsv')
OUTS=['I9_CHD','I9_MI_STRICT','I9_ANGINA','I9_UAP','I9_CORATHER','I9_REVASC','I9_ATHSCLE']
def build(code):
    og=rd_fg(f'/tmp/w/out/{code}.rows'); T=[]
    for k,x in iv.items():
        y=og.get(k)
        if not y: continue
        if min(x['eaf'],1-x['eaf'])<0.01: continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
        s=sgn(x,y)
        if s is None: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        row=dict(rs=x['rs'],key=k,bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],ex={})
        ok=True
        for c in ALL:
            z=EXPC[c].get(k); s2=sgn(x,z) if z else None
            if s2 is None: ok=False; break
            row['ex'][c]=(s2*z['b'],z['se'],z['p'])
        if ok: T.append(row)
    return T
def est(T):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
    ei,eis,es_,ess=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
    return dict(k=k,or_=math.exp(e),lo=math.exp(e-1.96*se),hi=math.exp(e+1.96*se),p=z2p(e/se),
                med=math.exp(med),medp=z2p(med/ms),eggint=ei,eggintp=z2p(ei/eis),egg=math.exp(es_),Q=Q)
res={}
for code in OUTS:
    T=build(code)
    if len(T)<20: print(code,'k=',len(T),'skip'); continue
    d=dict(all=est(T))
    d['noLipid']=est([t for t in T if all(t['ex'][m][2]>=5e-8 for m in MED)])
    d['noAny']=est([t for t in T if all(t['ex'][c][2]>=5e-8 for c in ALL)])
    for nm,ex in [('mv_conf',CONF),('mv_lipid',MED),('mv_all',ALL)]:
        m=mvmr(T,ex)
        d[nm]=dict(or_=math.exp(m[0]),p=z2p(m[0]/m[1]),lo=math.exp(m[0]-1.96*m[1]),hi=math.exp(m[0]+1.96*m[1])) if m else None
    res[code]=d
    a=d['all']
    print(f"{code:14s} k={a['k']:3d} IVW {a['or_']:.3f} ({a['lo']:.3f}-{a['hi']:.3f}) p={a['p']:.2g} | med {a['med']:.3f} p={a['medp']:.2g} | egg_int p={a['eggintp']:.2g} | Q={a['Q']:.0f}",flush=True)
    print(f"{'':14s}  drop lipid-loci k={d['noLipid']['k']} OR {d['noLipid']['or_']:.3f} p={d['noLipid']['p']:.2g} | drop all-loci k={d['noAny']['k']} OR {d['noAny']['or_']:.3f} p={d['noAny']['p']:.2g}")
    for nm in ['mv_conf','mv_lipid','mv_all']:
        v=d[nm]
        print(f"{'':14s}  MVMR {nm:9s} OR {v['or_']:.3f} ({v['lo']:.3f}-{v['hi']:.3f}) p={v['p']:.2g}" if v else f"  MVMR {nm} singular")
# two-step: chloride -> mediators (does chloride even move lipids?)
print('\nchloride -> mediator (same-cohort MR, indicative only)')
T=build('I9_CHD')
for m in ALL:
    r=[t['ex'][m][0]/t['bx'] for t in T]; sr=[t['ex'][m][1]/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr)
    print(f'  Cl -> {m:6s} beta {e:+.4f} SE {se:.4f} p={z2p(e/se):.2g}')
json.dump(res,open('/tmp/w/ss/chd.json','w'),indent=1)
