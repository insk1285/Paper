import sys,math,json; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
CONF=['SBP','DBP','BMI','eGFR','HbA1c']
EXPC={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
iv=rd_iv('/tmp/w/ss/cl_iv_ld.tsv')
def build(og, need=CONF):
    T=[]
    for k,x in iv.items():
        y=og.get(k)
        if not y: continue
        if min(x['eaf'],1-x['eaf'])<0.01: continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
        s=sgn(x,y)
        if s is None: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        row=dict(rs=x['rs'],key=k,bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],ex={},p=y['p'])
        ok=True
        for c in need:
            z=EXPC[c].get(k); s2=sgn(x,z) if z else None
            if s2 is None: ok=False;break
            row['ex'][c]=(s2*z['b'],z['se'],z['p'])
        if ok: T.append(row)
    return T
def est(T):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
    return f"k={k} IVW OR {math.exp(e):.3f} ({math.exp(e-1.96*se):.3f}-{math.exp(e+1.96*se):.3f}) p={z2p(e/se):.2g} | median OR {math.exp(med):.3f} p={z2p(med/ms):.2g} | Q={Q:.0f}"
ST={'FinnGen':{'rs35198068','rs76895963','rs7756992','rs2067819','rs10811661','rs3829109'},'Xue':{'rs35198068','rs7756992','rs10811661'}}
NF='rs7193778'
for nm,og in [('FinnGen',rd_fg('/tmp/w/out/T2D.rows')),('Xue',rd_cat('/tmp/w/rep/T2D_XUE.rows'))]:
    # Xue rows are harmonised catalog; rd_cat expects '#'-header form
    T=build(og,need=[])
    print('==',nm)
    print('all                     ',est(T))
    print('minus NFAT5             ',est([t for t in T if t['rs']!=NF]))
    S=[t for t in T if t['rs'] not in ST[nm]]
    print('Steiger-filtered        ',est(S))
    S2=[t for t in S if t['rs']!=NF]
    print('Steiger + minus NFAT5   ',est(S2))
    # B4: add HbA1c (circular for T2D by design) on Steiger-filtered set
    T4=build(og,need=['HbA1c'])
    T4=[t for t in T4 if t['rs'] not in ST[nm]]
    m=mvmr(T4,['HbA1c'])
    print(f'B4 MVMR +HbA1c (Steiger-filtered, k={len(T4)}): OR {math.exp(m[0]):.3f} p={z2p(m[0]/m[1]):.2g}  [circular: HbA1c measures the outcome]')
    T5=build(og,need=['SBP','DBP','BMI','eGFR'])
    T5=[t for t in T5 if t['rs'] not in ST[nm]]
    m=mvmr(T5,['SBP','DBP','BMI','eGFR'])
    print(f'   MVMR atlas confounders only (no HbA1c) k={len(T5)}: OR {math.exp(m[0]):.3f} p={z2p(m[0]/m[1]):.2g}')
