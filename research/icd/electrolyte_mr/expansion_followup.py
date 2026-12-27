import sys,json,math
sys.argv=['x','wave1']
src=open('/home/user/Paper/research/icd/electrolyte_mr/atlas_exp.py').read().split('res=[]')[0]
exec(src)
EXPC['eGFR']=EXPC.get('eGFR') or rd_cat('/tmp/w/mv/eGFR.rows')
def build(code,e,confs):
    og=rd_fg(f'/tmp/w/out/{code}.rows'); T=[]
    for k,x in IV[e].items():
        y=og.get(k)
        if not y or min(x['eaf'],1-x['eaf'])<0.01: continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
        s=sgn(x,y)
        if s is None or ({x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6): continue
        row=dict(k=k,rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],ex={})
        for c in confs:
            z=EXPC[c].get(k); s2=sgn(x,z) if z else None
            row['ex'][c]=(s2*z['b'],z['se'],z['p']) if s2 else (0,1,1)
        T.append(row)
    return T
def fit(T,lab):
    if len(T)<10: print(lab,'too few'); return None
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    b,se,Q,k=ivw([t['bx'] for t in T],r,sr); m,ms=wmedian(r,sr)
    print(f"  {lab:46s} k={k:3d} OR {math.exp(b):.3f} p={z2p(b/se):.2g} | median OR {math.exp(m):.3f} p={z2p(m/ms):.2g} | Q={Q:.0f}")
    return dict(label=lab,k=k,OR=math.exp(b),p=z2p(b/se),med_OR=math.exp(m),med_p=z2p(m/ms),Q=Q)
out={}
# outcome-side T2D evidence per instrument position (from atlas T2D endpoint rows)
t2d=rd_fg('/tmp/w/out/T2D.rows')
T2Dloc={k for k,y in t2d.items() if y['p']<5e-8}
def drop_t2d(T): return [t for t in T if t['k'] not in T2Dloc]
for code in ['GEST_DIABETES','O15_PREG_OTHER_MAT_DISORD','T2D_WIDE']:
    print('==',code,'Cl')
    T=build(code,'cl',[]); L=[]
    L.append(fit(T,'all'))
    D=drop_t2d(T); L.append(fit(D,f'drop T2D p<5e-8 loci ({len(T)-len(D)} removed)'))
    # Cl instruments with T2D p<1e-3 (looser)
    D2=[t for t in T if t2d.get(t['k'],{'p':1})['p']>=1e-3]; L.append(fit(D2,f'drop T2D p<1e-3 loci ({len(T)-len(D2)} removed)'))
    # leave-one-out range
    import statistics
    lo=[]
    for i in range(len(T)):
        S=T[:i]+T[i+1:]; r=[t['by']/t['bx'] for t in S]; sr=[t['sy']/abs(t['bx']) for t in S]; b,se,_,_=ivw([t['bx'] for t in S],r,sr); lo.append(z2p(b/se))
    print('  leave-one-out p range %.1e - %.1e'%(min(lo),max(lo))); L.append(dict(loo_p=[min(lo),max(lo)]))
    out[code]=L
print('== N14_RENFAIL K')
T=build('N14_RENFAIL','k',['eGFR']); L=[fit(T,'all')]
L.append(fit([t for t in T if t['ex']['eGFR'][2]>=5e-8],'drop eGFR p<5e-8 loci (MVP eGFR GWAS)'))
ck={}
for ln in open('/tmp/w/egfr/egfr_rows.tsv').readlines()[1:]:
    f=ln.split()
    try: ck[f[2]]=float(f[8])
    except: pass
L.append(fit([t for t in T if ck.get(t['rs'],1)>=5e-8],'drop CKDGen eGFR p<5e-8 loci'))
out['N14_RENFAIL']=L
json.dump(out,open('/home/user/Paper/research/icd/electrolyte_mr/expansion_followup.json','w'),indent=1)
