import sys,math,json; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
CONF=['SBP','DBP','BMI','HbA1c']   # eGFR is the outcome: never used as a confounder
EXPC={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
EG={}
for ln in open('/tmp/w/egfr/egfr_rows.tsv').readlines()[1:]:
    f=ln.split()
    try: EG[f[2]]=dict(ea=f[3].upper(),oa=f[4].upper(),eaf=float(f[5]),b=float(f[6]),se=float(f[7]),p=float(f[8]),n=float(f[9]))
    except ValueError: pass
res={}
def line(T,label):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
    ei,eis,es_,ess=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
    print(f"  {label:34s} k={k:3d} IVW {e:+.4f} (SE {se:.4f}) p={z2p(e/se):.2g} | median {med:+.4f} p={z2p(med/ms):.2g} | Egger int p={z2p(ei/eis):.2g} | Q={Q:.0f}")
    return dict(k=k,b=e,se=se,p=z2p(e/se),med=med,medp=z2p(med/ms),eggp=z2p(ei/eis),Q=Q)
NX={'na':421240,'k':421503,'cl':412569,'hco3':412513}
for e in ['k','na','cl','hco3']:
    iv=rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv'); T=[]
    for key,x in iv.items():
        y=EG.get(x['rs'])
        if not y: continue
        if min(x['eaf'],1-x['eaf'])<0.01: continue
        if len(x['ea'])>1 or len(x['oa'])>1: continue
        s=sgn(x,y)
        if s is None: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        row=dict(rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],py=y['p'],ny=y['n'],ex={}); ok=True
        for c in CONF:
            z=EXPC[c].get(key); s2=sgn(x,z) if z else None
            if s2 is None: ok=False;break
            row['ex'][c]=(s2*z['b'],z['se'],z['p'])
        if ok: T.append(row)
    print('==',e,'instruments',len(iv),'matched',len(T))
    d={}
    d['all']=line(T,'all instruments')
    d['noEGFR']=line([t for t in T if t['py']>=5e-8],'drop eGFR p<5e-8 loci')
    d['noPleio']=line([t for t in T if all(t['ex'][c][2]>=5e-8 for c in CONF)],'drop SBP/DBP/BMI/HbA1c loci')
    zx=lambda t:(t['bx']/t['sx'])**2; zy=lambda t:(t['by']/t['sy'])**2
    S=[t for t in T if zx(t)/(zx(t)+NX[e])>zy(t)/(zy(t)+t['ny'])]
    d['steiger']=line(S,f'Steiger (kept {len(S)}/{len(T)})')
    m=mvmr(T,CONF); d['mvmr']=dict(b=m[0],p=z2p(m[0]/m[1])); print(f"  MVMR (SBP,DBP,BMI,HbA1c)           IVW {m[0]:+.4f} p={z2p(m[0]/m[1]):.2g}")
    res[e]=d
json.dump(res,open('/tmp/w/egfr_atlas.json','w'))
