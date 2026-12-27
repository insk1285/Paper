import gzip,sys,json
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
IV=[]
for l in open('/tmp/w/egfr/iv_egfr.tsv').readlines()[1:]:
    f=l.split(); IV.append(dict(rs=f[2],ea=f[3],oa=f[4],eaf=float(f[5]),b=float(f[6]),se=float(f[7]),n=float(f[9])))
rs={x['rs'] for x in IV}
FILES={'k':'K','na':'Na','cl':'Cl','hco3':'HCO3'}
NY={'na':421240,'k':421503,'cl':412569,'hco3':412513}
comp={'A':'T','T':'A','C':'G','G':'C'}
res={}
for e,fn in FILES.items():
    O={}
    with gzip.open(f'/tmp/w/ss/{fn}.gz','rt') as f:
        f.readline()
        for ln in f:
            t=ln.split('\t',9)
            if t[8] in rs: O[t[8]]=(t[2],t[3],float(t[4]),float(t[5]),float(t[6]),float(t[7]))
    T=[]
    for x in IV:
        o=O.get(x['rs'])
        if not o: continue
        if len(x['ea'])>1 or len(x['oa'])>1: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        if (o[0],o[1])==(x['ea'],x['oa']): s=1
        elif (o[0],o[1])==(x['oa'],x['ea']): s=-1
        elif (o[0],o[1])==(comp.get(x['ea']),comp.get(x['oa'])): s=1
        elif (o[0],o[1])==(comp.get(x['oa']),comp.get(x['ea'])): s=-1
        else: continue
        T.append(dict(rs=x['rs'],bx=x['b'],sx=x['se'],nx=x['n'],by=s*o[2],sy=o[3],py=o[5]))
    def line(T,lab):
        r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
        b,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
        ei,eis,es_,ess=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
        print(f"  {lab:22s} k={k} IVW {b:+.3f} (SE {se:.3f}) p={z2p(b/se):.2g} | median {med:+.3f} p={z2p(med/ms):.2g} | Egger int p={z2p(ei/eis):.2g} | Q={Q:.0f}")
        return dict(k=k,b=b,se=se,p=z2p(b/se),med=med,medp=z2p(med/ms),eggp=z2p(ei/eis),Q=Q)
    print('==',e,'matched',len(T),'of',len(IV)); d={'all':line(T,'all')}
    zx=lambda t:(t['bx']/t['sx'])**2; zy=lambda t:(t['by']/t['sy'])**2
    S=[t for t in T if zx(t)/(zx(t)+t['nx'])>zy(t)/(zy(t)+NY[e])]
    d['steiger']=line(S,f'Steiger kept {len(S)}')
    res[e]=d
json.dump(res,open('/tmp/w/egfr_rev.json','w'))
