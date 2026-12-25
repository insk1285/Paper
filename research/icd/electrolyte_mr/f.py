import json,math,re
from statistics import NormalDist,median
R=json.load(open('assoc.json'))
def z2(m,e):
    # chi2 from two-sided p using log10 (asymptotic newton)
    L=(math.log(m)+e*math.log(10)); 
    z=math.sqrt(max(-2*L-math.log(-2*L*math.pi/1),1))
    for _ in range(60):
        g=math.log(2)-z*z/2-math.log(z*math.sqrt(2*math.pi))+math.log1p(-1/z**2+3/z**4)-L
        z+=g/(z+1/z)
    return z*z
def parse(k):
    o=[]
    for a in R[k][1]:
        if not a['locations'] : continue
        m=re.match(r'(\w+):(\d+)',a['locations'][0])
        if not m or a['pvalue_mantissa'] is None: continue
        b=re.match(r'([\d.]+)',a.get('beta') or ''); 
        try:q=float(a['risk_frequency'])
        except: q=None
        o.append(dict(c=m[1],p=int(m[2]),e=a['pvalue_exponent'],m=a['pvalue_mantissa'],F=z2(a['pvalue_mantissa'],a['pvalue_exponent']) if a['pvalue_exponent']>-5000 else None,b=float(b[1]) if b else None,q=q,g=','.join(a['mapped_genes'] or []),rs=(a['snp_allele'] or [{}])[0].get('rs_id')))
    return o
def clump(o):
    keep=[]
    for x in sorted(o,key=lambda x:-x['F']):
        if x['e']<=-8 and x['F']>29.7 and all(x['c']!=y['c'] or abs(x['p']-y['p'])>5e5 for y in keep): keep.append(x)
    return keep
C={k:clump(parse(k)) for k in R}
near=lambda x,S,w=2.5e5:any(x['c']==y['c'] and abs(x['p']-y['p'])<=w for y in S)
eg=C['eGFR_trans']+C['eGFR_all']
cov=0
for c in {y['c'] for y in eg}:
    iv=sorted((y['p']-2.5e5,y['p']+2.5e5) for y in eg if y['c']==c); s,e=iv[0]
    for a,b in iv[1:]:
        if a<=e:e=max(e,b)
        else: cov+=e-s;s,e=a,b
    cov+=e-s
print('eGFR loci',len(C['eGFR_trans']),'genome share within 250kb',round(cov/2.9e9,3))
P=['Na_EUR','K_EUR','Cl_EUR','HCO3_EUR','Na_BBJ','K_BBJ','Cl_BBJ']
N=dict(Na_EUR=421240,K_EUR=421503,Cl_EUR=412569,HCO3_EUR=412513,Na_BBJ=127304,K_BBJ=132938,Cl_BBJ=126402)
def mde(R2,cases,n):
    k=cases/n; return math.exp(2.8/math.sqrt(n*k*(1-k)*R2))
for k in P:
    S=C[k]; clean=[x for x in S if not near(x,eg)]
    r2=lambda T:sum(x['F']/(N[k]+x['F']) for x in T)
    Fs=[x['F'] for x in S]
    print(k,'listed',len(R[k][1]),'loci',len(S),'F min/med/max',round(min(Fs)),round(median(Fs)),round(max(Fs)),'R2 %.2f%%'%(100*r2(S)),'| nonGFR loci',len(clean),'R2 %.2f%%'%(100*r2(clean)),'| OR80 all 10k/30k cases of 500k',round(mde(r2(S),1e4,5e5),2),round(mde(r2(S),3e4,5e5),2),'clean',round(mde(r2(clean),1e4,5e5),2),round(mde(r2(clean),3e4,5e5),2))
    print('   top',[(x['g'],round(x['F'])) for x in S[:9]])
for a in P[:4]: print(a,{b:sum(near(x,C[b]) for x in C[a]) for b in P[:4] if b!=a})
for e in ['Na','K','Cl']: print(e,'BBJ loci replicated position in EUR',sum(near(x,C[e+'_EUR'],5e5) for x in C[e+'_BBJ']),'/',len(C[e+'_BBJ']))
