import sys,math,json,csv; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
CONF=['SBP','DBP','BMI','eGFR','HbA1c']
SKIP={'I9_HYPTENS':{'SBP','DBP'},'T2D':{'HbA1c'},'N14_CHRONKIDNEYDIS':{'eGFR'}}
EXPC={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
IV={e:rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv') for e in ['na','k','cl','hco3']}
def build(e,code):
    og=rd_fg(f'/tmp/w/out/{code}.rows'); need=[c for c in CONF if c not in SKIP.get(code,set())]; T=[]
    for k,x in IV[e].items():
        y=og.get(k)
        if not y: continue
        if min(x['eaf'],1-x['eaf'])<0.01: continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
        s=sgn(x,y)
        if s is None: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        row=dict(rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se']); ok=True
        for c in need:
            z=EXPC[c].get(k); s2=sgn(x,z) if z else None
            if s2 is None: ok=False;break
        if ok: T.append(row)
    return T
def fit(T):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); return e,se,Q,k
PAIRS=[('k','I9_HYPTENS'),('k','I9_AF'),('k','N14_CHRONKIDNEYDIS'),('cl','T2D'),('cl','I9_CORATHER'),('cl','I9_ANGINA'),('cl','I9_CHD')]
d={(r['exposure'],r['outcome']):r for r in json.load(open('/tmp/w/ss/atlas216st.json'))}
out=[['exposure','outcome','k','IVW_OR','LOO_min_OR','LOO_max_OR','most_influential_variant','LOO_OR_without_it','all_LOO_p_below_0.05']]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,axs=plt.subplots(2,4,figsize=(11,5.4))
for i,(e,o) in enumerate(PAIRS):
    T=build(e,o); E,SE,Q,k=fit(T)
    a=d[(e,o)]; print(e,o,'k',k,'OR',round(math.exp(E),3),'atlas',round(math.exp(a['ivw']),3),'atlas k',a['k'])
    loo=[]
    for j,t in enumerate(T):
        e2,s2,_,_=fit(T[:j]+T[j+1:]); loo.append((math.exp(e2),t['rs'],z2p(e2/s2)))
    mn=min(loo)[0]; mx=max(loo)[0]; infl=max(loo,key=lambda x:abs(math.log(x[0])-E))
    out.append([e,o,k,round(math.exp(E),3),round(mn,3),round(mx,3),infl[1],round(infl[0],3),all(x[2]<0.05 for x in loo)])
    ax=axs.flat[i]
    for t in T:
        s=1 if t['bx']>0 else -1
        ax.errorbar(s*t['bx'],s*t['by'],yerr=t['sy'],fmt='o',ms=2.2,color='#2a7de1',ecolor='#cfe0f7',lw=.6)
    xs=[0,max(abs(t['bx']) for t in T)]; ax.plot(xs,[E*x for x in xs],color='#f3722c',lw=1.2); ax.axhline(0,color='#bbb',lw=.5)
    ax.set_title({'I9_HYPTENS':'Potassium, hypertension','I9_AF':'Potassium, atrial fibrillation','N14_CHRONKIDNEYDIS':'Potassium, chronic kidney disease','T2D':'Chloride, type 2 diabetes','I9_CORATHER':'Chloride, coronary atherosclerosis','I9_ANGINA':'Chloride, angina pectoris','I9_CHD':'Chloride, major coronary event'}[o],fontsize=7); ax.tick_params(labelsize=6)
axs.flat[7].axis('off')
fig.supxlabel('Effect on serum electrolyte (SD per allele)',fontsize=7); fig.supylabel('Effect on outcome (log odds)',fontsize=7)
fig.tight_layout(); fig.savefig('/tmp/w/fig/figS1_scatter.png',dpi=200)
csv.writer(open('/tmp/w/loo_table.csv','w',newline='')).writerows(out)
# I2_GX and instrument table
rows=[['electrolyte','rsid','effect_allele','other_allele','beta_SD','se','eaf','p','F']]
names={'na':'Sodium','k':'Potassium','cl':'Chloride','hco3':'Bicarbonate'}
for e,iv in IV.items():
    b=[x['b'] for x in iv.values()]; s=[x['se'] for x in iv.values()]
    w=[1/si**2 for si in s]; bw=sum(wi*bi for wi,bi in zip(w,b))/sum(w)
    Qg=sum(wi*(bi-bw)**2 for wi,bi in zip(w,b)); k=len(b)
    print(e,'I2_GX(unadjusted, signed effects)',round(max(0,(Qg-(k-1))/Qg),3))
    # |b| version used for MR orientation
    ba=[abs(x) for x in b]; wa=sum(wi*bi for wi,bi in zip(w,ba))/sum(w)
    Qa=sum(wi*(bi-wa)**2 for wi,bi in zip(w,ba)); print(e,'I2_GX on |beta|',round(max(0,(Qa-(k-1))/Qa),3))
    for (c,p),x in iv.items(): rows.append([names[e],x['rs'],x['ea'],x['oa'],x['b'],x['se'],x['eaf'],x['p'],round((x['b']/x['se'])**2,1)])
csv.writer(open('/tmp/w/supp_instruments.csv','w',newline='')).writerows(rows)
print(len(rows)-1,'instrument rows')
