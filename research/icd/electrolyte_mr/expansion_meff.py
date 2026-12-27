import json,glob,os,math,numpy as np
R=json.load(open('/tmp/w/ss/atlas_wave1.json'))+json.load(open('/tmp/w/ss/atlas216st.json'))
codes=sorted({r['outcome'] for r in R if r.get('ivw') is not None})
pos=sorted({(l.split('\t')[0],int(l.split('\t')[1])) for l in open('/tmp/w/all_pos_tab.txt')}); ix={p:i for i,p in enumerate(pos)}
Z=np.full((len(codes),len(pos)),np.nan)
for a,c in enumerate(codes):
    for ln in open(f'/tmp/w/out/{c}.rows'):
        f=ln.split('\t')
        try: Z[a,ix[(f[0],int(f[1]))]]=float(f[8])/float(f[9])
        except Exception: pass
m=np.nanmean(Z,axis=0); Z=np.where(np.isnan(Z),0,Z)   # missing z -> 0 (no information)
C=np.corrcoef(Z); C=np.nan_to_num(C)
ev=np.clip(np.linalg.eigvalsh(C),0,None)
liji=float(sum((1 if e>=1 else 0)+(e-math.floor(e)) for e in ev))
# clusters: connected components at |r|>=0.5
n=len(codes); par=list(range(n))
def f(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
for i in range(n):
    for j in range(i+1,n):
        if abs(C[i,j])>=0.5: par[f(i)]=f(j)
cl={}
for i in range(n): cl.setdefault(f(i),[]).append(codes[i])
out=dict(endpoints=n,M_eff_LiJi=liji,clusters=len(cl),thr_strict=0.05/(n*4),thr_meff=0.05/(liji*4),thr_cluster=0.05/(len(cl)*4),cluster_of={c:k for k,v in enumerate(cl.values()) for c in v})
json.dump(out,open('/tmp/w/ss/expansion_meff.json','w'))
print({k:v for k,v in out.items() if k!='cluster_of'})
