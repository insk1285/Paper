import math,sys
def clump(rows,win=500000):
    keep=[]
    for r in sorted(rows,key=lambda r:r['p']):
        if all(r['c']!=k['c'] or abs(r['pos']-k['pos'])>win for k in keep): keep.append(r)
    return keep
def load_sig(path,cols):
    out=[]
    for ln in open(path):
        f=ln.rstrip('\n').split('\t')
        try: out.append({k:(float(f[i]) if k in('p','b','se','eaf','n','pos') else f[i]) for k,i in cols.items()})
        except ValueError: pass
    for r in out: r['pos']=int(r['pos'])
    return out
def ivw(B,b,se):
    w=[1/s**2 for s in se]
    num=sum(bi*wi for bi,wi in zip(b,w)); den=sum(w)
    est=num/den; s=math.sqrt(1/den)
    Q=sum(wi*(bi-est)**2 for bi,wi in zip(b,w))
    k=len(b)
    if k>1 and Q>k-1: s*=math.sqrt(Q/(k-1))   # multiplicative random effects
    return est,s,Q,k
def wmedian(b,se,nboot=2000,seed=1):
    import random
    random.seed(seed)
    def med(bs,ws):
        o=sorted(zip(bs,ws)); tot=sum(ws); cum=0
        for x,w in o:
            cum+=w
            if cum>=tot/2: return x
        return o[-1][0]
    w=[1/s**2 for s in se]
    est=med(b,w)
    boot=[]
    for _ in range(nboot):
        bb=[random.gauss(bi,si) for bi,si in zip(b,se)]
        boot.append(med(bb,w))
    m=sum(boot)/len(boot); sd=math.sqrt(sum((x-m)**2 for x in boot)/(len(boot)-1))
    return est,sd
def egger(B,b,se):
    w=[1/s**2 for s in se]
    # orient to positive exposure effect
    bx=[abs(x) for x in B]; by=[y*(1 if x>0 else -1) for x,y in zip(B,b)]
    sw=sum(w); mx=sum(wi*xi for wi,xi in zip(w,bx))/sw; my=sum(wi*yi for wi,yi in zip(w,by))/sw
    sxx=sum(wi*(xi-mx)**2 for wi,xi in zip(w,bx)); sxy=sum(wi*(xi-mx)*(yi-my) for wi,xi,yi in zip(w,bx,by))
    if sxx==0: return None
    sl=sxy/sxx; it=my-sl*mx
    res=[yi-it-sl*xi for xi,yi in zip(bx,by)]
    n=len(b); dof=n-2
    if dof<1: return None
    s2=sum(wi*r*r for wi,r in zip(w,res))/dof
    se_sl=math.sqrt(s2/sxx); se_it=math.sqrt(s2*(1/sw+mx*mx/sxx))
    return sl,se_sl,it,se_it
def z2p(z):
    return math.erfc(abs(z)/math.sqrt(2))
def report(name,B,SE_B,b,se):
    r=[bi/xi for bi,xi in zip(b,B)]
    sr=[si/abs(xi) for si,xi in zip(se,B)]
    e,s,Q,k=ivw(B,r,sr)
    print(f"[{name}] k={k}")
    print(f"  IVW        beta={e:+.4f} se={s:.4f} OR={math.exp(e):.3f} ({math.exp(e-1.96*s):.3f}-{math.exp(e+1.96*s):.3f}) p={z2p(e/s):.3g}  Q={Q:.1f} (df {k-1})")
    m,ms=wmedian(r,sr)
    print(f"  w.median   beta={m:+.4f} se={ms:.4f} OR={math.exp(m):.3f} p={z2p(m/ms):.3g}")
    g=egger(B,b,se)
    if g:
        sl,ses,it,sei=g
        print(f"  MR-Egger   beta={sl:+.4f} se={ses:.4f} OR={math.exp(sl):.3f} p={z2p(sl/ses):.3g} | intercept={it:+.5f} se={sei:.5f} p={z2p(it/sei):.3g}")
    F=[ (x/s)**2 for x,s in zip(B,SE_B)]
    print(f"  F mean={sum(F)/len(F):.0f} min={min(F):.0f}")
    return e,s
