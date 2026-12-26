import sys,math; sys.path.insert(0,'/tmp/w')
from mr import ivw,wmedian,egger,z2p
comp={'A':'T','T':'A','C':'G','G':'C'}
X=[]
for ln in open('med/T2DIV_XUE.rows'):
    f=ln.rstrip('\n').split('\t')
    try: X.append(dict(chr=f[2],pos=int(f[3]),oa=f[4],ea=f[5],b=float(f[6]),eaf=float(f[10]),se=float(f[19]),p=float(f[20]),rs=f[1]))
    except ValueError: pass
C={}
for ln in open('med/CL_AT_T2D.rows'):
    f=ln.rstrip('\n').split('\t')
    try: C[(f[0],int(f[1]))]=dict(ea=f[2],oa=f[3],b=float(f[4]),se=float(f[5]),eaf=float(f[6]),p=float(f[7]))
    except ValueError: pass
def harm(x,y):
    if {x['ea'],x['oa']}=={y['ea'],y['oa']}: return 1 if x['ea']==y['ea'] else -1
    if len(x['ea'])==1 and len(x['oa'])==1 and {comp[x['ea']],comp[x['oa']]}=={y['ea'],y['oa']}: return 1 if comp[x['ea']]==y['ea'] else -1
X=[x for x in X if x['p']<5e-8 and 0.01<=x['eaf']<=0.99]
X.sort(key=lambda x:x['p']); keep=[]
for x in X:
    if all(not(k['chr']==x['chr'] and abs(k['pos']-x['pos'])<500000) for k in keep): keep.append(x)
T=[]; drop_pal=0; miss=0
for x in keep:
    y=C.get((x['chr'],x['pos']))
    if not y: miss+=1; continue
    s=harm(x,y)
    if s is None: miss+=1; continue
    if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: drop_pal+=1; continue
    T.append(dict(rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],zx=x['b']/x['se'],zy=y['b']/y['se']))
print('instruments p<5e-8 clumped',len(keep),'| missing in chloride',miss,'| palindromic dropped',drop_pal,'| used',len(T))
NX=227000; NY=412569
def run(T,label):
    r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
    e,se,Q,k=ivw([t['bx'] for t in T],r,sr); med,ms=wmedian(r,sr)
    ei,eis,es_,ess=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
    print(f"{label:22s} k={k} IVW {e:+.4f} SD per log-odds T2D (SE {se:.4f}) p={z2p(e/se):.2g} | median {med:+.4f} p={z2p(med/ms):.2g} | Egger int p={z2p(ei/eis):.2g} | Q={Q:.0f}")
    return e,se
run(T,'all')
S=[t for t in T if t['zx']**2/(t['zx']**2+NX) > t['zy']**2/(t['zy']**2+NY)]
print('Steiger (T2D->chloride direction) kept',len(S),'of',len(T))
run(S,'Steiger-filtered')
F=[t for t in T if t['zx']**2>=1]
print('mean F approx', sum(t['zx']**2 for t in T)/len(T))
