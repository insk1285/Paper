import sys,os,json,time; sys.path.insert(0,'/tmp/w/ld')
from tbx import Tabix
from concurrent.futures import ThreadPoolExecutor
U="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz"
pos=sorted({(l.split('\t')[0],int(l.split('\t')[1])) for f in sys.argv[2:] for l in open(f)})
code=sys.argv[1]; out=f'/tmp/w/out/{code}.rows'
os.makedirs('/tmp/w/out',exist_ok=True)
done=set()
if os.path.exists(out):
    for l in open(out):
        f=l.split('\t'); done.add((f[0],int(f[1])))
todo=[p for p in pos if p not in done]
T=Tabix(U%code,f'/tmp/w/ld/fg_{code}.tbi')
def one(cp):
    c,p=cp
    try:
        for q,ln in T.rows(c,p,p):
            if q==p: return ln.decode()
    except Exception as e: return None
    return None
t=time.time(); n=0
with open(out,'a') as fh, ThreadPoolExecutor(8) as ex:
    for r in ex.map(one,todo):
        if r: fh.write(r+'\n'); n+=1
print(code,'positions',len(pos),'fetched now',n,'in',round(time.time()-t),'s',flush=True)
