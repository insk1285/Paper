"""Resumable fetch of FinnGen R12 rows at the electrolyte instrument positions.
usage: python3 expansion_fetch.py endpoints.tsv positions.tsv [threads] [max_endpoints]
Output: /tmp/w/out/<code>.rows (same format as fetch_out.py); safe to stop and restart."""
import sys,os,time
sys.path.insert(0,'/tmp/w/ld')
from tbx import Tabix
from concurrent.futures import ThreadPoolExecutor
U="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz"
ep=[l.split('\t')[0] for l in open(sys.argv[1]).read().splitlines()[1:]]
pos=sorted({(l.split('\t')[0],int(l.split('\t')[1])) for l in open(sys.argv[2])})
nt=int(sys.argv[3]) if len(sys.argv)>3 else 32; mx=int(sys.argv[4]) if len(sys.argv)>4 else 10**9
os.makedirs('/tmp/w/out',exist_ok=True); n_ep=0
for code in ep:
    out=f'/tmp/w/out/{code}.rows'
    if os.path.exists(out+'.done'): continue
    if n_ep>=mx: break
    t=time.time()
    try: T=Tabix(U%code,f'/tmp/w/ld/fg_{code}.tbi')
    except Exception as e: print(code,'tbi fail',e,flush=True); continue
    def one(cp):
        c,p=cp
        try:
            for q,ln in T.rows(c,p,p):
                if q==p: return ln.decode()
        except Exception: return 'ERR'
    got=0;err=0
    with open(out,'w') as fh, ThreadPoolExecutor(nt) as ex:
        for r in ex.map(one,pos):
            if r=='ERR': err+=1
            elif r: fh.write(r+'\n'); got+=1
    if err==0: open(out+'.done','w').close()
    n_ep+=1; print(code,got,'rows',err,'err',round(time.time()-t),'s',flush=True)
