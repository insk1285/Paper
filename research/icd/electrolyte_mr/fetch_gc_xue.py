import sys,os,time; sys.path.insert(0,'/tmp/w/ld')
from tbx import Tabix
from concurrent.futures import ThreadPoolExecutor
name,acc,posf=sys.argv[1],sys.argv[2],sys.argv[3]
lo=(int(acc[4:])-1)//1000*1000+1; hi=lo+999
U=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{hi:08d}/{acc}/harmonised/30054458-GCST006867-EFO_0001360.h.tsv.gz'
pos=sorted({(l.split('\t')[0],int(l.split('\t')[1])) for l in open(posf)})
out=f'/tmp/w/med/{name}.rows'
done=set()
if os.path.exists(out):
    for l in open(out):
        f=l.split('\t'); done.add((f[0],int(f[1])))
todo=[p for p in pos if p not in done]
T=Tabix(U,f'/tmp/w/ld/gc_{name}.tbi')
def one(cp):
    c,p=cp
    try:
        for q,ln in T.rows(c,p,p):
            if q==p: return ln.decode()
    except Exception: return None
t=time.time(); n=0
with open(out,'a') as fh, ThreadPoolExecutor(8) as ex:
    for r in ex.map(one,todo):
        if r: fh.write(r+'\n'); n+=1
print(name,acc,'pos',len(pos),'fetched',n,'in',round(time.time()-t),'s',flush=True)
