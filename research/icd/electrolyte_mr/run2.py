import sys,json; sys.path.insert(0,'/tmp/w')
from mr import *
comp={'A':'T','T':'A','C':'G','G':'C'}
def rd(p,cols):
    d={}
    for ln in open(p):
        f=ln.rstrip('\n').split('\t'); d[(f[0],int(f[1]))]={k:(f[i] if k in('ea','oa','rs') else float(f[i])) for k,i in cols.items()}
    return d
EX={'ea':2,'oa':3,'b':4,'se':5,'eaf':6,'p':7,'rs':8}
FG={'oa':2,'ea':3,'rs':4,'p':5,'b':6,'se':7,'eaf':8}
def harmon(iv,out,maf=0.01,excl=None):
    B=[];SB=[];b=[];se=[];n=dict(miss=0,indel=0,mm=0,maf=0,pal=0,excl=0);keys=[]
    for k,x in iv.items():
        y=out.get(k)
        if not y: n['miss']+=1; continue
        if excl and any(k[0]==c and abs(k[1]-p)<=2.5e5 for c,p in excl): n['excl']+=1; continue
        if min(x['eaf'],1-x['eaf'])<maf: n['maf']+=1; continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: n['indel']+=1; continue
        if {x['ea'],x['oa']}=={y['ea'],y['oa']}: s=1 if x['ea']==y['ea'] else -1
        elif {comp[x['ea']],comp[x['oa']]}=={y['ea'],y['oa']}: s=1 if comp[x['ea']]==y['ea'] else -1
        else: n['mm']+=1; continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: n['pal']+=1; continue
        B.append(x['b']); SB.append(x['se']); b.append(s*y['b']); se.append(y['se']); keys.append((k,x.get('rs')))
    return B,SB,b,se,n,keys
