import sys,math,json,os; sys.path.insert(0,'/tmp/w')
from mr import ivw,wmedian,egger,z2p
comp={'A':'T','T':'A','C':'G','G':'C'}
def rd_iv(p):
    d={}
    for ln in open(p):
        f=ln.rstrip('\n').split('\t')
        d[(f[0],int(f[1]))]=dict(ea=f[2],oa=f[3],b=float(f[4]),se=float(f[5]),eaf=float(f[6]),p=float(f[7]),rs=f[8])
    return d
def rd_fg(p):
    d={}
    for ln in open(p):
        f=ln.rstrip('\n').split('\t')
        if len(f)<11: continue
        try: d[(f[0],int(f[1]))]=dict(oa=f[2],ea=f[3],rs=f[4],p=float(f[6]),b=float(f[8]),se=float(f[9]),eaf=float(f[10]))
        except ValueError: pass
    return d
def rd_cat(p):
    d={}; hdr=None
    for ln in open(p):
        if ln[0]=='#': hdr=ln[1:].rstrip('\n').split('\t'); continue
        r=dict(zip(hdr,ln.rstrip('\n').split('\t')))
        try: d[(r['chromosome'],int(r['base_pair_location']))]=dict(ea=r['effect_allele'],oa=r['other_allele'],b=float(r['beta']),se=float(r['standard_error']),p=float(r['p_value']))
        except ValueError: pass
    return d
def sgn(x,y):
    if {x['ea'],x['oa']}=={y['ea'],y['oa']}: return 1 if x['ea']==y['ea'] else -1
    if len(x['ea'])==1 and len(x['oa'])==1 and {comp[x['ea']],comp[x['oa']]}=={y['ea'],y['oa']}: return 1 if comp[x['ea']]==y['ea'] else -1
    return None
def solve(XtX,Xty,p):
    M=[row[:]+[1.0 if j==i else 0.0 for j in range(p)] for i,row in enumerate(XtX)]
    for c in range(p):
        piv=max(range(c,p),key=lambda r:abs(M[r][c])); M[c],M[piv]=M[piv],M[c]
        d=M[c][c]
        if d==0: return None,None
        M[c]=[v/d for v in M[c]]
        for r in range(p):
            if r!=c and M[r][c]:
                f=M[r][c]; M[r]=[a-f*b for a,b in zip(M[r],M[c])]
    inv=[row[p:] for row in M]
    return [sum(inv[a][b]*Xty[b] for b in range(p)) for a in range(p)], inv
def mvmr(rows,exps):
    n=len(rows); p=len(exps)+1
    X=[[r['bx']]+[r['ex'][e][0] for e in exps] for r in rows]
    y=[r['by'] for r in rows]; w=[1/r['sy']**2 for r in rows]
    XtX=[[sum(w[i]*X[i][a]*X[i][b] for i in range(n)) for b in range(p)] for a in range(p)]
    Xty=[sum(w[i]*X[i][a]*y[i] for i in range(n)) for a in range(p)]
    th,inv=solve(XtX,Xty,p)
    if th is None: return None
    res=[y[i]-sum(th[a]*X[i][a] for a in range(p)) for i in range(n)]
    Q=sum(w[i]*res[i]**2 for i in range(n)); dof=max(1,n-p); phi=max(1.0,Q/dof)
    return th[0],math.sqrt(inv[0][0]*phi)
CONF=['SBP','DBP','BMI','eGFR','HbA1c']
# a trait that IS the outcome (or measures it) must not be used as a confounder: that would adjust away the effect itself
SKIP={'I9_HYPTENS':{'SBP','DBP'},'T2D':{'HbA1c'},'N14_CHRONKIDNEYDIS':{'eGFR'},'N14_ACUTERENFAIL':{'eGFR'},'N14_GLOMERULAR':{'eGFR'},'N14_NEPHROTICSYND':{'eGFR'},'N14_RENFAILTOTAL':{'eGFR'},'T1D':{'HbA1c'}}
EXPC={c:rd_cat(f'/tmp/w/mv/{c}.rows') for c in CONF}
IV={e:rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv') for e in ['na','k','cl','hco3']}
NX={'na':421240,'k':421503,'cl':412569,'hco3':412513}
import csv,re
MODE=sys.argv[1]  # 'orig' or 'wave1'
if MODE=='orig':
    OUT=[l.strip() for l in open('/tmp/w/out_list_all.txt') if l.strip()]
    meta={}
    for l in open('/tmp/w/out_meta.tsv'):
        f=l.rstrip('\n').split('\t'); meta[f[0]]=(int(f[1]),f[3],int(f[1])+int(f[2]))
    DEST='/tmp/w/ss/atlas_orig_rerun.json'
else:
    mm={r['phenocode']:r for r in csv.DictReader(open('/tmp/w/man.tsv'),delimiter='\t')}
    OUT=[l.split('\t')[0] for l in open('/home/user/Paper/research/icd/electrolyte_mr/expansion_wave1_endpoints.tsv').read().splitlines()[1:]]
    OUT=[c for c in OUT if os.path.exists(f'/tmp/w/out/{c}.rows.done')]
    meta={c:(int(mm[c]['num_cases']),mm[c]['phenotype'],int(mm[c]['num_cases'])+int(mm[c]['num_controls'])) for c in OUT}
    def _skip(c,name):
        n=(c+' '+name).upper(); S=set()
        if c.startswith('N14_') or re.search('KIDNEY|RENAL|NEPHR|GLOMERUL',n): S.add('eGFR')
        if re.search('HYPERTENS|HYPTENS|PREECLAMP|ECLAMP',n): S|={'SBP','DBP'}
        if re.search('DIABET|T1D|T2D',n): S.add('HbA1c')
        if re.search('OBES',n): S.add('BMI')
        return S
    for c in OUT: SKIP.setdefault(c,_skip(c,mm[c]['phenotype']))
    DEST='/tmp/w/ss/atlas_wave1.json'
res=[]
for code in OUT:
    og=rd_fg(f'/tmp/w/out/{code}.rows')
    if len(og)<300: continue
    CONF_O=[c for c in CONF if c not in SKIP.get(code,set())]
    for e,iv in IV.items():
        T=[]
        for k,x in iv.items():
            y=og.get(k)
            if not y: continue
            if min(x['eaf'],1-x['eaf'])<0.01: continue
            if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
            s=sgn(x,y)
            if s is None: continue
            if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
            row=dict(rs=x['rs'],bx=x['b'],sx=x['se'],by=s*y['b'],sy=y['se'],ex={})
            ok=True
            for c in CONF_O:
                z=EXPC[c].get(k); s2=sgn(x,z) if z else None
                if s2 is None: ok=False; break
                row['ex'][c]=(s2*z['b'],z['se'],z['p'])
            if ok: T.append(row)
        if len(T)<10: res.append(dict(outcome=code,exposure=e,k=len(T),note='too few')); continue
        r=[t['by']/t['bx'] for t in T]; sr=[t['sy']/abs(t['bx']) for t in T]
        est,se,Q,kk=ivw([t['bx'] for t in T],r,sr)
        med,mse=wmedian(r,sr)
        g=egger([t['bx'] for t in T],[t['by'] for t in T],[t['sy'] for t in T])
        clean=[t for t in T if all(t['ex'][c][2]>=5e-8 for c in CONF_O)]
        if len(clean)>=10:
            rc=[t['by']/t['bx'] for t in clean]; src=[t['sy']/abs(t['bx']) for t in clean]
            ec,sc,_,kc=ivw([t['bx'] for t in clean],rc,src)
        else: ec=sc=None; kc=len(clean)
        nx=NX[e]; ny=meta[code][2]
        keep=[];dropped=[]
        for t in T:
            rx=(t['bx']/t['sx'])**2/((t['bx']/t['sx'])**2+nx-2)
            ry=(t['by']/t['sy'])**2/((t['by']/t['sy'])**2+ny-2)
            (keep if rx>ry else dropped).append(t)
        if len(keep)>=10:
            rs_=[t['by']/t['bx'] for t in keep]; ss_=[t['sy']/abs(t['bx']) for t in keep]
            es_,ses_,Qs_,ks_=ivw([t['bx'] for t in keep],rs_,ss_)
            ms_,mss_=wmedian(rs_,ss_)
        else: es_=ses_=Qs_=ms_=mss_=None; ks_=len(keep)
        stclean=[t for t in keep if all(t['ex'][c][2]>=5e-8 for c in CONF_O)]
        if len(stclean)>=10:
            r2_=[t['by']/t['bx'] for t in stclean]; s2_=[t['sy']/abs(t['bx']) for t in stclean]
            e2_,se2_,_,k2_=ivw([t['bx'] for t in stclean],r2_,s2_)
        else: e2_=se2_=None; k2_=len(stclean)
        mv=mvmr(T,CONF_O)
        mvs=mvmr(keep,CONF_O) if len(keep)>=10 else None
        res.append(dict(outcome=code,conf=','.join(CONF_O),cases=meta[code][0],label=meta[code][1],exposure=e,k=kk,
            ivw=est,ivw_se=se,ivw_p=z2p(est/se),Q=Q,
            med=med,med_p=z2p(med/mse),
            egger_int_p=(z2p(g[2]/g[3]) if g else None),
            clean_k=kc,clean=ec,clean_p=(z2p(ec/sc) if ec is not None else None),
            egger_slope_p=(z2p(g[0]/g[1]) if g else None),
            mvmr=(mv[0] if mv else None),mvmr_p=(z2p(mv[0]/mv[1]) if mv else None),
            steiger_drop=len(dropped),steiger_dropped_rs=[t['rs'] for t in dropped][:10],
            st_k=ks_,st=es_,st_p=(z2p(es_/ses_) if es_ is not None else None),st_Q=Qs_,
            st_med=ms_,st_med_p=(z2p(ms_/mss_) if ms_ is not None else None),
            st_clean_k=k2_,st_clean=e2_,st_clean_p=(z2p(e2_/se2_) if e2_ is not None else None),
            st_mvmr=(mvs[0] if mvs else None),st_mvmr_p=(z2p(mvs[0]/mvs[1]) if mvs else None)))
json.dump(res,open(DEST,'w'),indent=1)
print('rows',len(res))
