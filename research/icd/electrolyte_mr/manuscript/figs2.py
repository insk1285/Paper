import json,math,re,sys; sys.path.insert(0,'/tmp/w')
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
BLUE='#257de0'; ORANGE='#f47230'; AQUA='#00b894'; TXT='#191919'; TXT2='#666666'; GRID='#e4e4e4'
plt.rcParams.update({'font.size':8,'axes.edgecolor':'#9c9c9c','axes.labelcolor':TXT,
 'xtick.color':TXT2,'ytick.color':TXT2,'text.color':TXT,'axes.linewidth':0.6,
 'xtick.major.width':0.6,'ytick.major.width':0.6,'savefig.dpi':300,
 'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})

# ---------------- Figure 3: chloride-coronary forest ----------------
C=json.load(open('/tmp/w/ss/chd.json'))
NAMES={'I9_CHD':'Coronary heart disease','I9_MI_STRICT':'Myocardial infarction','I9_ANGINA':'Angina pectoris',
 'I9_UAP':'Unstable angina','I9_CORATHER':'Coronary atherosclerosis','I9_REVASC':'Revascularisation',
 'I9_ATHSCLE':'Atherosclerosis'}
rep=open('/tmp/w/ss/chd_rep.txt').read()
def grab(lbl):
    m=re.search(re.escape(lbl)+r'\s+k=\s*(\d+) IVW OR ([\d.]+) \(([\d.]+)-([\d.]+)\)',rep)
    return (float(m.group(2)),float(m.group(3)),float(m.group(4)),int(m.group(1)))
rows=[]
for code in ['I9_CHD','I9_MI_STRICT','I9_ANGINA','I9_UAP','I9_CORATHER','I9_REVASC','I9_ATHSCLE']:
    a=C[code]['all']; rows.append((NAMES[code],a['or_'],a['lo'],a['hi'],a['k'],0))
rows.append((None,None,None,None,None,None))
for lbl,disp in [('all instruments','All instruments'),('drop lipid loci','Lipid loci removed'),
                 ('drop all confounder loci','All confounder loci removed')]:
    o,l,h,k=grab(lbl); rows.append((disp,o,l,h,k,1))
fig,ax=plt.subplots(figsize=(5.0,3.5))
y=0; yt=[]; yl=[]
for nm,o,lo,hi,k,grp in rows[::-1]:
    if nm is None: y+=0.6; continue
    c=BLUE if grp==0 else ORANGE
    ax.plot([lo,hi],[y,y],color=c,lw=1.6,solid_capstyle='round')
    ax.plot([o],[y],'o',ms=5,color=c,mec='white',mew=0.8,zorder=3)
    ax.text(1.46,y,f'{o:.2f} ({lo:.2f}-{hi:.2f})',fontsize=6.5,va='center',color=TXT2)
    yt.append(y); yl.append(f'{nm}  (k={k})'); y+=1
ax.axvline(1,color='#9c9c9c',lw=0.7,zorder=0)
ax.set_yticks(yt); ax.set_yticklabels(yl,fontsize=7)
ax.set_xscale('log'); ax.set_xlim(0.66,1.42)
ax.set_xticks([0.7,0.8,0.9,1.0,1.1,1.2]); ax.set_xticklabels(['0.7','0.8','0.9','1.0','1.1','1.2'])
ax.set_xlabel('Odds ratio per 1 SD higher serum chloride (95% CI)')
ax.set_ylim(-0.8,y-0.2)
from matplotlib.lines import Line2D
ax.axhline(2.8,color=GRID,lw=0.8)
ax.legend(handles=[Line2D([0],[0],color=BLUE,lw=1.6,marker='o',ms=4,mec='white',label='FinnGen R12 (17,428-56,650 cases)'),
                   Line2D([0],[0],color=ORANGE,lw=1.6,marker='o',ms=4,mec='white',label='Aragam 2022 (181,522 cases)')],
          frameon=False,fontsize=6.5,loc='lower left',bbox_to_anchor=(-0.42,1.0),handlelength=1.6,ncol=2,columnspacing=1.4)
ax.set_title('Chloride and coronary disease: one biobank vs an independent cohort',fontsize=8.5,loc='left',x=-0.42,pad=20)
ax.grid(axis='x',color=GRID,lw=0.4); ax.set_axisbelow(True)
for s in ['left']: ax.spines[s].set_visible(False)
ax.tick_params(axis='y',length=0)
fig.tight_layout(); fig.savefig('/tmp/w/fig/fig3_coronary.png',bbox_inches='tight'); plt.close(fig)

# ---------------- Figure 4: per-instrument, chloride -> T2D ----------------
exec(open('/tmp/w/atlas2.py').read().split('CONF=[')[0])
from mr import ivw,z2p
iv=rd_iv('/tmp/w/ss/cl_iv_ld.tsv')
rep2={}
for ln in open('/tmp/w/rep/T2D_XUE.rows'):
    if ln[0]=='#': continue
    f=ln.rstrip('\n').split('\t')
    try:
        if f[6]=='NA': continue
        rep2[f[1]]=dict(ea=f[5],oa=f[4],b=float(f[6]),se=float(f[19]),p=float(f[20]))
    except (ValueError,IndexError): pass
fg=rd_fg('/tmp/w/out/T2D.rows')
LAB={'rs35198068':'TCF7L2','rs7756992':'CDKAL1','rs10811661':'CDKN2A/B','rs76895963':'CCND2','rs17030855':'THADA',
     'rs2067819':'rs2067819','rs3829109':'rs3829109'}
OFF={'CDKN2A/B':(7,-9),'CDKAL1':(7,3),'rs2067819':(7,-2),'rs3829109':(7,-2)}
def build(src,bykey):
    T=[]
    for k,x in iv.items():
        y=src.get(k) if bykey else src.get(x['rs'])
        if not y: continue
        if min(x['eaf'],1-x['eaf'])<0.01: continue
        if max(len(x['ea']),len(x['oa']),len(y['ea']),len(y['oa']))>1: continue
        s2=sgn(x,y)
        if s2 is None: continue
        if {x['ea'],x['oa']} in ({'A','T'},{'C','G'}) and 0.4<x['eaf']<0.6: continue
        bx,by=x['b'],s2*y['b']
        if bx<0: bx,by=-bx,-by
        T.append(dict(rs=x['rs'],bx=bx,sx=x['se'],by=by,sy=y['se']))
    return T
def slope(S):
    r=[t['by']/t['bx'] for t in S]; sr=[t['sy']/abs(t['bx']) for t in S]
    e,se,Q,k=ivw([t['bx'] for t in S],r,sr); return e,Q
nx=412569
fig,axs=plt.subplots(1,2,figsize=(6.6,3.3),sharey=True,gridspec_kw={'wspace':0.07})
for ax,(ttl,T,ny) in zip(axs,[('FinnGen R12  (82,878 cases)',build(fg,True),82878+403489),
                              ('Xue 2018  (62,892 cases)',build(rep2,False),62892+596424)]):
    keep=[t for t in T if (t['bx']/t['sx'])**2/((t['bx']/t['sx'])**2+nx-2) > (t['by']/t['sy'])**2/((t['by']/t['sy'])**2+ny-2)]
    flag={t['rs'] for t in T}-{t['rs'] for t in keep}
    e_all,Q_all=slope(T); e_st,Q_st=slope(keep)
    for t in T:
        hi=t['rs'] in flag
        ax.errorbar(t['bx'],t['by'],yerr=1.96*t['sy'],fmt='o',ms=5.0 if hi else 3.2,
            color=ORANGE if hi else '#9dc8f7',ecolor=('#f8c9ab' if hi else '#dbe9fb'),elinewidth=0.6,
            mec='white',mew=0.5,zorder=3 if hi else 2,capsize=0)
    xs=np.array([0,0.075])
    ax.plot(xs,e_all*xs,color='#9c9c9c',lw=1.3,ls=(0,(5,3)),zorder=1,label=f'all: OR {math.exp(e_all):.2f}, Q={Q_all:.0f}')
    ax.plot(xs,e_st*xs,color=BLUE,lw=1.6,zorder=1,label=f'Steiger-filtered: OR {math.exp(e_st):.2f}, Q={Q_st:.0f}')
    for t in T:
        if t['rs'] in LAB and t['rs'] in flag:
            g=LAB[t['rs']]
            if t['bx']>0.075: continue
            ax.annotate(g,(t['bx'],t['by']),textcoords='offset points',xytext=OFF.get(g,(7,-2)),
                        fontsize=6.5,color='#b6500f')
    ax.axhline(0,color='#c9c9c9',lw=0.6,zorder=0)
    ax.set_xlim(0,0.075); ax.set_ylim(-0.36,0.09)
    ax.set_xlabel('Effect on serum chloride (SD per allele)')
    ax.set_title(ttl,fontsize=7.5,loc='left',pad=4,color=TXT2)
    off=[t for t in T if t['rs'] in flag and t['bx']>0.075]
    if off: ax.text(0.003,-0.295,'CCND2 lies beyond the plotted\nrange (chloride effect 0.126)',fontsize=5.8,color=TXT2,va='bottom')
    ax.legend(frameon=False,fontsize=6.3,loc='lower right',handlelength=1.8,borderpad=0.1)
    ax.grid(color=GRID,lw=0.4); ax.set_axisbelow(True)
axs[0].set_ylabel('Effect on type 2 diabetes (log odds)')
fig.suptitle('Steiger filtering removes the strongest diabetes loci and roughly halves the effect; a weaker signal remains',fontsize=8.8,x=0.005,ha='left',y=1.06)
fig.text(0.005,1.0,'Orange: instruments that explain more variance in diabetes than in chloride (Steiger)',fontsize=6.2,color=TXT2,ha='left')
fig.savefig('/tmp/w/fig/fig4_t2d.png',bbox_inches='tight'); plt.close(fig)

# ---------------- Figure 5: transferability ----------------
E=json.load(open('/tmp/w/ss/eas_freq.json'))
NM={'na':'Sodium','k':'Potassium','cl':'Chloride','hco3':'Bicarbonate'}
fig,axs=plt.subplots(1,2,figsize=(6.2,2.9),gridspec_kw={'wspace':0.42})
ex=['na','k','cl','hco3']; xp=np.arange(4)
mono=[];rare=[];lost=[]
for e in ex:
    S=[r for r in E if r['exposure']==e]
    maf=lambda f:min(f,1-f)
    mono.append(100*sum(1 for r in S if maf(r['eaf_eas_1kg'])==0)/len(S))
    rare.append(100*sum(1 for r in S if 0<maf(r['eaf_eas_1kg'])<0.01)/len(S))
    v=lambda r,f:2*f*(1-f)*r['beta']**2
    lost.append(100*sum(v(r,r['eaf_eur_1kg']) for r in S if maf(r['eaf_eas_1kg'])<0.01)/sum(v(r,r['eaf_eur_1kg']) for r in S))
ax=axs[0]
ax.bar(xp,mono,width=0.56,color=BLUE,label='absent (monomorphic)')
ax.bar(xp,rare,width=0.56,bottom=mono,color='#9dc8f7',label='present but MAF < 1%',linewidth=1.4,edgecolor='white')
for i,(m,r) in enumerate(zip(mono,rare)): ax.text(i,m+r+0.6,f'{m+r:.0f}%',ha='center',fontsize=7,color=TXT)
ax.set_xticks(xp); ax.set_xticklabels([NM[e] for e in ex],fontsize=7,rotation=20,ha='right')
ax.set_ylabel('Instruments (%)'); ax.set_ylim(0,34)
ax.set_title('Instruments unusable in East Asians',fontsize=8,loc='left',pad=10)
ax.legend(frameon=False,fontsize=6.5,loc='upper right',handlelength=1.1,borderpad=0)
ax.grid(axis='y',color=GRID,lw=0.4); ax.set_axisbelow(True)
ax=axs[1]
ax.bar(xp,lost,width=0.56,color=ORANGE)
for i,l in enumerate(lost): ax.text(i,l+0.6,f'{l:.0f}%',ha='center',fontsize=7,color=TXT)
ax.set_xticks(xp); ax.set_xticklabels([NM[e] for e in ex],fontsize=7,rotation=20,ha='right')
ax.set_ylabel('Instrument variance (%)'); ax.set_ylim(0,34)
ax.set_title('Instrument variance carried by those variants',fontsize=8,loc='left',pad=10)
ax.grid(axis='y',color=GRID,lw=0.4); ax.set_axisbelow(True)
fig.savefig('/tmp/w/fig/fig5_transfer.png',bbox_inches='tight'); plt.close(fig)
print('fig3,4,5 done; flagged',len(flag))
