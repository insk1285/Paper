import json,math,csv,sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
BLUE='#257de0'; ORANGE='#f47230'; AQUA='#00b894'; RED='#ec4647'; GRAY='#efefef'
TXT='#191919'; TXT2='#666666'; GRID='#e4e4e4'
plt.rcParams.update({'font.size':8,'axes.edgecolor':'#9c9c9c','axes.labelcolor':TXT,
 'xtick.color':TXT2,'ytick.color':TXT2,'text.color':TXT,'axes.linewidth':0.6,
 'xtick.major.width':0.6,'ytick.major.width':0.6,'figure.dpi':200,'savefig.dpi':300,
 'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
NM={'na':'Sodium','k':'Potassium','cl':'Chloride','hco3':'Bicarbonate'}
R=[r for r in json.load(open('/tmp/w/ss/atlas216st.json')) if r.get('ivw') is not None]

# ---------------- Figure 1: publication gap ----------------
rows=list(csv.DictReader(open('/mnt/project-files/icd/gap_beyond_albumin_scan.csv')))
ELEC={'sodium','potassium','chloride','bicarbonate'}
fig,ax=plt.subplots(figsize=(4.6,3.6))
def jit(n,s=0.07): return np.array(n,float)+np.random.default_rng(0).normal(0,s,len(n))
oth=[(int(r['observational_papers']),int(r['mr_papers'])) for r in rows if r['exposure'] not in ELEC]
ele=[(int(r['observational_papers']),int(r['mr_papers']),r['exposure']) for r in rows if r['exposure'] in ELEC]
ax.scatter([o+1 for o,_ in oth],jit([m+1 for _,m in oth]),s=5,c='#bdbdbd',lw=0,label='other 36 biomarkers')
ax.scatter([o+1 for o,_,_ in ele],jit([m+1 for _,m,_ in ele]),s=9,c=BLUE,lw=0,label='four serum electrolytes')
x=np.logspace(0,4,50)
for ratio,lab in [(0.1,'1 MR per 10'),(0.01,'1 per 100'),(0.001,'1 per 1,000')]:
    ax.plot(x,ratio*x+1,color='#b4b4b4',lw=0.6,ls=(0,(4,3)),zorder=0)
    xl=min(1.0e4,(250-1)/ratio); yl=ratio*xl+1
    ax.text(xl*0.92,yl,lab,fontsize=6,color=TXT2,ha='right',va='bottom',clip_on=False)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlim(1,1.2e4); ax.set_ylim(0.9,2.6e2)
ax.set_xlabel('Observational publications (+1)'); ax.set_ylabel('MR publications (+1)')
ax.set_title('Biomarker-disease pairs: evidence asymmetry',fontsize=9,loc='left',pad=8)
ax.text(0.015,0.97,'2,720 pairs, Europe PMC',transform=ax.transAxes,fontsize=6.5,color=TXT2,va='top')
ax.legend(frameon=False,fontsize=6.5,loc='upper left',bbox_to_anchor=(0.012,0.93),handletextpad=0.3,markerscale=1.6,borderpad=0)
ax.grid(axis='both',color=GRID,lw=0.4,zorder=0); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig('/tmp/w/fig/fig1_gap.png',bbox_inches='tight'); plt.close(fig)

# ---------------- Figure 2: atlas heatmap ----------------
outs=sorted({r['outcome'] for r in R},key=lambda o:-max(x['cases'] for x in R if x['outcome']==o))
lab={r['outcome']:r['label'] for r in R}
EX=['na','k','cl','hco3']
M=np.full((len(outs),4),np.nan); P=np.full((len(outs),4),np.nan)
for r in R:
    M[outs.index(r['outcome']),EX.index(r['exposure'])]=r['ivw']
    P[outs.index(r['outcome']),EX.index(r['exposure'])]=r['ivw_p']
cmap=LinearSegmentedColormap.from_list('bg_r',['#0f4a96',BLUE,'#b6d5f8',GRAY,'#f8b4b4',RED,'#9e1f20'])
v=0.45
fig,ax=plt.subplots(figsize=(3.5,10.4))
im=ax.imshow(M,cmap=cmap,norm=TwoSlopeNorm(vmin=-v,vcenter=0,vmax=v),aspect='auto')
bon=0.05/len(R)
for i in range(len(outs)):
    for j in range(4):
        if np.isnan(P[i,j]): continue
        if P[i,j]<bon: ax.text(j,i,'**',ha='center',va='center',fontsize=7,color=TXT,fontweight='bold')
        elif P[i,j]<0.05: ax.text(j,i,'*',ha='center',va='center',fontsize=7,color=TXT)
ax.set_xticks(range(4)); ax.set_xticklabels([NM[e] for e in EX],rotation=45,ha='left',fontsize=7)
ax.xaxis.set_ticks_position('top')
ax.set_yticks(range(len(outs)))
TIDY={'Type 2 diabetes, definitions combined':'Type 2 diabetes','Type 1 diabetes, definitions combined':'Type 1 diabetes',
 'Nontraumatic intracranial haemmorrhage':'Intracranial haemorrhage','Major coronary heart disease event':'Coronary heart disease',
 'Atherosclerosis, excluding cerebral, coronary and PAD':'Atherosclerosis, other',
 'Hypothyroidism, strict autoimmune':'Autoimmune hypothyroidism','Heart failure, strict':'Heart failure',
 'Stroke, excluding SAH':'Stroke','Myocardial infarction, strict':'Myocardial infarction',
 'Calculus of kidney and ureter':'Kidney and ureter stones','DVT of lower extremities':'Deep vein thrombosis',
 'All pneumoniae':'Pneumonia','Other anxiety disorders':'Anxiety disorders','Diseases of liver':'Liver disease',
 'Abdominal aortic aneurysm (AAA)':'Abdominal aortic aneurysm','Delirium, not induced by alcohol and other psychoactive substances':'Delirium',
 'Cirrhosis, broad definition used in the article Jamialahmadi O, et al. 2020':'Cirrhosis (broad)',
 'Coronary revascularization (ANGIO or NOMESCO)':'Coronary revascularisation',
 'Autoimmune diseases':'Autoimmune disease (any)','Gastro-oesophageal reflux disease':'Gastro-oesophageal reflux'}
def nice(o):
    t=TIDY.get(lab[o],lab[o])
    return (t if len(t)<=32 else t[:31].rstrip()+'\u2026')
ax.set_yticklabels([f"{nice(o)} ({max(x['cases'] for x in R if x['outcome']==o):,})" for o in outs],fontsize=6)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks(np.arange(-.5,4,1),minor=True); ax.set_yticks(np.arange(-.5,len(outs),1),minor=True)
ax.grid(which='minor',color='white',lw=1.2); ax.tick_params(which='minor',length=0)
cb=fig.colorbar(im,ax=ax,fraction=0.035,pad=0.02,ticks=[-0.405,-0.22,0,0.22,0.405])
cb.ax.set_yticklabels(['0.67','0.80','1.00','1.25','1.50'],fontsize=6)
cb.set_label('Odds ratio per 1 SD',fontsize=6.5); cb.outline.set_visible(False)
ax.set_title('Serum electrolytes vs 54 diseases\n216 two-sample MR estimates (IVW)\n* p<0.05   ** p<2.3x10$^{-4}$',
             fontsize=8,loc='left',pad=26)
fig.savefig('/tmp/w/fig/fig2_atlas.png',bbox_inches='tight'); plt.close(fig)
print('fig1, fig2 done')
