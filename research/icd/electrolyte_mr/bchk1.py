import sys,glob,collections; sys.path.insert(0,'/tmp/w')
exec(open('/tmp/w/atlas4.py').read().split('CONF=[')[0])
IV={e:rd_iv(f'/tmp/w/ss/{e}_iv_ld.tsv') for e in ['na','k','cl','hco3']}
allrs={}
for e,iv in IV.items():
    for k,x in iv.items(): allrs[(k)]=x['rs']
print('unique instrument positions',len(allrs))
# FinnGen: compare pos->rsid
def chk(name,reader):
    tot=match=mis=0; ex=[]
    for k,rs0 in allrs.items():
        r=reader.get(k)
        if r is None: continue
        tot+=1
        rs1=r.get('rs')
        if rs1 is None or rs1==rs0: match+=1
        else: mis+=1; ex.append((k,rs0,rs1))
    print(f'{name}: positions found {tot}, rsID equal {match}, rsID differs {mis}',ex[:3])
fg=rd_fg('/tmp/w/out/I9_HYPTENS.rows'); chk('FinnGen I9_HYPTENS',fg)
# confounder rows (rd_cat has no rs): re-read with rs column
def rd_rs(p):
    d={}; hdr=None
    for ln in open(p):
        if ln[0]=='#': hdr=ln[1:].rstrip('\n').split('\t'); continue
        r=dict(zip(hdr,ln.rstrip('\n').split('\t')))
        try: d[(r['chromosome'],int(r['base_pair_location']))]=dict(rs=r.get('rsid'))
        except: pass
    return d
for c in ['SBP','DBP','BMI','eGFR','HbA1c']:
    d=rd_rs(f'/tmp/w/mv/{c}.rows'); chk('MVP '+c,d)
for m in ['LDL','HDL','TG','CAD_ARAGAM']:
    d={}
    for ln in open(f'/tmp/w/med/{m}.rows'):
        f=ln.rstrip('\n').split('\t')
        try: d[(f[0],int(f[1]))]=dict(rs=f[8] if len(f)>8 else None)
        except: pass
    chk(m,d)
