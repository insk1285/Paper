import gzip,sys
kf, posf, out = sys.argv[1:4]
ok=set("ACGT"); sig={}
f=gzip.open(kf,'rt'); h=f.readline().rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(h)}
for l in f:
    p=l.rstrip('\n').split('\t')
    try:
        if float(p[ix['p_value']])>=5e-8: continue
        ea,oa=p[ix['effect_allele']].upper(),p[ix['other_allele']].upper()
        if len(ea)!=1 or len(oa)!=1 or ea not in ok or oa not in ok: continue
        if not 0.01<=float(p[ix['effect_allele_frequency']])<=0.99: continue
        rs=p[ix['rsid']]
        if not rs.startswith('rs'): continue
        sig[rs]=(ea,oa,p[ix['effect_allele_frequency']],p[ix['beta']],p[ix['standard_error']],p[ix['p_value']],p[ix['n']])
    except (ValueError,IndexError): pass
print('sig',len(sig))
f=gzip.open(posf,'rt'); f.readline(); n=0
with open(out,'w') as w:
    w.write("chr\tpos\trsid\tea\toa\teaf\tbeta\tse\tp\tn\n")
    for l in f:
        p=l.split()
        if p[2] in sig: w.write("\t".join([p[0],p[1],p[2],*sig[p[2]]])+"\n"); n+=1
print('with b37 pos',n)
