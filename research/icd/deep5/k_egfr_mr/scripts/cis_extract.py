import gzip
W=100000
genes=[]
for l in open('genes_b38.tsv'):
    g,c,s,e=l.split(); genes.append((g,c,int(s)-W,int(e)+W))
byc={}
for g,c,s,e in genes: byc.setdefault(c,[]).append((g,s,e))
out=open('cis_k.tsv','w')
out.write("gene\tchr38\tpos38\trsid\tea\toa\teaf\tbeta\tse\tp\tn\n")
f=gzip.open('k.tsv.gz','rt'); f.readline(); kept=0
for l in f:
    p=l.rstrip('\n').split('\t')
    c=p[0]
    r=byc.get(c)
    if not r: continue
    try: pos=int(p[1]); pv=float(p[7])
    except ValueError: continue
    if pv>1e-4: continue
    for g,s,e in r:
        if s<=pos<=e:
            out.write(f"{g}\t{c}\t{pos}\t{p[8]}\t{p[2].upper()}\t{p[3].upper()}\t{p[6]}\t{p[4]}\t{p[5]}\t{p[7]}\t{p[10]}\n"); kept+=1
            break
out.close(); print("cis variants p<1e-4:",kept)
