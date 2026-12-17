import csv, gzip
iv={}
for r in csv.DictReader(open('cis_k.tsv'),delimiter='\t'): iv.setdefault(r['rsid'],[]).append(r)
w=open('cis_out.tsv','w'); w.write("rsid\tchr37\tpos37\tea\toa\tbeta\tse\tp\tn\n")
f=gzip.open('egfr.gz','rt'); hdr=f.readline().split(); n=0
for l in f:
    p=l.split()
    if p[2] in iv:
        w.write(f"{p[2]}\t{p[0]}\t{p[1]}\t{p[3].upper()}\t{p[4].upper()}\t{p[6]}\t{p[7]}\t{p[8]}\t{p[9] if len(p)>9 else ''}\n"); n+=1
w.close(); print("matched in eGFR:",n,"of",len(iv)); print("eGFR header:",hdr)
