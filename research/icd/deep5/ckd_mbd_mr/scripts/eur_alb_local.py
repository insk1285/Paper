import gzip, sys, urllib.request, io, math
from pyliftover import LiftOver
# stream European albumin (GRCh38), keep (a) p<5e-8 SNVs, (b) any row at CKDGen-instrument positions (lifted 37->38)
U = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90451001-GCST90452000/GCST90451359/GCST90451359.tsv.gz"
lo = LiftOver("/home/user/mrdata/GRCh38_to_GRCh37.chain.gz")
# CKDGen instruments (b37) -> need b38 positions: lift each b38 row to b37 and compare instead
iv = {}
for l in open("/home/user/mrdata/iv_ckdgen_egfr_eur.tsv").read().splitlines()[1:]:
    p = l.split("\t"); iv[(p[0], int(p[1]))] = p[2]
up = LiftOver("/home/user/mrdata/GRCh37_to_GRCh38.chain.gz")
iv38 = {}
for (c, pos), rs in iv.items():
    rr = up.convert_coordinate("chr" + c, pos - 1)
    if rr: iv38[(rr[0][0].replace("chr", ""), rr[0][1] + 1)] = (c, pos, rs)
ok = set("ACGT")
sig = open("/home/user/mrdata/sig_eur_alb.tsv", "w"); look = open("/home/user/mrdata/eur_alb_lookup.tsv", "w")
hdr = "chr\tpos\trsid\tea\toa\teaf\tbeta\tse\tp\tn\n"; sig.write(hdr); look.write(hdr)
import subprocess; r = subprocess.Popen(["zcat", "/home/user/mrdata/eur_alb.tsv.gz"], stdout=subprocess.PIPE, text=True).stdout
with r as f:
    f.readline(); k = 0
    for line in f:
        p = line.split("\t")
        ea, oa = p[2].upper(), p[3].upper()
        if len(ea) != 1 or len(oa) != 1 or ea not in ok or oa not in ok: continue
        c = p[0].strip(); 
        try: eaf = float(p[6]); nl = float(p[7])
        except ValueError: continue
        is_sig = nl > -math.log10(5e-8) and 0.01 <= eaf <= 0.99
        k38 = (c, int(p[1].strip()))
        need = k38 in iv38
        if not (is_sig or need): continue
        res = lo.convert_coordinate("chr" + c, int(p[1].strip()) - 1)
        if not res: continue
        c37, pos37 = res[0][0].replace("chr", ""), res[0][1] + 1
        pv = 10 ** (-nl)
        row = "\t".join([c37, str(pos37), f"{c37}:{pos37}", ea, oa, p[6].strip(), p[4].strip(), p[5].strip(), f"{pv:.3g}", p[10].strip()]) + "\n"
        if is_sig: sig.write(row)
        if need:
            c0, pos0, rs0 = iv38[k38]
            look.write("\t".join([c0, str(pos0), rs0, ea, oa, p[6].strip(), p[4].strip(), p[5].strip(), f"{pv:.3g}", p[10].strip()]) + "\n")
        k += 1
sig.close(); look.close(); print("done", len(iv38))
