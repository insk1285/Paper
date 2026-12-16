import sys, csv, gzip, math, numpy as np
from scipy import stats
iv = {r["rsid"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
out = {}
f = gzip.open(sys.argv[2], "rt"); h = f.readline().rstrip("\n").split("\t"); ix = {k:i for i,k in enumerate(h)}
for line in f:
    p = line.rstrip("\n").split("\t")
    if p[ix["SNP"]] in iv: out[p[ix["SNP"]]] = (p[ix["ALLELE1"]], p[ix["ALLELE0"]], float(p[ix["BETA"]]), float(p[ix["SE"]]), float(p[ix["P_BOLT_LMM_INF"]]))
rows = []
for rs, e in iv.items():
    if rs not in out: continue
    a1, a0, b, se, pv = out[rs]
    if (a1, a0) == (e["ea"], e["oa"]): by = b
    elif (a1, a0) == (e["oa"], e["ea"]): by = -b
    else: continue
    if {e["ea"], e["oa"]} in ({"A","T"},{"C","G"}) and 0.42 < float(e["eaf"]) < 0.58: continue
    bx = float(e["beta"]); s = 1 if bx > 0 else -1
    rows.append((rs, e["chr"], int(e["pos"]), bx*s, float(e["se"]), by*s, se, pv))
def ivw(rr):
    bx = np.array([r[3] for r in rr]); by = np.array([r[5] for r in rr]); sy = np.array([r[6] for r in rr]); w = 1/sy**2
    b = np.sum(w*bx*by)/np.sum(w*bx**2); se = math.sqrt(1/np.sum(w*bx**2)); Q = np.sum(w*(by-b*bx)**2); phi = max(1, Q/(len(rr)-1))
    se *= math.sqrt(phi); return b, se, 2*stats.norm.sf(abs(b/se)), Q, len(rr)
# outlier removal by per-SNP Q contribution (Bonferroni chi2 1df)
b0 = ivw(rows)[0]
thr = stats.chi2.isf(0.05/len(rows), 1)
keep = [r for r in rows if ((r[5]-b0*r[3])/r[6])**2 < thr]
print("all", ivw(rows)); print("outliers removed (%d dropped)" % (len(rows)-len(keep)), ivw(keep), "dropped:", [r[0] for r in rows if r not in keep])
for rs in sys.argv[3:]:
    r = [x for x in rows if x[0] == rs]
    if r: r = r[0]; w = r[5]/r[3]; ws = r[6]/abs(r[3]); print("Wald", rs, r[1], r[2], round(w,4), round(ws,4), "%.2e" % (2*stats.norm.sf(abs(w/ws))), "outcome p", r[7])
nog = [r for r in rows if r[0] not in ("rs1260326",)]
print("excluding GCKR rs1260326", ivw(nog))
