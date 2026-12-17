import sys, gzip, csv, math, numpy as np
from scipy import stats
# usage: mr.py iv.tsv outcome_fmt outcome_file label
ivf, ofmt, of, label = sys.argv[1:5]
iv = {r["rsid"]: r for r in csv.DictReader(open(ivf), delimiter="\t")}
COMP = {"A":"T","T":"A","C":"G","G":"C"}
out = {}
if ofmt == "ssf":
    f = gzip.open(of, "rt"); h = f.readline().rstrip("\n").split("\t"); ix = {k:i for i,k in enumerate(h)}
    for line in f:
        p = line.rstrip("\n").split("\t"); rs = p[ix["rs_id"]]
        if rs in iv: out[rs] = dict(ea=p[ix["effect_allele"]].upper(), oa=p[ix["other_allele"]].upper(), eaf=float(p[ix["effect_allele_frequency"]]), b=float(p[ix["beta"]]), se=float(p[ix["standard_error"]]), p=float(p[ix["p_value"]]))
elif ofmt == "bbj":
    f = gzip.open(of, "rt"); h = f.readline().rstrip("\n").split("\t"); ix = {k:i for i,k in enumerate(h)}
    for line in f:
        p = line.rstrip("\n").split("\t"); rs = p[ix["SNP"]]
        if rs in iv: out[rs] = dict(ea=p[ix["ALLELE1"]].upper(), oa=p[ix["ALLELE0"]].upper(), eaf=float(p[ix["A1FREQ"]]), b=float(p[ix["BETA"]]), se=float(p[ix["SE"]]), p=float(p[ix["P_BOLT_LMM_INF"]]))
elif ofmt == "ckdgen_pos":
    f = gzip.open(of, "rt"); f.readline()
    for line in f:
        p = line.split(); rs = p[0] + ":" + p[1]
        if rs in iv: out[rs] = dict(ea=p[3].upper(), oa=p[4].upper(), eaf=float(p[5]), b=float(p[6]), se=float(p[7]), p=float(p[8]))
elif ofmt == "saige":
    f = gzip.open(of, "rt"); h = f.readline().rstrip("\n").split("\t"); ix = {k:i for i,k in enumerate(h)}
    for line in f:
        p = line.rstrip("\n").split("\t"); rs = p[ix["SNPID"]]
        if rs in iv: out[rs] = dict(ea=p[ix["Allele2"]].upper(), oa=p[ix["Allele1"]].upper(), eaf=float(p[ix["AF_Allele2"]]), b=float(p[ix["BETA"]]), se=float(p[ix["SE"]]), p=float(p[ix["p.value"]]))
elif ofmt == "tsv":
    for r in csv.DictReader(open(of), delimiter="\t"):
        if r["rsid"] in iv: out[r["rsid"]] = dict(ea=r["ea"], oa=r["oa"], eaf=float(r["eaf"]), b=float(r["beta"]), se=float(r["se"]), p=float(r["p"]))
elif ofmt == "ckdgen":
    f = gzip.open(of, "rt"); f.readline()
    for line in f:
        p = line.split(); rs = p[2]
        if rs in iv: out[rs] = dict(ea=p[3].upper(), oa=p[4].upper(), eaf=float(p[5]), b=float(p[6]), se=float(p[7]), p=float(p[8]))
bx=[];sx=[];by=[];sy=[];dropped={"missing":0,"palindromic":0,"mismatch":0}
for rs, e in iv.items():
    o = out.get(rs)
    if not o: dropped["missing"] += 1; continue
    ea, oa, eaf = e["ea"], e["oa"], float(e["eaf"])
    if COMP.get(ea) == oa and 0.42 < eaf < 0.58: dropped["palindromic"] += 1; continue
    if (o["ea"], o["oa"]) == (ea, oa): b = o["b"]
    elif (o["ea"], o["oa"]) == (oa, ea): b = -o["b"]
    elif COMP.get(ea) != oa and (o["ea"], o["oa"]) == (COMP[ea], COMP[oa]): b = o["b"]
    elif COMP.get(ea) != oa and (o["ea"], o["oa"]) == (COMP[oa], COMP[ea]): b = -o["b"]
    else: dropped["mismatch"] += 1; continue
    bx.append(float(e["beta"])); sx.append(float(e["se"])); by.append(b); sy.append(o["se"])
bx, sx, by, sy = map(np.array, (bx, sx, by, sy)); n = len(bx)
s = np.sign(bx); bx, by = bx*s, by*s
w = 1/sy**2
# IVW (multiplicative random effects)
b_ivw = np.sum(w*bx*by)/np.sum(w*bx**2); se_fe = math.sqrt(1/np.sum(w*bx**2))
res = by - b_ivw*bx; Q = float(np.sum(w*res**2)); phi = max(1, Q/(n-1))
se_ivw = se_fe*math.sqrt(phi); p_ivw = 2*stats.norm.sf(abs(b_ivw/se_ivw))
# MR-Egger
X = np.column_stack([np.ones(n), bx]); W = np.diag(w)
XtWX = X.T@W@X; coef = np.linalg.solve(XtWX, X.T@W@by)
r = by - X@coef; sig2 = max(1, float(r@W@r)/(n-2)); cov = np.linalg.inv(XtWX)*sig2
se_e = np.sqrt(np.diag(cov)); df = n-2
p_slope = 2*stats.t.sf(abs(coef[1]/se_e[1]), df); p_int = 2*stats.t.sf(abs(coef[0]/se_e[0]), df)
# weighted median
def wm(bx, by, sy):
    beta = by/bx; wt = (bx/sy)**2; o = np.argsort(beta); beta, wt = beta[o], wt[o]
    cw = np.cumsum(wt) - 0.5*wt; cw /= wt.sum()
    j = np.searchsorted(cw, 0.5) - 1; j = max(0, min(j, len(beta)-2))
    return beta[j] + (beta[j+1]-beta[j])*(0.5-cw[j])/(cw[j+1]-cw[j])
b_wm = wm(bx, by, sy); rng = np.random.default_rng(1)
bs = [wm(rng.normal(bx, sx), rng.normal(by, sy), sy) for _ in range(2000)]
se_wm = float(np.std(bs)); p_wm = 2*stats.norm.sf(abs(b_wm/se_wm))
F = (bx/sx)**2
print(f"RESULT\t{label}\tnSNP={n}\tdropped={dropped}\tmeanF={F.mean():.1f}\tminF={F.min():.1f}")
print(f"IVW\t{b_ivw:.4f}\t{se_ivw:.4f}\t{p_ivw:.2e}\tQ={Q:.1f} (df {n-1}, p={stats.chi2.sf(Q,n-1):.1e})")
print(f"WM\t{b_wm:.4f}\t{se_wm:.4f}\t{p_wm:.2e}")
print(f"Egger\t{coef[1]:.4f}\t{se_e[1]:.4f}\t{p_slope:.2e}\tintercept={coef[0]:.5f} (p={p_int:.2f})")
