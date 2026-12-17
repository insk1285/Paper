import sys, os, csv, math, numpy as np, pysam, urllib.request, collections, concurrent.futures as cf
# usage: clump.py sig.tsv POP out_prefix
sig, pop, outp = sys.argv[1:4]
BASE = "https://ftp.ebi.ac.uk/1000g/ftp/release/20130502/"
WORK = "/home/user/mrdata/ref"; os.makedirs(WORK, exist_ok=True); os.chdir(WORK)
panel = WORK + "/panel.txt"
if not os.path.exists(panel):
    urllib.request.urlretrieve(BASE + "integrated_call_samples_v3.20130502.ALL.panel", panel)
popsamp = [l.split("\t")[0] for l in open(panel).read().splitlines()[1:] if l.split("\t")[2] == pop]
rows = list(csv.DictReader(open(sig), delimiter="\t"))
bychr = collections.defaultdict(list)
for r in rows:
    if r["chr"] in ("X", "23"): continue
    bychr[r["chr"]].append(r)

def fetch_chr(c):
    snps = bychr[c]; want = {}
    for r in snps: want.setdefault(int(r["pos"]), []).append(r)
    url = BASE + f"ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    tb = pysam.TabixFile(url)
    hdr = tb.header[-1].split("\t"); idx = [hdr.index(s) for s in popsamp]
    pos_sorted = sorted(want); clusters = []; s = e = None
    for p in pos_sorted:
        if s is None: s = e = p
        elif p - e > 250000: clusters.append((s, e)); s = e = p
        else: e = p
    if s is not None: clusters.append((s, e))
    geno = {}
    for s, e in clusters:
      for attempt in range(4):
       try:
        lines = list(tb.fetch(c, s - 1, e)); break
       except Exception as ex:
        print("retry", c, s, e, ex, flush=True); tb = pysam.TabixFile(url)
      else:
        raise SystemExit("fetch failed %s:%d-%d" % (c, s, e))
      if True:
        for line in lines:
            f = line.split("\t", 9)
            p = int(f[1])
            if p not in want: continue
            ref, alt = f[3], f[4]
            if len(ref) != 1 or len(alt) != 1: continue
            for r in want[p]:
                if {r["ea"], r["oa"]} != {ref, alt}: continue
                g = line.rstrip("\n").split("\t")
                d = np.array([int(g[i][0]) + int(g[i][2]) for i in idx], dtype=np.float32)
                geno[(p, r["rsid"])] = d
    return c, geno

def r2(a, b):
    if a.std() == 0 or b.std() == 0: return 0.0
    return float(np.corrcoef(a, b)[0, 1] ** 2)

out = []; miss = 0
with cf.ThreadPoolExecutor(8) as ex:
    for c, geno in ex.map(fetch_chr, sorted(bychr, key=lambda x: int(x))):
        snps = sorted(bychr[c], key=lambda r: float(r["p"]))
        kept = []
        for r in snps:
            k = (int(r["pos"]), r["rsid"])
            if k not in geno: miss += 1; continue
            g = geno[k]
            if g.std() == 0: miss += 1; continue
            if any(abs(int(r["pos"]) - int(q["pos"])) <= 10_000_000 and r2(g, geno[(int(q["pos"]), q["rsid"])]) >= 0.001 for q in kept):
                continue
            kept.append(r)
        out += kept
        print(c, len(snps), "->", len(kept), flush=True)
F = [(float(r["beta"]) / float(r["se"])) ** 2 for r in out]
with open(outp + ".tsv", "w") as w:
    w.write("\t".join(list(rows[0].keys()) + ["F"]) + "\n")
    for r, f in zip(out, F): w.write("\t".join(list(r.values()) + [f"{f:.1f}"]) + "\n")
print(f"SUMMARY {outp} pop={pop} sig={len(rows)} not_in_ref={miss} instruments={len(out)} meanF={np.mean(F):.1f} minF={min(F):.1f}")
