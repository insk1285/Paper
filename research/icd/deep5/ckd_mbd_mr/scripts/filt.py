import gzip, sys, io, zipfile
# usage: filt.py fmt infile out.tsv
fmt, inf, out = sys.argv[1:4]
def opener():
    if fmt == "bbjzip":
        z = zipfile.ZipFile(inf); n = [x for x in z.namelist() if x.endswith("auto.txt.gz")][0]
        return io.TextIOWrapper(gzip.GzipFile(fileobj=z.open(n)))
    return gzip.open(inf, "rt")
ok = set("ACGT")
with opener() as f, open(out, "w") as w:
    h = f.readline().rstrip("\n").split("\t" if fmt in ("ssf","bbj","bbjzip") else None)
    ix = {k: i for i, k in enumerate(h)}
    w.write("chr\tpos\trsid\tea\toa\teaf\tbeta\tse\tp\tn\n")
    for line in f:
        p = line.rstrip("\n").split("\t" if fmt in ("ssf","bbj","bbjzip") else None)
        try:
            if fmt == "ssf":
                c, pos, ea, oa, b, se, eaf, pv, rs, n = p[ix["chromosome"]], p[ix["base_pair_location"]], p[ix["effect_allele"]], p[ix["other_allele"]], p[ix["beta"]], p[ix["standard_error"]], p[ix["effect_allele_frequency"]], p[ix["p_value"]], p[ix["rs_id"]], p[ix.get("n", -1)] if "n" in ix else "NA"
            elif fmt in ("bbj","bbjzip"):
                c, pos, rs, ea, oa, eaf, b, se, pv = p[ix["CHR"]], p[ix["BP"]], p[ix["SNP"]], p[ix["ALLELE1"]], p[ix["ALLELE0"]], p[ix["A1FREQ"]], p[ix["BETA"]], p[ix["SE"]], p[ix["P_BOLT_LMM_INF"]]; n = "NA"
            elif fmt == "ckdgen":
                c, pos, rs, ea, oa, eaf, b, se, pv, n = p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9]
            ea, oa = ea.upper(), oa.upper()
            if len(ea) != 1 or len(oa) != 1 or ea not in ok or oa not in ok: continue
            eafv = float(eaf)
            if not (0.01 <= eafv <= 0.99): continue
            if float(pv) >= 5e-8: continue
            if not rs.startswith("rs"): continue
            w.write("\t".join([c, pos, rs, ea, oa, eaf, b, se, pv, n]) + "\n")
        except (ValueError, IndexError, KeyError):
            continue
