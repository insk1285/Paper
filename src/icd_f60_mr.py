"""14: proteome-wide cis-MR of plasma proteins on borderline personality disorder.

Exposure: lead cis pQTL per protein from UKB-PPP combined-cohort table ST10
(Sun et al. 2023). Outcome: PGC bpd2025 GWAS (daner format, OR per A1).
Primary outcome file excludes UK Biobank, so exposure and outcome samples do
not overlap. Wald ratio per protein, Bonferroni over proteins tested,
F statistic and an approximate Steiger direction check.
"""
import argparse, gzip, io, json, math, re, urllib.request
from pathlib import Path

VERSION = "f60-cis-mr-v1"
ESM = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06592-6/MediaObjects/41586_2023_6592_MOESM3_ESM.xlsx"
OUTCOMES = {"noUKBB": "https://ndownloader.figshare.com/files/60077552",
            "all": "https://ndownloader.figshare.com/files/60077558",
            "exBIP_SCZ": "https://ndownloader.figshare.com/files/60077561"}
PRIMARY = "noUKBB"
UA = {"User-Agent": "icd-gap-research/1.0"}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def find(header, *pats, required=True):
    for p in pats:
        for i, h in enumerate(header):
            if h and re.search(p, str(h), re.I): return i
    if required: raise KeyError("no column for %s in %s" % (pats, header))
    return None


def read_pqtl(blob):
    from openpyxl import load_workbook
    ws = load_workbook(io.BytesIO(blob), read_only=True)["ST10"]
    rows = ws.iter_rows(values_only=True)
    header = None
    for _ in range(10):
        r = next(rows)
        if r and sum(1 for c in r if c and re.search(r"^(BETA|SE|rsID|CHROM|A1FREQ)", str(c), re.I)) >= 3:
            header = [str(c) if c is not None else "" for c in r]; break
    if header is None: raise SystemExit("ST10 header not found")
    c = {"rsid": find(header, r"^rsID"), "vid": find(header, r"^Variant ID"),
         "freq": find(header, r"^A1FREQ"), "beta": find(header, r"^BETA"), "se": find(header, r"^SE$", r"^SE\b"),
         "cis": find(header, r"cis/trans", r"cis.?trans"), "prot": find(header, r"Assay Target", r"^Assay"),
         "gene": find(header, r"^cis gene", r"HGNC", required=False)}
    lead = {}
    for r in rows:
        if not r or r[c["cis"]] is None or str(r[c["cis"]]).strip().lower() != "cis": continue
        try: b, s, f = float(r[c["beta"]]), float(r[c["se"]]), float(r[c["freq"]])
        except (TypeError, ValueError): continue
        rs = str(r[c["rsid"]] or "")
        if not rs.startswith("rs") or s <= 0: continue
        vp = str(r[c["vid"]]).split(":")
        if len(vp) < 4: continue
        a0, a1 = vp[2].upper(), vp[3].upper()
        prot = str(r[c["prot"]])
        z = abs(b / s)
        if prot not in lead or z > lead[prot]["z"]:
            lead[prot] = {"protein": prot, "gene": str(r[c["gene"]] or prot) if c["gene"] is not None else prot, "rsid": rs,
                          "ea": a1, "oa": a0, "eaf": f, "beta": b, "se": s, "z": z}
    return header, lead


def read_outcome(url, want):
    out = {}
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r, gzip.open(r, "rt") as f:
        h = f.readline().split()
        ix = {k: h.index(k) for k in ("SNP", "A1", "A2", "OR", "SE", "P")}
        fa = next(i for i, x in enumerate(h) if x.startswith("FRQ_U"))
        for line in f:
            p = line.split()
            if p[ix["SNP"]] in want:
                out[p[ix["SNP"]]] = {"ea": p[ix["A1"]].upper(), "oa": p[ix["A2"]].upper(), "b": math.log(float(p[ix["OR"]])),
                                     "se": float(p[ix["SE"]]), "p": float(p[ix["P"]]), "eaf": float(p[fa])}
    return h, out


def harmonise(e, o):
    if {e["ea"], e["oa"]} == {COMP.get(e["ea"]), COMP.get(e["oa"])} and 0.42 < e["eaf"] < 0.58: return None
    if o["ea"] == e["ea"] and o["oa"] == e["oa"]: return o["b"]
    if o["ea"] == e["oa"] and o["oa"] == e["ea"]: return -o["b"]
    if o["ea"] == COMP.get(e["ea"]) and o["oa"] == COMP.get(e["oa"]): return o["b"]
    if o["ea"] == COMP.get(e["oa"]) and o["oa"] == COMP.get(e["ea"]): return -o["b"]
    return None


def norm_p(z):
    return math.erfc(abs(z) / math.sqrt(2))


def mr(lead, outcome, prevalence=0.01):
    rows = []
    for prot, e in lead.items():
        o = outcome.get(e["rsid"])
        if not o: continue
        bo = harmonise(e, o)
        if bo is None: continue
        w = bo / e["beta"]; ws = o["se"] / abs(e["beta"])
        het = 2 * e["eaf"] * (1 - e["eaf"])
        r2e = het * e["beta"] ** 2
        r2o = het * bo ** 2 / (het * bo ** 2 + math.pi ** 2 / 3)  # liability-scale approximation
        rows.append({"protein": prot, "gene": e["gene"], "rsid": e["rsid"], "F": round(e["z"] ** 2, 1),
                     "beta_exp": e["beta"], "beta_out": bo, "se_out": o["se"], "or_per_sd": round(math.exp(w), 4),
                     "wald": w, "wald_se": ws, "p": norm_p(w / ws), "steiger_ok": r2e > r2o})
    n = len(rows)
    for r in rows: r["p_bonf"] = min(1.0, r["p"] * n) if n else None
    rows.sort(key=lambda r: r["p"])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="research/icd/foundations/f60_mr")
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    blob = urllib.request.urlopen(urllib.request.Request(ESM, headers=UA), timeout=300).read()
    header, lead = read_pqtl(blob)
    want = {e["rsid"] for e in lead.values()}
    res = {"version": VERSION, "exposure": {"source": "UKB-PPP ST10 combined cohort, lead cis pQTL per protein",
                                            "columns": header, "proteins_with_cis": len(lead)}, "outcomes": {}}
    for name, url in OUTCOMES.items():
        h, outc = read_outcome(url, want)
        rows = mr(lead, outc)
        sig = [r for r in rows if r["p_bonf"] is not None and r["p_bonf"] < 0.05]
        res["outcomes"][name] = {"url": url, "columns": h, "instruments_found": len(outc), "tested": len(rows),
                                 "bonferroni_hits": len(sig), "fdr_like_p_lt_1e-3": sum(r["p"] < 1e-3 for r in rows),
                                 "top": rows[:40]}
    prim = {r["protein"]: r for r in res["outcomes"][PRIMARY]["top"]}
    res["replication"] = [{"protein": p, "p_noUKBB": r["p"], "p_all": next((x["p"] for x in res["outcomes"]["all"]["top"] if x["protein"] == p), None),
                           "p_exBIP_SCZ": next((x["p"] for x in res["outcomes"]["exBIP_SCZ"]["top"] if x["protein"] == p), None)}
                          for p, r in list(prim.items())[:20]]
    (out / "mr_results.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("top", "columns")} for k, v in res["outcomes"].items()}))


if __name__ == "__main__":
    main()
