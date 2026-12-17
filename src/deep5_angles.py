"""19: three more ways to look for gaps in the deep5 corpus, each with an automatic PubMed reality check.

  python src/deep5_angles.py all [--only CKD] [--no-pubmed] [--check 15]

  region    topics and drugs studied a lot worldwide but rarely by East Asian or Korean authors
            (first and last author affiliations; needs records collected with deep5 v3 or later)
  evidence  drugs and co-topics with many observational papers but few RCTs or causal designs
            (Mendelian randomization, target trial / new-user designs)
  trend     methods whose share is rising across the other four diseases but lags in this one
  won       three screens in the style of Prof. Hong-Hee Won (research/icd/deep5/won_hh_style.md):
            g1 instrumentable exposures (biomarkers, body size, behaviours, drug targets, proteins) with
               many observational papers but few Mendelian randomization papers
            g2 exposures with MR/GWAS papers by Western authors but none or few by East Asian authors
            g3 exposures shared by >= 3 of the 5 diseases with no cross-trait genetic paper

Facet-level holes in these five common diseases turned out to be mostly tagging artefacts; these
angles ask narrower questions. Every top candidate gets a free-text PubMed count over 2016-2026 so
false gaps show before anyone reads them. Writes research/icd/deep5/<KEY>/angles.json.
"""
import argparse, collections as C, json, re, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import deep5  # noqa: E402
import deep5_validate as V  # noqa: E402

COUNTRIES = {
    "Korea": r"\bKorea\b", "China": r"\bChina\b|P\.\s?R\.\s?China", "Japan": r"\bJapan\b", "Taiwan": r"\bTaiwan\b",
    "Hong Kong": r"Hong Kong", "Singapore": r"\bSingapore\b", "India": r"\bIndia\b", "Iran": r"\bIran\b",
    "USA": r"\bUSA\b|United States|\bU\.S\.A?\b", "Canada": r"\bCanada\b", "UK": r"United Kingdom|\bUK\b|England|Scotland|Wales",
    "Germany": r"\bGermany\b", "France": r"\bFrance\b", "Italy": r"\bItaly\b", "Spain": r"\bSpain\b",
    "Netherlands": r"Netherlands", "Sweden": r"\bSweden\b", "Denmark": r"\bDenmark\b", "Norway": r"\bNorway\b",
    "Finland": r"\bFinland\b", "Switzerland": r"Switzerland", "Belgium": r"\bBelgium\b", "Poland": r"\bPoland\b",
    "Australia": r"\bAustralia\b", "Brazil": r"\bBrazil\b", "Turkey": r"\bTurkey\b|T[üu]rkiye", "Saudi Arabia": r"Saudi Arabia",
    "Egypt": r"\bEgypt\b", "Pakistan": r"\bPakistan\b",
}
COUNTRY_RX = {k: re.compile(v) for k, v in COUNTRIES.items()}
REGION = {"Korea": "east_asia", "China": "east_asia", "Japan": "east_asia", "Taiwan": "east_asia", "Hong Kong": "east_asia",
          "Singapore": "east_asia", "USA": "west", "Canada": "west", "UK": "west", "Germany": "west", "France": "west",
          "Italy": "west", "Spain": "west", "Netherlands": "west", "Sweden": "west", "Denmark": "west", "Norway": "west",
          "Finland": "west", "Switzerland": "west", "Belgium": "west", "Poland": "west", "Australia": "west"}
OBSERVATIONAL = {"cohort", "case_control", "cross_sectional"}
CAUSAL = {"rct", "mendelian_randomization", "pharmacoepi"}


def countries_of(r):
    found = set()
    for a in r.get("affiliations", []):
        for k, rx in COUNTRY_RX.items():
            if rx.search(a): found.add(k)
    return found


def entities_of(r, key):
    _, x, _ = deep5.facets(r, key)
    return {"chem:" + c for c in r.get("chemicals", [])} | {"topic:" + a for a in x}


def name_of(entity):
    return entity.split(":", 1)[1] if entity.startswith(("chem:", "topic:")) else entity


def scan(key):
    recs = list(deep5.read_records(deep5.DATA / ("%s_abstracts.jsonl" % key)))
    seen = set(); rows = []
    for r in recs:
        if r["pmid"] in seen: continue
        seen.add(r["pmid"]); rows.append(r)
    return rows


def region(rows, key, min_papers=80):
    ent = C.defaultdict(C.Counter); base = C.Counter(); with_aff = 0
    for r in rows:
        cs = countries_of(r)
        if not cs: continue
        with_aff += 1
        regs = {REGION.get(c, "other") for c in cs}
        tags = regs | ({"korea"} if "Korea" in cs else set())
        base.update(tags); base["all"] += 1
        for e in entities_of(r, key):
            ent[e].update(tags); ent[e]["all"] += 1
    if not base["all"]: return {"papers_with_affiliation": 0, "candidates": []}
    ea_share = base["east_asia"] / base["all"]; kr_share = base["korea"] / base["all"]
    out = []
    for e, c in ent.items():
        if c["all"] < min_papers: continue
        exp_ea, exp_kr = c["all"] * ea_share, c["all"] * kr_share
        out.append({"entity": e, "papers": c["all"], "west": c["west"], "east_asia": c["east_asia"], "korea": c["korea"],
                    "east_asia_vs_expected": round(c["east_asia"] / exp_ea, 2) if exp_ea else None,
                    "korea_expected": round(exp_kr, 1)})
    # thin in East Asia relative to the disease's own East Asian share, or Korea absent where >= 3 expected
    out = [x for x in out if (x["east_asia_vs_expected"] is not None and x["east_asia_vs_expected"] <= 0.4)
           or (x["korea"] == 0 and x["korea_expected"] >= 3)]
    out.sort(key=lambda x: (x["east_asia_vs_expected"] if x["east_asia_vs_expected"] is not None else 9, -x["papers"]))
    return {"papers_with_affiliation": with_aff, "east_asia_share": round(ea_share, 3), "korea_share": round(kr_share, 4),
            "candidates": out[:80]}


EXPOSURE = re.compile(r"pollut|particulate|air|smok|tobacco|alcohol|diet|food|coffee|sleep|exercise|physical activity|"
                      r"noise|temperature|heat|socioeconomic|income|education|shift work|vitamin|supplement", re.I)


def evidence_entities(r, key):
    """Drugs and chemicals, plus co-topics that are exposures; leaves out anatomy, methods and settings."""
    return {e for e in entities_of(r, key) if e.startswith("chem:") or EXPOSURE.search(name_of(e))}


def evidence(rows, key, min_obs=30):
    ent = C.defaultdict(C.Counter)
    for r in rows:
        ms = deep5.methods_of(r)
        kinds = {"observational"} if ms & OBSERVATIONAL else set()
        kinds |= {m for m in ms & CAUSAL} | ({"meta_analysis"} if "meta_analysis" in ms else set())
        if not kinds: continue
        for e in evidence_entities(r, key):
            ent[e].update(kinds)
    out = []
    for e, c in ent.items():
        causal = c["rct"] + c["mendelian_randomization"] + c["pharmacoepi"]
        if c["observational"] >= min_obs and causal <= max(2, 0.03 * c["observational"]):
            out.append({"entity": e, "observational": c["observational"], "rct": c["rct"], "mr": c["mendelian_randomization"],
                        "target_trial_or_new_user": c["pharmacoepi"], "meta_analysis": c["meta_analysis"],
                        "obs_per_causal": round(c["observational"] / (causal + 1), 1)})
    out.sort(key=lambda x: -x["obs_per_causal"])
    return {"candidates": out[:80]}


def trend(all_rows):
    """Share of papers using each method by year, this disease vs the other four pooled."""
    by = {k: C.defaultdict(C.Counter) for k in all_rows}
    tot = {k: C.Counter() for k in all_rows}
    for k, rows in all_rows.items():
        for r in rows:
            y = int(r["year"]) if r["year"].isdigit() else 0
            if not y: continue
            tot[k][y] += 1
            for m in deep5.methods_of(r): by[k][m][y] += 1
    # only years inside the collection range with a real volume (stray print-year records skew shares)
    pooled = C.Counter()
    for k in tot: pooled.update(tot[k])
    big = max(pooled.values()) if pooled else 0
    years = sorted(y for y, n in pooled.items() if y in deep5.YEARS and n >= max(200, 0.2 * big))
    if len(years) < 2: return {k: {"candidates": []} for k in all_rows}
    first, last = years[0], years[-1]
    res = {}
    for k in all_rows:
        out = []
        for m in deep5.METHODS:
            o_first = sum(by[o][m][first] for o in all_rows if o != k) / max(1, sum(tot[o][first] for o in all_rows if o != k))
            o_last = sum(by[o][m][last] for o in all_rows if o != k) / max(1, sum(tot[o][last] for o in all_rows if o != k))
            me_last = by[k][m][last] / max(1, tot[k][last])
            me_first = by[k][m][first] / max(1, tot[k][first])
            if o_last >= 0.005 and o_last > 1.5 * o_first and me_last < 0.5 * o_last:
                out.append({"method": m, "years": [first, last], "others_share": [round(o_first, 4), round(o_last, 4)],
                            "this_share": [round(me_first, 4), round(me_last, 4)], "lag": round(me_last / o_last, 2)})
        res[k] = {"candidates": sorted(out, key=lambda x: x["lag"])}
    return res


# ---------------- Won-style screens ----------------

# exposures that genetic instruments can proxy; air pollution, access to care, income and the like are left out
INSTRUMENTABLE = re.compile(
    r"cholesterol|lipoprotein|\bLDL|\bHDL|triglycerid|apolipoprotein|glucose|glycated|HbA1c|hemoglobin a|insulin|"
    r"uric acid|urate|creatinine|cystatin|glomerular filtration|kidney function|albumin|C-reactive|interleukin|"
    r"tumor necrosis|fibrinogen|homocysteine|ferritin|\biron\b|vitamin|testosterone|estradiol|sex hormone|"
    r"thyroid|cortisol|leptin|adiponectin|natriuretic|troponin|blood pressure|heart rate|body mass|obes|adipos|"
    r"waist|body weight|height|smok|tobacco|alcohol|coffee|caffeine|sleep|insomnia|physical activity|exercise|"
    r"sedentary|education|telomere|bone mineral|calcium|phosphate|magnesium|sodium|potassium|omega|fatty acid|"
    r"protein|receptor|enzyme|kinase|inhibitor|antagonist|agonist|blocker|statin|metformin|sulfonylurea|"
    r"gliflozin|glutide|gliptin|sartan|pril\b|dipine|olol\b|thiazide|spironolactone|finerenone|allopurinol|"
    r"febuxostat|aspirin|anticoagul|PCSK9|ezetimibe|serotonin|antidepress|lithium|ketamine|bupropion|NSAID|"
    r"anti-inflammatory|glucocorticoid|hyaluronic|bisphosphonate|denosumab", re.I)
NOT_INSTRUMENTABLE = re.compile(r"pollut|particulate|noise|temperature|heat|income|socioeconomic|access|insurance|"
                                r"shift work|occupation|pesticide|plastic|metal|lead\b|cadmium|arsenic", re.I)
# procedures, measurements, therapies, anatomy and signalling machinery are not exposures a study can instrument
NOT_EXPOSURE = re.compile(r"monitoring|determination|therapy|therapies|surgery|recombinant|fusion protein|morbid obesity|"
                          r"adipose tissue|^insulins?$|adaptor|kinase|phosphatidylinositol|inflammasome|NLRP3|NF-kappa|"
                          r"signal|transduction|transcription factor|^anticoagulants$|^glucocorticoids$|^proteins?$|"
                          r"^receptors?\b|agents$", re.I)
ANCESTRY_SPECIFIC = re.compile(r"APOL1|apolipoprotein L1", re.I)
GENETIC = {"mendelian_randomization", "gwas"}
CROSS_TRAIT = re.compile(r"genetic correlation|genomic SEM|structural equation model\w* of genetic|multivariate GWAS|"
                         r"cross-trait|pleiotrop|shared genetic|polygenic overlap|MTAG|LD score regression", re.I)


def instrumentable(entity):
    n = name_of(entity)
    return bool(INSTRUMENTABLE.search(n)) and not NOT_INSTRUMENTABLE.search(n) and not NOT_EXPOSURE.search(n)


def won_entities(r, key):
    """Instrumentable exposures of a record, one per name (chem: and topic: of the same name merge)."""
    return {name_of(e) for e in entities_of(r, key) if instrumentable(e)}


def won_g1(rows, key, min_obs=30):
    """G1: observational association only; MR missing. Only exposures with plausible genetic instruments."""
    ent = C.defaultdict(C.Counter)
    for r in rows:
        ms = deep5.methods_of(r)
        for e in won_entities(r, key):
            if ms & OBSERVATIONAL: ent[e]["observational"] += 1
            if "mendelian_randomization" in ms: ent[e]["mr"] += 1
            if "rct" in ms: ent[e]["rct"] += 1
    out = [{"entity": e, "observational": c["observational"], "mr": c["mr"], "rct": c["rct"],
            "obs_per_mr": round(c["observational"] / (c["mr"] + 1), 1)}
           for e, c in ent.items() if c["observational"] >= min_obs and c["mr"] <= max(2, 0.02 * c["observational"])
           and c["rct"] < c["observational"] / 2]  # well-trialled drugs: MR is not the missing evidence
    out.sort(key=lambda x: -x["obs_per_mr"])
    return out[:80]


def won_g2(rows, key, min_west=3, min_genetic=8):
    """G2: genetic (MR/GWAS) papers on an exposure by Western authors, none or few by East Asian authors."""
    ent = C.defaultdict(C.Counter)
    for r in rows:
        if not deep5.methods_of(r) & GENETIC: continue
        regs = {REGION.get(c, "other") for c in countries_of(r)}
        if not regs: continue
        for e in won_entities(r, key):
            if ANCESTRY_SPECIFIC.search(e): continue
            ent[e].update(regs); ent[e]["all"] += 1
    out = [{"entity": e, "genetic_papers": c["all"], "west": c["west"], "east_asia": c["east_asia"]}
           for e, c in ent.items() if c["all"] >= min_genetic and c["west"] >= min_west and c["east_asia"] <= 0.2 * c["west"]]
    out.sort(key=lambda x: (x["east_asia"] / max(1, x["west"]), -x["west"]))
    return out[:80]


def won_g3(all_rows, min_papers=30, min_diseases=3):
    """G3: exposures common to >= 3 of the 5 diseases (>= min_papers each) with no cross-trait genetic paper."""
    per = C.defaultdict(C.Counter); cross = C.Counter()
    for k, rows in all_rows.items():
        for r in rows:
            blob = r["title"] + " " + " ".join(p["text"] for p in r["abstract"])
            is_cross = bool(CROSS_TRAIT.search(blob))
            for e in won_entities(r, k):
                per[e][k] += 1
                if is_cross: cross[e] += 1
    out = []
    for e, c in per.items():
        ds = sorted(d for d, n in c.items() if n >= min_papers)
        if len(ds) >= min_diseases and cross[e] <= 1:
            out.append({"entity": e, "diseases": ds, "papers": {d: c[d] for d in ds}, "cross_trait_papers": cross[e]})
    out.sort(key=lambda x: (-len(x["diseases"]), -sum(x["papers"].values())))
    return out[:60]


EAST_ASIA_AD = "(Korea[ad] OR Japan[ad] OR China[ad] OR Taiwan[ad] OR \"Hong Kong\"[ad] OR Singapore[ad])"


def pubmed_check(key, entity, method=None, korea=False, y0=2016, y1=2026):
    """Free-text count: disease words AND entity name AND (method) AND (Korean affiliation)."""
    term = "((%s) OR %s) AND \"%s\"[tiab]" % (deep5.query(key), V.disease_text(key), name_of(entity).split(",")[0])
    if method: term += " AND " + V.PUBMED_METHOD[method]
    if korea: term += " AND Korea[ad]"
    return V.count(term, y0, y1)


def check_won(key, won, k_top):
    # MR is young and summary statistics are reused for years: count over 2010-2026, not the corpus window
    for x in won["g1"][:k_top]:
        x["pubmed_mr"] = pubmed_check(key, x["entity"], "mendelian_randomization", y0=2010)
        x["pubmed_cohort"] = pubmed_check(key, x["entity"], "cohort", y0=2010)
    for x in won["g2"][:k_top]:
        base = "((%s) OR %s) AND \"%s\"[tiab] AND (%s OR %s)" % (
            deep5.query(key), V.disease_text(key), name_of(x["entity"]).split(",")[0],
            V.PUBMED_METHOD["mendelian_randomization"], V.PUBMED_METHOD["gwas"])
        x["pubmed_genetic"] = V.count(base, 2010, 2026)
        x["pubmed_genetic_east_asia"] = V.count(base + " AND " + EAST_ASIA_AD, 2010, 2026)
    for x in won.get("g3", [])[:k_top]:
        if "pubmed_cross_trait" in x: continue
        x["pubmed_cross_trait"] = V.count('"%s"[tiab] AND ("genetic correlation"[tiab] OR "genomic SEM"[tiab] OR '
                                          '"cross-trait"[tiab] OR "shared genetic"[tiab] OR pleiotrop*[tiab])'
                                          % name_of(x["entity"]).split(",")[0], 2010, 2026)


def check_all(key, res, k_top):
    for x in res["region"]["candidates"][:k_top]:
        x["pubmed_all"] = pubmed_check(key, x["entity"]); x["pubmed_korea"] = pubmed_check(key, x["entity"], korea=True)
    for x in res["evidence"]["candidates"][:k_top]:
        x["pubmed_rct"] = pubmed_check(key, x["entity"], "rct")
        x["pubmed_mr"] = pubmed_check(key, x["entity"], "mendelian_randomization")
        x["pubmed_cohort"] = pubmed_check(key, x["entity"], "cohort")
    for x in res["trend"]["candidates"][:k_top]:
        x["pubmed_this"] = V.count("((%s) OR %s) AND %s" % (deep5.query(key), V.disease_text(key), V.PUBMED_METHOD[x["method"]]), 2016, 2026)


def run(keys, do_pubmed, k_top):
    all_rows = {k: scan(k) for k in deep5.DISEASES if (deep5.DATA / ("%s_abstracts.jsonl" % k)).exists()}
    tr = trend(all_rows)
    g3 = won_g3(all_rows)
    for k in keys:
        if k not in all_rows: print(k, "no corpus; skipped", flush=True); continue
        res = {"version": "deep5-angles-v3", "disease": k, "papers": len(all_rows[k]),
               "region": region(all_rows[k], k), "evidence": evidence(all_rows[k], k), "trend": tr[k],
               "won": {"g1": won_g1(all_rows[k], k), "g2": won_g2(all_rows[k], k),
                       "g3": [x for x in g3 if k in x["diseases"]]}}
        if do_pubmed: check_all(k, res, k_top); check_won(k, res["won"], k_top)
        d = deep5.OUT / k; d.mkdir(parents=True, exist_ok=True)
        (d / "angles.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        print(k, "region", len(res["region"]["candidates"]), "evidence", len(res["evidence"]["candidates"]),
              "trend", len(res["trend"]["candidates"]),
              "won g1/g2/g3", len(res["won"]["g1"]), len(res["won"]["g2"]), len(res["won"]["g3"]), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["all"])
    ap.add_argument("--only", choices=list(deep5.DISEASES))
    ap.add_argument("--no-pubmed", action="store_true", help="skip the PubMed reality checks")
    ap.add_argument("--check", type=int, default=15, help="top candidates per angle to check on PubMed")
    ap.add_argument("--data"); ap.add_argument("--out")
    a = ap.parse_args()
    if a.data: deep5.DATA = Path(a.data)
    if a.out: deep5.OUT = Path(a.out)
    run([a.only] if a.only else list(deep5.DISEASES), not a.no_pubmed, a.check)


if __name__ == "__main__":
    main()
