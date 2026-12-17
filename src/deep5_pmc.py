"""16: Europe PMC supplement for the deep5 corpus (run after `deep5.py collect`).

  python src/deep5_pmc.py meta              # citation counts and open-access flags, all papers
  python src/deep5_pmc.py fulltext          # open-access full text: discussion/limitations/future sections
                                            # (without meta: every PubMed PMCID, AWS dataset only, 8 parallel)
  python src/deep5_pmc.py analyze           # citations and full-text author gaps by facet
  python src/deep5_pmc.py all [--only HTN] [--data data/deep5_pilot --out research/icd/deep5_pilot]

Only articles Europe PMC marks open access (licensed for text mining) are downloaded in full.
Full-text JATS comes from the NIH NLM PMC Article Datasets on AWS (https://registry.opendata.aws/ncbi-pmc,
public S3, about 1 s per article); Europe PMC fullTextXML is the fallback when an article is not there.
Europe PMC has no off-peak window; requests are paced at about 5 per second.
Raw files stay in data/deep5/pmc/ (not committed); analyze writes research/icd/deep5/<KEY>/pmc_summary.json.
"""
import argparse, collections as C, gzip, json, re, statistics, sys, time
import http.client, urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import deep5  # noqa: E402
from icd_archive_gap_statements import statements, remaining  # noqa: E402

REST = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
IDS_PER_QUERY = 100
DELAY = 0.2
# Section titles where authors say what is still unknown.
KEEP = re.compile(r"discussion|limitation|strength|future|conclusion|implication|perspective|outlook|unanswered|gap", re.I)


def get(url, params=None, as_json=True):
    if params: url += "?" + urllib.parse.urlencode(params)
    for wait in (0, 5, 20, 60, 120):
        time.sleep(wait or DELAY)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "deep5-research/1.0"})
            with urllib.request.urlopen(req, timeout=120) as f:
                body = f.read()
            return json.loads(body) if as_json else body
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            last = e
        except (urllib.error.URLError, OSError, ValueError, http.client.HTTPException) as e:
            last = e
    raise RuntimeError("Europe PMC failed: %s" % last)


AWS = "https://pmc-oa-opendata.s3.amazonaws.com/"  # NIH NLM PMC Article Datasets on AWS (public, no key)


def s3_get(url):
    """One public S3 GET; None when the object is absent."""
    last = None
    for wait in (0, 3, 15, 60):
        time.sleep(wait)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "deep5-research/1.0"})
            with urllib.request.urlopen(req, timeout=60) as f:
                return f.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return None
            last = e
        except (urllib.error.URLError, OSError) as e:
            last = e
    raise RuntimeError("PMC AWS failed: %s" % last)


def aws_fulltext(pmcid):
    """Latest-version JATS of a PMC article from the AWS dataset (Open Access Subset and
    text-mining author manuscripts only), or None when the article is not in the dataset."""
    if not re.fullmatch(r"PMC\d+", pmcid or ""): return None
    listing = s3_get(AWS + "?" + urllib.parse.urlencode({"list-type": "2", "delimiter": "/", "prefix": pmcid + "."}))
    vers = [int(v) for v in re.findall(rb"<Prefix>" + pmcid.encode() + rb"\.(\d+)/</Prefix>", listing or b"")]
    if not vers: return None
    p = "%s.%d" % (pmcid, max(vers))
    return s3_get(AWS + p + "/" + p + ".xml")


def fetch_fulltext(pmcid):
    """(xml, source): AWS first (fast); Europe PMC fullTextXML as fallback."""
    xml = aws_fulltext(pmcid)
    if xml: return xml, "pmc_aws"
    xml = get(REST + "%s/fullTextXML" % pmcid, as_json=False)
    return (xml, "europepmc") if xml else (None, None)


def pmc_dir():
    d = deep5.DATA / "pmc"; d.mkdir(parents=True, exist_ok=True); return d


def corpus(key):
    return {r["pmid"]: r for r in deep5.read_records(deep5.DATA / ("%s_abstracts.jsonl" % key))}


def done_pmids(path, field="pmid"):
    return {r[field] for r in deep5.read_records(path)}


def meta(key):
    recs = corpus(key)
    out = pmc_dir() / ("%s_meta.jsonl" % key)
    todo = sorted(set(recs) - done_pmids(out), key=int)
    print(key, "meta: papers", len(recs), "to query", len(todo), flush=True)
    with open(out, "a", encoding="utf-8") as f:
        f.write("\n")
        for i in range(0, len(todo), IDS_PER_QUERY):
            batch = todo[i:i + IDS_PER_QUERY]
            q = "SRC:MED AND (%s)" % " OR ".join("EXT_ID:%s" % p for p in batch)
            try:
                d = get(REST + "search", {"query": q, "resultType": "lite", "format": "json", "pageSize": 1000})
            except RuntimeError as e:  # a server error after all retries: leave this batch for the next run
                print(key, "meta batch skipped:", e, flush=True); continue
            found = {}
            for x in (d or {}).get("resultList", {}).get("result", []):
                if x.get("pmid") in recs:
                    found[x["pmid"]] = {"pmid": x["pmid"], "pmcid": x.get("pmcid", ""), "cited": int(x.get("citedByCount") or 0),
                                        "oa": x.get("isOpenAccess") == "Y", "in_epmc": x.get("inEPMC") == "Y"}
            for p in batch:  # write a row for every queried PMID so a rerun skips it
                f.write(json.dumps(found.get(p, {"pmid": p, "pmcid": "", "cited": None, "oa": False, "in_epmc": False})) + "\n")
            f.flush()
            if (i // IDS_PER_QUERY) % 50 == 0: print(key, "meta", min(i + IDS_PER_QUERY, len(todo)), "/", len(todo), flush=True)


def jats_sections(xml):
    """[(title, text)] for top-level body sections whose title matches KEEP; nested sections are folded in."""
    root = ET.fromstring(xml)
    body = root.find(".//body")
    out = []
    if body is None: return out
    for sec in body.findall("sec"):
        title = "".join(sec.find("title").itertext()).strip() if sec.find("title") is not None else ""
        subs = [("".join(s.find("title").itertext()).strip() if s.find("title") is not None else "") for s in sec.iter("sec")]
        if KEEP.search(title) or any(KEEP.search(t) for t in subs):
            paras = [" ".join("".join(p.itertext()).split()) for p in sec.iter("p")]
            out.append((title, " ".join(paras)))
    return out


def _fetch_one(r, raw, aws_only):
    if aws_only:
        xml = aws_fulltext(r["pmcid"]); source = "pmc_aws" if xml else None
    else:
        xml, source = fetch_fulltext(r["pmcid"])
    secs = []
    if xml:
        with gzip.open(raw / ("%s.xml.gz" % r["pmcid"]), "wb") as g: g.write(xml)
        try: secs = jats_sections(xml)
        except ET.ParseError: secs = []
    return {"pmid": r["pmid"], "pmcid": r["pmcid"], "got": bool(xml), "source": source,
            "sections": [{"title": t, "text": x[:20000]} for t, x in secs]}


def fulltext(key, workers=8, aws_only=False):
    """Open-access full text. Uses Europe PMC's open-access flags when `meta` has run for this disease;
    otherwise every PubMed record with a PMCID is tried against the AWS PMC dataset, which holds only
    articles licensed for text mining (absent ones are skipped, no Europe PMC fallback)."""
    metaf = pmc_dir() / ("%s_meta.jsonl" % key)
    if metaf.exists() and not aws_only:
        rows, aws_only = [r for r in deep5.read_records(metaf) if r.get("oa") and r.get("pmcid")], False
    else:
        rows, aws_only = [{"pmid": r["pmid"], "pmcid": r["pmcid"]} for r in corpus(key).values() if r.get("pmcid")], True
    secf = pmc_dir() / ("%s_sections.jsonl" % key)
    have = done_pmids(secf)
    raw = pmc_dir() / "xml" / key; raw.mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if r["pmid"] not in have]
    print(key, "fulltext:", "PMCIDs from PubMed (AWS only)" if aws_only else "open access per Europe PMC",
          len(rows), "to fetch", len(todo), "workers", workers, flush=True)
    with open(secf, "a", encoding="utf-8") as f, ThreadPoolExecutor(workers) as pool:
        f.write("\n")
        for i0 in range(0, len(todo), 200):
            for i, row in enumerate(pool.map(lambda r: _fetch_one(r, raw, aws_only), todo[i0:i0 + 200]), i0):
                f.write(json.dumps(row, ensure_ascii=False) + "\n")
            f.flush()
            if (i0 // 200) % 10 == 0: print(key, "fulltext", min(i0 + 200, len(todo)), "/", len(todo), flush=True)


STRICT = re.compile(r"limitation|strength|future|unanswered|gap|research agenda|implications for research|further research", re.I)
BROAD = re.compile(r"discussion|conclusion", re.I)
OWN_OR_FUTURE = re.compile(r"\b(our|this|the present|the current) (study|analysis|findings|results|trial|work|cohort|data)\b|\bwe\b|"
                          r"\b(future|further|larger|longer|prospective|additional) (studies|research|work|trials|investigation)|"
                          r"\bremains? (unclear|unknown|to be)|\bwarrant", re.I)


def _title(sec):
    t = sec.find("title")
    return "".join(t.itertext()).strip() if t is not None else ""


def _paras(sec):
    return [" ".join("".join(p.itertext()).split()) for p in sec.iter("p")]


def gap_passages(xml):
    """Strict version of jats_sections for gap statements: whole limitation/future sections at any
    depth; for a discussion or conclusion with no such subsection, only its last three paragraphs
    (where limitations and next steps usually sit)."""
    body = ET.fromstring(xml).find(".//body")
    if body is None: return []
    out = []
    for sec in body.iter("sec"):
        if STRICT.search(_title(sec)): out += _paras(sec)
    for sec in body.findall("sec"):
        if BROAD.search(_title(sec)) and not any(STRICT.search(_title(x)) for x in sec.iter("sec")):
            out += _paras(sec)[-3:]
    return out


def fulltext_gaps(row, year, key=None, xml=None):
    """Author-stated remaining gaps from full text. With the raw XML, uses the strict passages and keeps
    only sentences about the authors' own study or a call for further work, and drops sentences
    naming conditions the disease definition excludes (e.g. pulmonary hypertension)."""
    texts = gap_passages(xml) if xml else [x["text"] for x in row["sections"]]
    rec = {"pmid": row["pmid"], "year": year, "abstract": [{"label": "CONCLUSIONS", "text": t} for t in texts]}
    found = [s for s in statements(rec) if remaining(s)]
    if xml:
        found = [s for s in found if OWN_OR_FUTURE.search(s["sentence"])]
    excl = deep5.DISEASES.get(key, {}).get("title_not", []) if key else []
    if excl:
        rx = re.compile(r"\b(%s)\b" % "|".join(map(re.escape, excl)), re.I)
        found = [s for s in found if not rx.search(s["sentence"])]
    abbr = deep5.DISEASES.get(key, {}).get("abbr_not", []) if key else []
    if abbr:
        rx = re.compile(r"\b(%s)\b" % "|".join(map(re.escape, abbr)))
        found = [s for s in found if not rx.search(s["sentence"])]
    return found


def raw_xml(key, pmcid):
    f = pmc_dir() / "xml" / key / ("%s.xml.gz" % pmcid)
    if not f.exists(): return None
    try:
        with gzip.open(f, "rb") as g: return g.read()
    except (OSError, EOFError): return None


GENERIC_CHEM = {"Biomarkers", "Blood Glucose", "Glycated Hemoglobin", "Insulin", "Creatinine", "Cholesterol", "Lipids",
                "Antihypertensive Agents", "Hypoglycemic Agents", "Antidepressive Agents", "RNA, Messenger", "Reactive Oxygen Species",
                "Cytokines", "Inflammation Mediators", "Water", "Sodium", "Potassium", "Glucose", "Triglycerides", "Albumins",
                "Hemoglobins", "Plant Extracts", "Proteins", "Biomarkers, Tumor", "Cholesterol, LDL", "Cholesterol, HDL"}
GENERIC_ASK = {"cohort", "cross_sectional", "narrative_review"}  # "larger prospective studies needed" says little


def analyze(key):
    recs = corpus(key)
    metas = {r["pmid"]: r for r in deep5.read_records(pmc_dir() / ("%s_meta.jsonl" % key))}
    secs = {r["pmid"]: r for r in deep5.read_records(pmc_dir() / ("%s_sections.jsonl" % key))}
    cites = C.defaultdict(list)
    ft = C.defaultdict(lambda: {"papers": 0, "with_gap": 0, "examples": []})
    n_ft = n_ft_gap = n_ab_gap = n_either = 0
    found_only_in_fulltext = []
    # one verdict per paper: full text when we have it, otherwise the abstract
    best = C.defaultdict(lambda: {"papers": 0, "with_gap": 0, "from_fulltext": 0, "examples": []})
    n_best = n_best_gap = 0
    demand = C.defaultdict(lambda: {"papers": 0, "examples": []})  # (facet, method authors ask for) -> papers

    # entity level: drugs/chemicals and major co-topics of the paper x method its authors ask for,
    # against how many papers in this disease already pair that entity with that method
    ent_demand = C.defaultdict(lambda: {"papers": 0, "examples": []})
    ent_supply = C.Counter()

    def entities_of(r, x):
        return {"chem:" + c for c in r.get("chemicals", []) if c not in GENERIC_CHEM} | {"topic:" + a for a in x}

    def add_demand(labels, gaps, pmid, year, source, ents=()):
        asked = set()
        for st in gaps:
            asked |= {m for m, rx in deep5.METHOD_RX.items() if rx.search(st["sentence"])}
        for e in ents:
            for m in asked:
                d = ent_demand[(e, m)]; d["papers"] += 1
                if len(d["examples"]) < 3:
                    sent = next(st["sentence"] for st in gaps if deep5.METHOD_RX[m].search(st["sentence"]))
                    d["examples"].append({"pmid": pmid, "year": year, "sentence": sent[:300]})
        for lab in labels:
            if lab == "all" or lab.startswith("m:"): continue
            for m in asked:
                e = demand[(lab, m)]; e["papers"] += 1
                if len(e["examples"]) < 4:
                    sent = next(st["sentence"] for st in gaps if deep5.METHOD_RX[m].search(st["sentence"]))
                    e["examples"].append({"pmid": pmid, "year": year, "source": source, "sentence": sent[:300]})
    for pmid, r in recs.items():
        q, x, p = deep5.facets(r, key); m = deep5.methods_of(r)
        labels = ["all"] + ["q:" + a for a in q] + ["m:" + a for a in m] + ["x:" + a for a in x] + ["p:" + a for a in p]
        ents = entities_of(r, x)
        for e in ents:
            for k2 in m: ent_supply[(e, k2)] += 1
        c = metas.get(pmid, {}).get("cited")
        yr = int(r["year"]) if r["year"].isdigit() else 0
        if c is not None and yr:
            for lab in labels: cites[lab].append(c / max(1, 2026 - yr))  # citations per year since publication
        s = secs.get(pmid)
        if not s or not s["sections"]:
            if r["abstract"]:
                ab = [st for st in statements(r) if remaining(st)]
                n_best += 1; n_best_gap += bool(ab)
                if ab: add_demand(labels, ab, pmid, r["year"], "abstract", ents)
                for lab in labels:
                    e = best[lab]; e["papers"] += 1; e["with_gap"] += bool(ab)
                    if ab and len(e["examples"]) < 6:
                        e["examples"].append({"pmid": pmid, "year": r["year"], "source": "abstract", "sentence": ab[0]["sentence"][:300]})
            continue
        n_ft += 1
        xml = raw_xml(key, s.get("pmcid", ""))
        try: g = fulltext_gaps(s, r["year"], key, xml)
        except ET.ParseError: g = fulltext_gaps(s, r["year"], key)
        n_ft_gap += bool(g)
        ab = [st for st in statements(r) if remaining(st)] if r["abstract"] else []
        n_ab_gap += bool(ab); n_either += bool(g or ab)
        if g and not ab and len(found_only_in_fulltext) < 25:
            found_only_in_fulltext.append({"pmid": pmid, "year": r["year"], "sentence": g[0]["sentence"][:300]})
        n_best += 1; n_best_gap += bool(g)
        if g: add_demand(labels, g, pmid, r["year"], "fulltext", ents)
        for lab in labels:
            e = best[lab]; e["papers"] += 1; e["with_gap"] += bool(g); e["from_fulltext"] += 1
            if g and len(e["examples"]) < 6:
                e["examples"].append({"pmid": pmid, "year": r["year"], "source": "fulltext", "sentence": g[0]["sentence"][:300]})
        for lab in labels:
            e = ft[lab]; e["papers"] += 1; e["with_gap"] += bool(g)
            if g and len(e["examples"]) < 6:
                e["examples"].append({"pmid": pmid, "year": r["year"], "sentence": g[0]["sentence"][:300]})
    base = n_ft_gap / n_ft if n_ft else 0
    cite_rows = sorted(({"facet": k, "papers": len(v), "median_cites_per_year": round(statistics.median(v), 2)}
                        for k, v in cites.items() if len(v) >= 50), key=lambda z: -z["median_cites_per_year"])
    gap_rows = []
    for k, e in ft.items():
        if e["papers"] >= 30:
            sh = e["with_gap"] / e["papers"]
            gap_rows.append({"facet": k, "papers": e["papers"], "with_gap": e["with_gap"], "share": round(sh, 3),
                             "vs_disease": round(sh / base, 2) if base else None, "examples": e["examples"]})
    gap_rows.sort(key=lambda z: -z["share"])
    bbase = n_best_gap / n_best if n_best else 0
    best_rows = []
    for k, e in best.items():
        if e["papers"] >= 50:
            sh = e["with_gap"] / e["papers"]
            best_rows.append({"facet": k, "papers": e["papers"], "with_gap": e["with_gap"], "share": round(sh, 3),
                              "vs_disease": round(sh / bbase, 2) if bbase else None,
                              # full text finds more gaps, so a facet with more open access reads higher
                              "fulltext_share": round(e["from_fulltext"] / e["papers"], 3), "examples": e["examples"]})
    best_rows.sort(key=lambda z: -z["share"])
    res = {"version": "deep5-pmc-v5", "disease": key, "papers": len(recs), "with_meta": len(metas),
           "open_access": sum(1 for r in metas.values() if r.get("oa")), "with_fulltext_sections": n_ft,
           "fulltext_gap_share": round(base, 3),
           # same open-access papers, abstract only vs discussion/limitations sections
           "abstract_vs_fulltext": {"papers": n_ft, "gap_in_abstract": n_ab_gap, "gap_in_fulltext": n_ft_gap,
                                    "gap_in_either": n_either, "fulltext_only_examples": found_only_in_fulltext}, 
           "best_available": {"papers": n_best, "with_gap": n_best_gap, "share": round(bbase, 3)},
           "best_available_gap_by_facet": best_rows[:150],
           # what authors say should be done next: facet x method named in their gap sentences
           # asked for by >= 5 papers, ranked by asks per existing paper with that entity x method
           "entity_demand_vs_supply": sorted(({"entity": e, "method": m2, "asking": d["papers"], "existing": ent_supply[(e, m2)],
                                               "asks_per_existing": round(d["papers"] / max(1, ent_supply[(e, m2)]), 2),
                                               "examples": d["examples"]}
                                              for (e, m2), d in ent_demand.items() if d["papers"] >= 5 and m2 not in GENERIC_ASK),
                                             key=lambda z: (-z["asks_per_existing"], -z["asking"]))[:200],
           "author_demand": sorted(({"facet": f, "method": m, "papers": e["papers"], "examples": e["examples"]}
                                    for (f, m), e in demand.items() if e["papers"] >= 3), key=lambda z: -z["papers"])[:400], "citations_by_facet": cite_rows[:200], "fulltext_gap_by_facet": gap_rows[:150]}
    d = deep5.OUT / key; d.mkdir(parents=True, exist_ok=True)
    (d / "pmc_summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(key, "papers", len(recs), "meta", len(metas), "oa", res["open_access"], "fulltext", n_ft, "gap share", res["fulltext_gap_share"], flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["meta", "fulltext", "analyze", "all"])
    ap.add_argument("--only", choices=list(deep5.DISEASES))
    ap.add_argument("--aws-only", action="store_true",
                    help="full text for every PubMed PMCID from the AWS dataset, ignoring meta (lets meta and fulltext run side by side)")
    ap.add_argument("--workers", type=int, default=8, help="parallel full-text downloads (AWS S3)")
    ap.add_argument("--data", help="PubMed corpus folder (default data/deep5), e.g. a pilot folder")
    ap.add_argument("--out", help="summary folder (default research/icd/deep5)")
    a = ap.parse_args()
    if a.data: deep5.DATA = Path(a.data)
    if a.out: deep5.OUT = Path(a.out)
    for k in [a.only] if a.only else list(deep5.DISEASES):
        if not (deep5.DATA / ("%s_abstracts.jsonl" % k)).exists():
            print(k, "no PubMed corpus yet; skipped", flush=True); continue
        if a.step in ("meta", "all"): meta(k)
        if a.step in ("fulltext", "all"): fulltext(k, a.workers, a.aws_only)
        if a.step in ("analyze", "all"): analyze(k)


if __name__ == "__main__":
    main()
