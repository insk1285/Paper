"""15: whole-literature review of five common diseases, run on a local PC.

  python src/deep5.py collect            # PubMed 2016-2026, all abstracts, resumable
  python src/deep5.py analyze            # topic x method maps, author-stated gaps, then compare
  python src/deep5.py compare            # holes against the other four diseases only
  python src/deep5.py collect --only T2D # one disease

Collection waits for NCBI's off-peak window (weekends, or 21:00-05:00 US Eastern)
unless --now is given. Set NCBI_API_KEY (optional, 10 req/s) and NCBI_EMAIL.
Raw records stay in data/deep5/*.jsonl (not committed). analyze writes small summary
files to research/icd/deep5/ that can be committed.
"""
import argparse, collections as C, datetime as dt, gzip, json, os, re, sys, time
import http.client, urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
try:
    from zoneinfo import ZoneInfo
    ZoneInfo("America/New_York")
except Exception:  # Windows without the tzdata package
    ZoneInfo = None

sys.path.insert(0, str(Path(__file__).resolve().parent))
from icd_archive_gap_statements import statements, remaining  # noqa: E402

VERSION = "deep5-v5"
DISEASES = {
    "HTN": {"label": "Hypertension", "icd": "I10-I15", "mesh": ["Hypertension"],
            "title": ["hypertension", "hypertensive", "blood pressure"],
            "title_not": ["pulmonary", "portal", "intracranial", "ocular", "intraocular"],
            "abbr_not": ["PH", "PAH", "CTEPH", "IIH", "IOP", "ICP"]},  # case-sensitive, full-text filter only
    "T2D": {"label": "Type 2 diabetes", "icd": "E11", "mesh": ["Diabetes Mellitus, Type 2"],
            "title": ["type 2 diabetes", "type 2 diabetic", "T2DM", "T2D"]},
    "CKD": {"label": "Chronic kidney disease", "icd": "N18", "mesh": ["Renal Insufficiency, Chronic"],
            "family": ["Kidney Failure, Chronic"],
            "title": ["chronic kidney disease", "CKD", "end-stage kidney disease", "end-stage renal disease", "ESKD", "ESRD"]},
    "OA": {"label": "Osteoarthritis", "icd": "M15-M19", "mesh": ["Osteoarthritis"], "title": ["osteoarthritis"]},
    "DEP": {"label": "Depressive disorder", "icd": "F32-F33", "mesh": ["Depressive Disorder"],
            "family": ["Depression, Postpartum", "Dysthymic Disorder", "Seasonal Affective Disorder"],
            # indexers often file depressive-disorder papers under the symptom heading; use its
            # subheadings only when the paper has no disorder heading
            "qual_from": ["Depression"],
            "title": ["major depressive disorder", "major depression", "depressive disorder", "postpartum depression",
                      "treatment-resistant depression", "dysthymia"]},
}
YEARS = range(2016, 2027)  # 2026 is nearly complete (collected Dec 2026); recent papers often lack MeSH, title words catch them
MONTHS = list(range(1, 13))
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATA = Path("data/deep5")
OUT = Path("research/icd/deep5")
BATCH = 200

METHODS = {
    "meta_analysis": r"meta-analys|systematic review|umbrella review",
    "rct": r"randomi[sz]ed,? (double-blind,? |placebo-controlled,? |controlled |clinical )*trial",
    "cohort": r"\bcohort\b|prospective|longitudinal",
    "case_control": r"case-control|case control",
    "cross_sectional": r"cross-sectional|survey",
    "gwas": r"genome-wide association|\bGWAS\b",
    "mendelian_randomization": r"mendelian randomi",
    "transcriptomics": r"transcriptom|RNA-seq|RNA sequencing|microarray|gene expression profil",
    "proteomics": r"proteom",
    "metabolomics": r"metabolom|lipidom",
    "single_cell": r"single[- ]cell|scRNA|snRNA|single[- ]nucleus",
    "spatial": r"spatial transcriptom|spatial omic|spatially resolved",
    "microbiome": r"microbiom|microbiota|16S rRNA|metagenom",
    "epigenetics": r"DNA methylation|epigenom|EWAS|methylome",
    "multiomics": r"multi-?omic|integrative omic",
    "machine_learning": r"machine learning|deep learning|artificial intelligence|neural network|random forest",
    "imaging": r"\bMRI\b|magnetic resonance|computed tomography|\bPET\b|ultraso",
    "animal_model": r"\bmice\b|\bmouse\b|\brats?\b|murine|animal model",
    "in_vitro": r"in vitro|cell line|cultured cells",
    "qualitative": r"qualitative|semi-structured interview|focus group",
    "economic": r"cost-effective|economic evaluation|cost-utility",
    "digital_health": r"mHealth|mobile health|telemedicine|telehealth|smartphone|wearable|digital (health|intervention|therapeutic)",
    "pharmacoepi": r"target trial emulation|new-user|active comparator|pharmacoepidemiolog",
}
METHOD_RX = {k: re.compile(v, re.I) for k, v in METHODS.items()}
PTYPE_METHOD = {"Meta-Analysis": "meta_analysis", "Systematic Review": "meta_analysis",
                "Randomized Controlled Trial": "rct"}
POPULATION = {"child": {"Child", "Child, Preschool", "Infant", "Adolescent"}, "older": {"Aged", "Aged, 80 and over"},
              "pregnancy": {"Pregnancy"}}


# ---------------- collection ----------------

def eastern(now=None):
    """Current US Eastern time; falls back to the US DST rule if no tz database."""
    now = now or dt.datetime.now(dt.timezone.utc)
    if ZoneInfo is not None:
        return now.astimezone(ZoneInfo("America/New_York"))
    u = now.astimezone(dt.timezone.utc).replace(tzinfo=None)
    y = u.year
    mar = dt.datetime(y, 3, 8) + dt.timedelta(days=(6 - dt.datetime(y, 3, 8).weekday()) % 7)  # 2nd Sunday of March
    nov = dt.datetime(y, 11, 1) + dt.timedelta(days=(6 - dt.datetime(y, 11, 1).weekday()) % 7)  # 1st Sunday of November
    dst = mar + dt.timedelta(hours=7) <= u < nov + dt.timedelta(hours=6)
    return u - dt.timedelta(hours=4 if dst else 5)


def in_window(now=None):
    n = eastern(now)
    return n.weekday() >= 5 or n.hour >= 21 or n.hour < 5


def wait_for_window():
    while not in_window():
        print(time.strftime("%H:%M"), "waiting for NCBI off-peak window (21:00-05:00 US Eastern = 11:00-19:00 KST); next check in 10 min", flush=True)
        time.sleep(600)


def call(endpoint, data):
    data = dict(data, tool="deep5_review")
    if os.environ.get("NCBI_API_KEY"): data["api_key"] = os.environ["NCBI_API_KEY"]
    if os.environ.get("NCBI_EMAIL"): data["email"] = os.environ["NCBI_EMAIL"]
    body = urllib.parse.urlencode(data).encode()
    delay = 0.12 if os.environ.get("NCBI_API_KEY") else 0.4
    last = None
    for wait in (delay, 5, 20, 60, 120):
        time.sleep(wait)
        try:
            req = urllib.request.Request(EUTILS + endpoint, data=body, headers={"User-Agent": "deep5-review/1.0"})
            with urllib.request.urlopen(req, timeout=180) as f:
                return f.read()
        except (urllib.error.URLError, OSError, http.client.HTTPException) as e:  # IncompleteRead on large efetch
            last = e
    raise RuntimeError("NCBI request failed: %s" % last)


def query(key):
    """All MeSH-indexed papers, plus papers naming the disease in the title that MeSH misses
    (mostly not yet indexed or outside MEDLINE)."""
    d = DISEASES[key]
    q = " OR ".join('"%s"[mh]' % m for m in d["mesh"])
    if d.get("title"):
        t = "(%s)" % " OR ".join('"%s"[ti]' % w for w in d["title"])
        if d.get("title_not"): t = "(%s NOT (%s))" % (t, " OR ".join('"%s"[ti]' % w for w in d["title_not"]))
        q = "(%s) OR %s" % (q, t)
    return q


def month_ids(key, y, m):
    end = (dt.date(y + (m == 12), m % 12 + 1, 1) - dt.timedelta(days=1)).day
    d = json.loads(call("esearch.fcgi", {"db": "pubmed", "term": query(key), "retmode": "json", "retmax": 10000,
                                          "datetype": "pdat", "mindate": "%d/%02d/01" % (y, m), "maxdate": "%d/%02d/%02d" % (y, m, end)}))
    r = d["esearchresult"]
    if int(r["count"]) > 10000: raise RuntimeError("month over 10k: %s %d-%d" % (key, y, m))
    return r["idlist"]


def text(el):
    return "".join(el.itertext()).strip() if el is not None else ""


def parse(xml):
    out = []
    for art in ET.fromstring(xml).iter("PubmedArticle"):
        mesh = []
        auths = art.findall(".//AuthorList/Author")
        for h in art.findall(".//MeshHeadingList/MeshHeading"):
            d = h.find("DescriptorName")
            quals = [(q.text, q.get("MajorTopicYN") == "Y") for q in h.findall("QualifierName")]
            mesh.append({"d": d.text, "major": d.get("MajorTopicYN") == "Y" or any(m for _, m in quals), "q": [q for q, _ in quals]})
        out.append({
            "pmid": art.findtext(".//MedlineCitation/PMID"),
            "year": art.findtext(".//JournalIssue/PubDate/Year") or (art.findtext(".//JournalIssue/PubDate/MedlineDate") or "")[:4],
            "journal": art.findtext(".//Journal/ISOAbbreviation") or "",
            "title": text(art.find(".//ArticleTitle")),
            "abstract": [{"label": (a.get("NlmCategory") or a.get("Label") or "").upper(), "text": text(a)}
                         for a in art.findall(".//Abstract/AbstractText")],
            "publication_types": [p.text for p in art.findall(".//PublicationTypeList/PublicationType") if p.text],
            "mesh": mesh,
            "keywords": [k.text for k in art.findall(".//KeywordList/Keyword") if k.text],
            # kept so later questions (which countries, which drugs, who funds) need no second download
            "doi": art.findtext(".//PubmedData/ArticleIdList/ArticleId[@IdType='doi']") or "",
            "pmcid": art.findtext(".//PubmedData/ArticleIdList/ArticleId[@IdType='pmc']") or "",
            "language": [l.text for l in art.findall(".//Article/Language") if l.text],
            "journal_country": art.findtext(".//MedlineJournalInfo/Country") or "",
            "n_authors": len(auths),
            "affiliations": [text(a.find("AffiliationInfo/Affiliation"))[:300] for a in (auths[:1] + auths[-1:] if len(auths) > 1 else auths)],
            "chemicals": [c.text for c in art.findall(".//ChemicalList/Chemical/NameOfSubstance") if c.text],
            "grants": [{"agency": g.findtext("Agency") or "", "country": g.findtext("Country") or ""}
                       for g in art.findall(".//GrantList/Grant")][:20],
        })
    return out


def read_records(path):
    """Yield parsed lines; skips blank or half-written lines from interrupted runs."""
    if not Path(path).exists(): return
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line: continue
            try: yield json.loads(line)
            except json.JSONDecodeError: continue


def fetch_batch(pmids, tries=4):
    """efetch one batch and parse it; NCBI sometimes answers 200 with truncated XML, so fetch again."""
    for k in range(tries):
        xml = call("efetch.fcgi", {"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
        try:
            return xml, list(parse(xml))
        except ET.ParseError as e:
            print("truncated efetch (%s), retry %d" % (e, k + 1), flush=True)
            time.sleep(10 * (k + 1))
    raise RuntimeError("efetch kept returning truncated XML for %s..." % pmids[0])


def collect(key, now=False):
    DATA.mkdir(parents=True, exist_ok=True)
    idf, absf = DATA / ("%s_ids.json" % key), DATA / ("%s_abstracts.jsonl" % key)
    ids = json.loads(idf.read_text(encoding="utf-8")) if idf.exists() else {}
    for y in YEARS:
        for m in MONTHS:
            tag = "%d-%02d" % (y, m)
            if tag in ids: continue
            if not now: wait_for_window()
            ids[tag] = month_ids(key, y, m)
            idf.write_text(json.dumps(ids), encoding="utf-8")
        print(key, y, sum(len(ids["%d-%02d" % (y, m)]) for m in MONTHS), "ids", flush=True)
    allids = sorted({p for v in ids.values() for p in v}, key=int)
    done = {r["pmid"] for r in read_records(absf)}
    todo = [p for p in allids if p not in done]
    print(key, "ids", len(allids), "already", len(done), "to fetch", len(todo), flush=True)
    with open(absf, "a", encoding="utf-8") as f:
        f.write("\n")  # close any line cut off by an interrupted run
        for i in range(0, len(todo), BATCH):
            if not now: wait_for_window()
            xml, recs = fetch_batch(todo[i:i + BATCH])
            raw = DATA / "raw" / key; raw.mkdir(parents=True, exist_ok=True)  # full XML: any later field without re-download
            with gzip.open(raw / ("%s.xml.gz" % todo[i]), "wb") as g: g.write(xml if isinstance(xml, bytes) else xml.encode("utf-8"))
            for r in recs:
                f.write(json.dumps(r, ensure_ascii=False) + "\n")
            f.flush()
            if (i // BATCH) % 25 == 0: print(key, "fetched", min(i + BATCH, len(todo)), "/", len(todo), flush=True)
    return len(allids)


# ---------------- analysis ----------------

def methods_of(r):
    blob = r["title"] + " " + " ".join(p["text"] for p in r["abstract"]) + " " + " ".join(r.get("keywords", []))
    ms = {k for k, rx in METHOD_RX.items() if rx.search(blob)}
    ms |= {PTYPE_METHOD[p] for p in r["publication_types"] if p in PTYPE_METHOD}
    heads = {h["d"] for h in r["mesh"]}
    if "Animals" in heads and "Humans" not in heads: ms.add("animal_model")
    if "Review" in r["publication_types"] and not ms: ms.add("narrative_review")
    return ms


def facets(r, key):
    roots = DISEASES[key]["mesh"]; fam = set(DISEASES[key].get("family", []))
    near = set(DISEASES[key].get("qual_from", []))
    quals, near_quals, context = set(), set(), set()
    for h in r["mesh"]:
        if h["d"] in fam or any(h["d"] == m or h["d"].startswith(m + ",") for m in roots): quals.update(h["q"])
        elif h["d"] in near: near_quals.update(h["q"])
        elif h["major"] and h["d"] not in ("Humans", "Animals"): context.add(h["d"])
    if not quals: quals = near_quals
    heads = {h["d"] for h in r["mesh"]}
    pops = {p for p, s in POPULATION.items() if heads & s}
    return quals, context, pops


# Subheadings for papers PubMed has not indexed yet (no MeSH at all): a coarse reading of the
# title and abstract, so recent and non-MEDLINE papers still land in the subheading rows.
TEXT_QUALS = {
    "drug therapy": r"\b(drug|medication|pharmacotherap|inhibitor|agonist|antagonist|dose|doses|dosing)\b",
    "therapy": r"\b(treatment|therapy|therapies|intervention|management)\b",
    "diagnosis": r"\b(diagnos\w*|screening|detection|biomarkers?|prediction model|predictive model)\b",
    "epidemiology": r"\b(prevalence|incidence|epidemiolog\w*|risk factors?|burden)\b",
    "genetics": r"\b(genetic|genes?|polymorphisms?|variants?|heritab\w*|genome)\b",
    "mortality": r"\b(mortality|death|survival)\b",
    "prevention & control": r"\b(prevent\w*|prophyla\w*)\b",
    "physiopathology": r"\b(pathophysiolog\w*|mechanisms?|pathogenesis)\b",
    "complications": r"\b(complications?|comorbid\w*)\b",
    "surgery": r"\b(surg\w*|arthroplasty|operative|transplant\w*)\b",
    "psychology": r"\b(psycholog\w*|quality of life|stigma|coping)\b",
    "economics": r"\b(cost|costs|economic\w*)\b",
    "nursing": r"\bnurs\w*",
}
TEXT_QUALS_RX = {k: re.compile(v, re.I) for k, v in TEXT_QUALS.items()}


def text_quals(r):
    blob = r["title"] + " " + " ".join(p["text"] for p in r["abstract"])
    return {k for k, rx in TEXT_QUALS_RX.items() if rx.search(blob)}


# Row x method pairs that cannot be research gaps: the row is human-only (care, services, devices,
# psychotherapy) and the method studies animals or cells; the row is an animal model and the method
# needs patients; or the row is itself a method or not about human disease at all.
NONHUMAN_METHODS = {"animal_model", "in_vitro"}
HUMAN_ONLY_METHODS = {"rct", "cohort", "case_control", "cross_sectional", "qualitative", "economic",
                      "digital_health", "pharmacoepi", "mendelian_randomization", "gwas", "meta_analysis"}
HUMAN_ONLY_ROWS = {
    "nursing", "economics", "ethnology", "epidemiology", "psychology", "statistics & numerical data",
    "organization & administration", "rehabilitation", "legislation & jurisprudence", "education",
    "Primary Health Care", "Telemedicine", "Self-Management", "Self Care", "Quality of Life", "Robotic Surgical Procedures",
    "Cognitive Behavioral Therapy", "Psychotherapy", "Suicidal Ideation", "Suicide", "Suicide, Attempted",
    "Exercise Therapy", "Patient Education as Topic", "Health Knowledge, Attitudes, Practice", "Medication Adherence",
    "Socioeconomic Factors", "Health Services Accessibility", "Renal Dialysis", "Kidney Transplantation",
    "Physical Therapy Modalities", "Mindfulness", "Antidepressive Agents, Second-Generation"}
HUMAN_ONLY_PREFIX = ("Arthroplasty", "Knee Prosthesis", "Hip Prosthesis", "Prosthesis")
ANIMAL_ONLY_ROWS = {"Diabetes Mellitus, Experimental", "Disease Models, Animal", "Hypertension, Experimental",
                    "Arthritis, Experimental"}
EXCLUDED_ROWS = {"veterinary", "Machine Learning", "Deep Learning", "Artificial Intelligence", "Magnetic Resonance Imaging",
                 "Tomography, X-Ray Computed", "Mendelian Randomization Analysis", "Genome-Wide Association Study",
                 "Gene Expression Profiling", "Transcriptome", "Proteomics", "Metabolomics", "Single-Cell Analysis",
                 "Sequence Analysis, RNA", "Cohort Studies", "Cross-Sectional Studies", "Retrospective Studies",
                 "Prospective Studies", "Case-Control Studies", "Surveys and Questionnaires", "Meta-Analysis as Topic",
                 "Randomized Controlled Trials as Topic", "Systematic Reviews as Topic", "Gastrointestinal Microbiome",
                 "Microbiota"}


def plausible(row, method):
    if row in EXCLUDED_ROWS: return False
    if (row in HUMAN_ONLY_ROWS or row.startswith(HUMAN_ONLY_PREFIX)) and method in NONHUMAN_METHODS: return False
    if row in ANIMAL_ONLY_ROWS and method in HUMAN_ONLY_METHODS: return False
    return True


def cell_gaps(rows, cols, n, min_expected=None, max_ratio=0.25):
    if min_expected is None: min_expected = 10.0 if n >= 5000 else 3.0
    out = []
    rt = C.Counter(); ct = C.Counter(); obs = C.Counter()
    for rr, cc in zip(rows, cols):
        for a in rr: rt[a] += 1
        for b in cc: ct[b] += 1
        for a in rr:
            for b in cc: obs[(a, b)] += 1
    for a in rt:
        for b in ct:
            e = rt[a] * ct[b] / n
            if e >= min_expected and plausible(a, b):
                o = obs[(a, b)]
                out.append({"row": a, "method": b, "observed": o, "expected": round(e, 1), "ratio": round(o / e, 3)})
    holes = sorted([x for x in out if x["ratio"] <= max_ratio], key=lambda x: (x["ratio"], -x["expected"]))
    return holes, rt, ct


NONHUMAN = {"animal_model", "in_vitro", "narrative_review"}


def matrix(rows, cols):
    """{row: {"_n": papers in row, method: papers}} for committing and cross-disease comparison."""
    out = C.defaultdict(C.Counter)
    for rr, cc in zip(rows, cols):
        for a in rr:
            out[a]["_n"] += 1
            for b in cc: out[a][b] += 1
    return {a: dict(c) for a, c in out.items()}


def compare_matrices(mats, min_expected=5.0, max_ratio=0.25, min_other=5):
    """Holes against the other diseases: row r x method m is thin in disease d when the other
    diseases, pooled, use m for r far more often. Pairs that are rare everywhere (e.g. epidemiology
    x animal model) drop out, which the within-disease test cannot do."""
    out = {}
    for d, M in mats.items():
        holes = []
        for r, cnt in M.items():
            on = sum(mats[o].get(r, {}).get("_n", 0) for o in mats if o != d)
            if not on: continue
            for m in METHODS:
                if not plausible(r, m): continue
                om = sum(mats[o].get(r, {}).get(m, 0) for o in mats if o != d)
                if om < min_other: continue
                e = cnt["_n"] * om / on
                if e < min_expected: continue
                o = cnt.get(m, 0)
                if o / e <= max_ratio:
                    holes.append({"row": r, "method": m, "observed": o, "expected": round(e, 1), "ratio": round(o / e, 3),
                                  "papers_in_row": cnt["_n"], "other_rate": round(om / on, 3)})
        out[d] = sorted(holes, key=lambda x: (x["ratio"], -x["expected"]))
    return out


def compare():
    mats = {"subheading": {}, "context": {}}
    for k in DISEASES:
        f = OUT / k / "summary.json"
        if not f.exists(): continue
        s = json.loads(f.read_text(encoding="utf-8"))
        if "matrix_subheading_x_method" not in s: raise SystemExit("%s summary predates v2; rerun analyze" % k)
        mats["subheading"][k] = s["matrix_subheading_x_method"]; mats["context"][k] = s["matrix_context_x_method"]
    if len(mats["subheading"]) < 2: raise SystemExit("need at least two analyzed diseases")
    res = {"version": VERSION, "diseases": sorted(mats["subheading"]),
           "holes_subheading_vs_others": compare_matrices(mats["subheading"]),
           "holes_context_vs_others": compare_matrices(mats["context"])}
    (OUT / "compare.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    for k in res["diseases"]:
        print(k, "cross-disease holes", len(res["holes_subheading_vs_others"][k]), len(res["holes_context_vs_others"][k]), flush=True)
    return res


def analyze(key):
    absf = DATA / ("%s_abstracts.jsonl" % key)
    seen = set()
    Q, X, P, M = [], [], [], []
    gap_by = C.defaultdict(lambda: {"papers": 0, "with_gap": 0, "examples": []})
    meth_year = C.Counter()
    with_abs = with_gap = mesh_hit = text_q = 0
    roots = DISEASES[key]["mesh"]; fam = set(DISEASES[key].get("family", []))
    for r in read_records(absf):  # streamed: the full corpus never sits in memory
        if r["pmid"] in seen: continue
        seen.add(r["pmid"])
        mesh_hit += any(h["d"] in fam or any(h["d"] == m or h["d"].startswith(m + ",") for m in roots) for h in r["mesh"])
        q, x, p = facets(r, key); m = methods_of(r)
        if not r["mesh"]:  # not indexed yet: read subheadings from the text
            q = text_quals(r); text_q += bool(q)
        Q.append(q); X.append(x); P.append(p); M.append(m)
        yr = int(r["year"]) if r["year"].isdigit() else 0
        for k in m: meth_year[(k, "2016_2020" if yr <= 2020 else "2021_2025")] += 1
        if not r["abstract"]: continue
        with_abs += 1
        rem = [s for s in statements(r) if remaining(s)]
        with_gap += bool(rem)
        for lab in ["q:" + a for a in q] + ["x:" + a for a in x] + ["m:" + a for a in m] + ["p:" + a for a in p]:
            g = gap_by[lab]; g["papers"] += 1; g["with_gap"] += bool(rem)
            if rem and len(g["examples"]) < 6:
                g["examples"].append({"pmid": r["pmid"], "year": r["year"], "sentence": rem[0]["sentence"][:300]})
    n = len(seen)
    if not n: raise SystemExit("no records for %s; run collect first" % key)
    top_ctx = {a for a, _ in C.Counter(a for x in X for a in x).most_common(60)}
    Xf = [x & top_ctx for x in X]
    hq, rq, cm = cell_gaps(Q, M, n)
    hx, rx, _ = cell_gaps(Xf, M, n)
    hp, rp, _ = cell_gaps(P, [m - NONHUMAN for m in M], n)  # age/pregnancy tags only mean something for human studies
    base = with_gap / with_abs if with_abs else 0
    gaps = []
    for lab, g in gap_by.items():
        if g["papers"] >= 50:
            share = g["with_gap"] / g["papers"]
            gaps.append({"facet": lab, "papers": g["papers"], "with_gap": g["with_gap"], "share": round(share, 3),
                         "vs_disease": round(share / base, 2) if base else None, "examples": g["examples"]})
    gaps.sort(key=lambda g: -g["share"])
    growth = []
    for k in METHODS:
        a, b = meth_year[(k, "2016_2020")], meth_year[(k, "2021_2025")]
        growth.append({"method": k, "2016_2020": a, "2021_2025": b, "fold": round(b / a, 2) if a else None})
    res = {"version": VERSION, "disease": key, **DISEASES[key], "papers": n, "papers_by_disease_mesh": mesh_hit,
           "papers_by_title_only": n - mesh_hit, "papers_subheadings_from_text": text_q, "with_abstract": with_abs,
           "papers_with_remaining_gap": with_gap, "remaining_gap_share": round(base, 3),
           "methods": dict(cm.most_common()), "subheadings": dict(rq.most_common()), "contexts": dict(rx.most_common()),
           "populations": dict(rp.most_common()), "method_growth": growth,
           "holes_subheading_x_method": hq[:80], "holes_context_x_method": hx[:80], "holes_population_x_method": hp,
           "author_gap_by_facet": gaps[:120],
           "matrix_subheading_x_method": matrix(Q, M), "matrix_context_x_method": matrix(Xf, M)}
    d = OUT / key; d.mkdir(parents=True, exist_ok=True)
    (d / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(key, "papers", n, "abstract", with_abs, "gap share", round(base, 3),
          "holes", len(hq), len(hx), len(hp), flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["collect", "analyze", "compare", "all"])
    ap.add_argument("--only", choices=list(DISEASES))
    ap.add_argument("--years", help="e.g. 2023-2025: collect only these years (same data folder; later runs skip what is done)")
    ap.add_argument("--now", action="store_true", help="do not wait for the NCBI off-peak window")
    ap.add_argument("--pilot", action="store_true",
                    help="2025 sample per disease into data/deep5_pilot and research/icd/deep5_pilot; runs at once")
    ap.add_argument("--pilot-months", type=int, default=1, choices=range(1, 13),
                    help="with --pilot: months 1..N of 2025 (default 1; 12 = the whole year, about 250 requests)")
    a = ap.parse_args()
    global DATA, OUT, YEARS, MONTHS
    if a.pilot:
        DATA, OUT, YEARS, MONTHS, a.now = Path("data/deep5_pilot"), Path("research/icd/deep5_pilot"), range(2025, 2026), list(range(1, a.pilot_months + 1)), True
    if a.years:
        y0, _, y1 = a.years.partition("-"); YEARS = range(int(y0), int(y1 or y0) + 1)
    keys = [a.only] if a.only else list(DISEASES)
    for k in keys:
        if a.step in ("collect", "all"): collect(k, a.now)
        if a.step in ("analyze", "all"): analyze(k)
    if a.step in ("analyze", "all"):
        idx = {k: json.loads((OUT / k / "summary.json").read_text(encoding="utf-8"))["papers"] for k in DISEASES if (OUT / k / "summary.json").exists()}
        (OUT / "index.json").write_text(json.dumps({"version": VERSION, "papers": idx}, indent=1) + "\n", encoding="utf-8")
        if not a.only and len(idx) >= 2: compare()
    if a.step == "compare": compare()


if __name__ == "__main__":
    main()
