"""G6: sensitivity of ICD-category research-volume ranks to the query mapping method.

Methods compared on the same ICD-10 2019 disease categories and date window:
  A  label_tiab  - legacy WHO label phrase in title/abstract (baseline screen)
  B  mesh        - crosswalk MeSH descriptor(s), exploded [MeSH Terms]
  C  union       - A OR B
The offline step uses committed evidence only. The live step re-queries all
three methods in one run so the window and index date are identical.
Counts are search hits, not validated disease literature or novelty.
"""
import argparse, collections as C, csv, hashlib, json, math, re
from pathlib import Path

VERSION = "icd-mapping-sensitivity-v1"
WINDOW = ("2021/01/01", "2025/12/31")
METHODS = ("label_tiab", "mesh", "union")
COUNTS = "48265583773/full-icd-results/icd_pubmed_counts.csv"
REVIEW = "48281236248/baseline-audit/baseline_query_review.csv"
CROSSWALK = "48264663303/icd-ontology-crosswalk/results/ontology_crosswalk.json"
LEXICAL = "48264663303/icd-ontology-crosswalk/out/lexical/mesh_candidates.json"
RESIDUAL = re.compile(r"\b(other|unspecified|not elsewhere classified|without mention|NEC)\b", re.I)


def sha(text): return hashlib.sha256(text.encode("utf-8")).hexdigest()
def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
def read_csv(path): return list(csv.DictReader(path.open(encoding="utf-8-sig")))
def quote(term): return '"' + term.replace('"', "") + '"'
def window(): return '("%s"[Date - Publication] : "%s"[Date - Publication])' % WINDOW


def load(root):
    root = Path(root)
    counts = {r["code"]: r for r in read_csv(root / COUNTS)}
    review = C.defaultdict(dict)
    for r in read_csv(root / REVIEW):
        review[r["code"]][r["metric"]] = r["classification"]
    cross = {r["code"]: r for r in json.loads((root / CROSSWALK).read_text())["rows"]}
    labels = {}
    for r in json.loads((root / LEXICAL).read_text())["rows"]:
        for h in r.get("mesh_candidates", []):
            labels[h["mesh_id"]] = h["mesh_label"]
    if set(counts) != set(cross): raise ValueError("inventory mismatch between counts and crosswalk")
    return counts, review, cross, labels


def baseline_status(code, counts, review):
    """Classify the committed 2021-2025 label query. Missing is never zero."""
    cls = review.get(code, {}).get("2021_2025")
    if cls in ("phrase_not_found", "no_hits_notice", "missing_or_error"): return cls
    v = counts[code]["2021_2025"]
    return "clean" if v.isdigit() else "missing_or_error"


def plan(root):
    counts, review, cross, labels = load(root)
    rows, excluded = [], C.Counter()
    for code in sorted(counts):
        c = counts[code]
        if c["non_disease_or_special"] == "True": continue
        x = cross[code]
        if x["status"] == "ontology_lexical_conflict":
            excluded["ontology_lexical_conflict"] += 1; continue
        ids = sorted(set(x["ontology_mesh_ids"]) | set(x["lexical_mesh_ids"]))
        if not ids: continue
        named = [i for i in ids if i in labels]
        if not named:
            excluded["mesh_label_unavailable"] += 1; continue
        a = "(%s[tiab]) AND %s" % (quote(c["label"]), window())
        b = "(%s) AND %s" % (" OR ".join(quote(labels[i]) + "[MeSH Terms]" for i in named), window())
        u = "((%s[tiab]) OR %s) AND %s" % (quote(c["label"]), " OR ".join(quote(labels[i]) + "[MeSH Terms]" for i in named), window())
        rows.append({"code": code, "chapter": c["chapter"], "label": c["label"], "crosswalk_status": x["status"],
                     "mesh_ids": named, "mesh_labels": [labels[i] for i in named],
                     "unlabeled_mesh_ids": sorted(set(ids) - set(named)),
                     "queries": {"label_tiab": a, "mesh": b, "union": u}})
    return {"version": VERSION, "window": WINDOW, "codes": len(rows), "excluded": dict(excluded),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def offline(root):
    """Structural undercount of the legacy label query across all disease categories."""
    counts, review, cross, _ = load(root)
    ch, pat, total = C.defaultdict(C.Counter), C.defaultdict(C.Counter), C.Counter()
    for code, c in counts.items():
        if c["non_disease_or_special"] == "True": continue
        s = baseline_status(code, counts, review)
        residual = "residual_label" if RESIDUAL.search(c["label"]) else "specific_label"
        mapped = "mesh_mapped" if (cross[code]["ontology_mesh_ids"] or cross[code]["lexical_mesh_ids"]) else "no_mesh_mapping"
        for key in (s, residual + ":" + s, mapped + ":" + s): total[key] += 1
        ch[c["chapter"]][s] += 1; ch[c["chapter"]]["n"] += 1
        pat[residual][s] += 1; pat[residual]["n"] += 1
    n = sum(v["n"] for v in ch.values())
    def share(d): return {k: round(v / d["n"], 4) for k, v in d.items() if k != "n"} | {"n": d["n"]}
    return {"disease_categories": n, "status_counts": dict(total),
            "by_chapter": {k: share(v) for k, v in sorted(ch.items(), key=lambda kv: chapter_order(kv[0]))},
            "by_label_type": {k: share(v) for k, v in sorted(pat.items())},
            "note": "phrase_not_found and no_hits_notice are recorded as 0 in the legacy count table; they are query artifacts, not evidence of absent literature."}


ROMAN = {"I": 1, "V": 5, "X": 10, "L": 50}
def chapter_order(ch):
    v = [ROMAN.get(s, 0) for s in ch]
    return sum(-x if i + 1 < len(v) and x < v[i + 1] else x for i, x in enumerate(v))


def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    r = [0.0] * len(values); i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]: j += 1
        for k in range(i, j + 1): r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(x, y):
    if len(x) < 3: return None
    rx, ry = ranks(x), ranks(y); mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return round(num / den, 4) if den else None


def bottom(codes, vals, q):
    k = max(1, round(len(codes) * q))
    return set(c for c, _ in sorted(zip(codes, vals), key=lambda t: (t[1], t[0]))[:k])


def jaccard(a, b): return round(len(a & b) / len(a | b), 4) if a | b else None


def analyze(planned, results):
    """results: {code: {method: {"status":..., "count":...}}}; only clean ok rows are used."""
    rows, held = [], C.Counter()
    for p in planned["rows"]:
        r = results.get(p["code"], {})
        v = {}
        for m in METHODS:
            x = r.get(m)
            ok = x and x.get("status") == "ok" and type(x.get("count")) is int and x["count"] >= 0
            v[m] = x["count"] if ok else None
        if None in v.values():
            held[",".join(m for m in METHODS if v[m] is None)] += 1; continue
        rows.append(dict(code=p["code"], chapter=p["chapter"], label=p["label"], **v,
                         log_ratio_mesh_vs_label=round(math.log((v["mesh"] + 1) / (v["label_tiab"] + 1)), 4)))
    codes = [r["code"] for r in rows]
    out = {"version": VERSION, "window": WINDOW, "plan_sha256": planned["plan_sha256"],
           "analyzed_codes": len(rows), "held_codes": dict(held), "pairs": {}, "bottom_overlap": {}}
    for a, b in (("label_tiab", "mesh"), ("label_tiab", "union"), ("mesh", "union")):
        x = [r[a] for r in rows]; y = [r[b] for r in rows]
        out["pairs"][a + "_vs_" + b] = {"spearman": spearman(x, y)}
        for q in (0.1, 0.25):
            out["bottom_overlap"]["%s_vs_%s_bottom%d" % (a, b, int(q * 100))] = jaccard(bottom(codes, x, q), bottom(codes, y, q))
    zero = [r for r in rows if r["label_tiab"] == 0]
    out["label_zero_but_mesh_positive"] = {"n": sum(r["mesh"] > 0 for r in zero), "of_label_zero": len(zero),
        "median_mesh_count": median([r["mesh"] for r in zero if r["mesh"] > 0])}
    by = C.defaultdict(list)
    for r in rows: by[r["chapter"]].append(r["log_ratio_mesh_vs_label"])
    out["by_chapter_median_log_ratio"] = {k: {"n": len(v), "median": median(v)} for k, v in sorted(by.items(), key=lambda kv: chapter_order(kv[0]))}
    lr = sorted(rows, key=lambda r: r["log_ratio_mesh_vs_label"])
    out["largest_mesh_excess"] = [{k: r[k] for k in ("code", "label", "label_tiab", "mesh", "union")} for r in lr[-15:][::-1]]
    out["largest_label_excess"] = [{k: r[k] for k in ("code", "label", "label_tiab", "mesh", "union")} for r in lr[:15]]
    out["rows"] = rows
    out["note"] = "Exploratory measurement-sensitivity analysis. Not a novelty or burden claim."
    return out


def median(v):
    v = sorted(v)
    if not v: return None
    m = len(v) // 2
    return v[m] if len(v) % 2 else round((v[m - 1] + v[m]) / 2, 4)


def collect(planned, out_path, fetch):
    """Resume-safe live collection; one JSONL line per (code, method)."""
    done = {}
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            d = json.loads(line)
            if d.get("status") == "ok": done[(d["code"], d["method"])] = d
    with out_path.open("a", encoding="utf-8") as f:
        for p in planned["rows"]:
            for m in METHODS:
                if (p["code"], m) in done: continue
                q = p["queries"][m]; a = fetch(q)
                rec = {"code": p["code"], "method": m, "query": q, "query_sha256": sha(q),
                       "status": a.get("status"), "count": a.get("count"),
                       "warnings": a.get("warnings"), "query_translation": a.get("query_translation")}
                f.write(json.dumps(rec, ensure_ascii=False) + "\n"); f.flush()
                if a.get("status") == "source_stop" and a.get("http_status") == 429: return False
    return True


def results_from(path):
    res = C.defaultdict(dict)
    for line in Path(path).read_text().splitlines():
        d = json.loads(line); res[d["code"]][d["method"]] = d
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", default="migration/evidence")
    ap.add_argument("--output", default="research/icd/foundations/g6")
    ap.add_argument("--live", action="store_true")
    a = ap.parse_args(); out = Path(a.output)
    planned = plan(a.evidence)
    write(out / "plan.json", planned)
    write(out / "offline_label_query_structure.json", offline(a.evidence))
    if a.live:
        from icd_checkpoint_collect import fetch, in_window
        raw = out / "live_counts.jsonl"
        if not in_window():  # NCBI asks large jobs to run on weekends or 21:00-05:00 ET
            write(out / "live_status.json", {"status": "deferred_outside_ncbi_window"}); return
        collect(planned, raw, fetch)
        write(out / "sensitivity_summary.json", analyze(planned, results_from(raw)))


if __name__ == "__main__":
    main()
