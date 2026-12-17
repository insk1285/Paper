"""Multi-method disease query mapping for all ICD-10 2019 disease categories.

Approved follow-up to G6 (research/icd/foundations/g6). Each disease category
gets up to three independent PubMed representations, counted on one window:
  crosswalk_mesh  - MONDO/lexical MeSH descriptors (exploded [MeSH Terms])
  atm             - cleaned label, unquoted, PubMed automatic term mapping
  clean_tiab      - cleaned label phrase (plus bracketed synonym) in [tiab]
A category is "robust" when at least two methods return clean counts within a
fixed fold range. Residual ("Other ...") and manifestation ("in diseases
classified elsewhere") labels measure the parent concept, so they are flagged
and kept out of gap ranking. Nothing here validates a mapping or a gap.
"""
import argparse, collections as C, json, math, re
from pathlib import Path
from icd_mapping_sensitivity import load, quote, window, sha, write, median, chapter_order, WINDOW

VERSION = "icd-consensus-mapping-v1"
METHODS = ("crosswalk_mesh", "atm", "clean_tiab")
FOLD = 3.0  # two methods agree when counts are within 3x (log distance <= log 3)

PREFIX = re.compile(r"^(other and unspecified|other specified|other|unspecified)\s+", re.I)
SUFFIX = re.compile(r",?\s*(unspecified|not elsewhere classified|NEC|of unspecified site)$", re.I)
ELSEWHERE = re.compile(r"\bin (diseases|conditions) classified elsewhere\b", re.I)
BRACKET = re.compile(r"\s*\[([^\]]+)\]")
PAREN = re.compile(r"\s*\([^)]*\)")


def scope_type(label):
    if ELSEWHERE.search(label): return "manifestation_elsewhere"
    if PREFIX.match(label) or SUFFIX.search(label): return "residual"
    return "specific"


def clean(label):
    """Return (clean phrase, bracketed synonyms). Deterministic, no synonym invention."""
    syn = [s.strip() for s in BRACKET.findall(label)]
    s = BRACKET.sub("", label)
    s = ELSEWHERE.sub("", s)
    s = PAREN.sub("", s)
    for _ in range(2):
        s = PREFIX.sub("", s).strip(); s = SUFFIX.sub("", s).strip(" ,")
    s = re.sub(r"\s+", " ", s).strip(" ,")
    return s, syn


def plan(root):
    counts, review, cross, labels = load(root)
    rows = []
    for code in sorted(counts):
        c = counts[code]
        if c["non_disease_or_special"] == "True": continue
        x = cross[code]
        phrase, syn = clean(c["label"])
        q = {}
        ids = sorted(set(x["ontology_mesh_ids"]) | set(x["lexical_mesh_ids"]))
        named = [i for i in ids if i in labels]
        if named and x["status"] != "ontology_lexical_conflict":
            q["crosswalk_mesh"] = "(%s) AND %s" % (" OR ".join(quote(labels[i]) + "[MeSH Terms]" for i in named), window())
        if phrase:
            q["atm"] = "(%s) AND %s" % (re.sub(r"[\"\[\]()]", " ", phrase).strip(), window())
            terms = [phrase] + [s for s in syn if s.lower() != phrase.lower()]
            q["clean_tiab"] = "(%s) AND %s" % (" OR ".join(quote(t) + "[tiab]" for t in terms), window())
        rows.append({"code": code, "chapter": c["chapter"], "label": c["label"], "scope_type": scope_type(c["label"]),
                     "clean_phrase": phrase, "synonyms": syn, "crosswalk_status": x["status"],
                     "mesh_labels": [labels[i] for i in named], "queries": q})
    return {"version": VERSION, "window": WINDOW, "codes": len(rows),
            "query_count": sum(len(r["queries"]) for r in rows),
            "scope_types": dict(C.Counter(r["scope_type"] for r in rows)),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def shard(planned, index, total):
    rows = [r for i, r in enumerate(planned["rows"]) if i % total == index]
    return dict(planned, rows=rows, shard=[index, total])


def atm_mesh(translation):
    return sorted(set(re.findall(r'"([^"]+)"\[MeSH Terms\]', translation or "")))


def usable(rec):
    """Clean count only. ATM additionally needs a MeSH mapping, so a bare word match is not accepted."""
    if not rec or rec.get("status") != "ok" or type(rec.get("count")) is not int: return None
    if rec["method"] == "atm" and not atm_mesh(rec.get("query_translation")): return None
    if rec["method"] == "clean_tiab" and (rec.get("warnings") or {}).get("quotedphrasesnotfound"): return None
    return rec["count"]


def agree(a, b): return abs(math.log((a + 1) / (b + 1))) <= math.log(FOLD)


def consolidate(planned, results):
    out, status = [], C.Counter()
    for p in planned["rows"]:
        r = results.get(p["code"], {})
        v = {m: usable(dict(r[m], method=m)) if m in r else None for m in METHODS}
        got = {m: n for m, n in v.items() if n is not None}
        pairs = [(a, b) for i, a in enumerate(got) for b in list(got)[i + 1:] if agree(got[a], got[b])]
        agreeing = sorted({m for pr in pairs for m in pr})
        if p["scope_type"] != "specific": st = "parent_concept_only_" + p["scope_type"]
        elif len(agreeing) >= 2: st = "robust_multi_method"
        elif len(got) >= 2: st = "discordant_methods"
        elif len(got) == 1: st = "single_method"
        else: st = "unmapped"
        status[st] += 1
        vals = [got[m] for m in agreeing] if agreeing else list(got.values())
        out.append({"code": p["code"], "chapter": p["chapter"], "label": p["label"], "scope_type": p["scope_type"],
                    "status": st, "counts": v, "agreeing_methods": agreeing,
                    "consensus_count": median(vals) if vals else None,
                    "fold_range": round(max(vals) / max(1, min(vals)), 2) if len(vals) > 1 else None,
                    "atm_mesh": atm_mesh((r.get("atm") or {}).get("query_translation"))})
    ch = C.defaultdict(C.Counter)
    for o in out: ch[o["chapter"]][o["status"]] += 1
    return {"version": VERSION, "window": WINDOW, "plan_sha256": planned["plan_sha256"], "codes": len(out),
            "status_counts": dict(status),
            "by_chapter": {k: dict(v) for k, v in sorted(ch.items(), key=lambda kv: chapter_order(kv[0]))},
            "rows": out,
            "note": "Consensus counts are hits from agreeing query methods. Only robust_multi_method rows are eligible for gap ranking."}


def collect(planned, out_path, fetch):
    done = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            d = json.loads(line)
            if d.get("status") == "ok": done.add((d["code"], d["method"]))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("a", encoding="utf-8") as f:
        for p in planned["rows"]:
            for m, q in p["queries"].items():
                if (p["code"], m) in done: continue
                a = fetch(q)
                f.write(json.dumps({"code": p["code"], "method": m, "query": q, "query_sha256": sha(q),
                    "status": a.get("status"), "count": a.get("count"), "warnings": a.get("warnings"),
                    "query_translation": a.get("query_translation"), "http_status": a.get("http_status")},
                    ensure_ascii=False) + "\n"); f.flush()
                if a.get("http_status") == 429: return False
    return True


def results_from(paths):
    res = C.defaultdict(dict)
    for path in paths:
        for line in Path(path).read_text().splitlines():
            d = json.loads(line)
            prev = res[d["code"]].get(d["method"])
            if prev is None or prev.get("status") != "ok": res[d["code"]][d["method"]] = d
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", default="migration/evidence")
    ap.add_argument("--output", default="research/icd/foundations/consensus")
    ap.add_argument("--collect-shard", nargs=2, type=int, metavar=("INDEX", "TOTAL"))
    ap.add_argument("--consolidate", nargs="*", metavar="JSONL")
    a = ap.parse_args(); out = Path(a.output)
    planned = plan(a.evidence)
    if a.collect_shard:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
        i, n = a.collect_shard
        collect(shard(planned, i, n), out / ("raw-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.consolidate is not None:
        write(out / "consensus_mapping.json", consolidate(planned, results_from(a.consolidate)))
    else:
        write(out / "plan.json", planned)


if __name__ == "__main__":
    main()
