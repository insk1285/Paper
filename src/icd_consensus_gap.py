"""Matched-peer research gap screen on robust multi-method disease queries.

Input: consensus_mapping.json (icd_consensus_mapping). Only categories whose
disease query is robust_multi_method are screened. The disease query is the OR
of the agreeing methods. Metrics and technology filters reuse the repository's
screening definitions (icd_literature_screen.TECH) and the matched-peer logic
of icd_precision_gap_live.analyze (fixed calipers, 3-10 peers, ratio <= 0.25,
expected >= 10, leave-one-out and same-chapter checks). Output is an
exploratory screen; validated_novelty stays 0.
"""
import argparse, collections as C, json, re
from pathlib import Path
from icd_literature_screen import TECH
from icd_mapping_sensitivity import sha, write
from icd_precision_gap_live import analyze

VERSION = "icd-consensus-gap-v1"
SNAPSHOT = "2026/12/13"
DATE = re.compile(r"\s+AND\s+\(\"\d{4}/\d{2}/\d{2}\"\[Date - Publication\] : \"\d{4}/\d{2}/\d{2}\"\[Date - Publication\]\)$")
WINDOWS = {"total": ("1800/01/01", SNAPSHOT), "2016_2020": ("2016/01/01", "2020/12/31"),
           "2021_2025": ("2021/01/01", "2025/12/31"), "2026_ytd": ("2026/01/01", SNAPSHOT)}


def disease_part(query):
    if not DATE.search(query): raise ValueError("unexpected query shape: " + query)
    return DATE.sub("", query)


def dated(core, w): return '(%s) AND ("%s"[Date - Publication] : "%s"[Date - Publication])' % ((core,) + WINDOWS[w])


def plan(consensus, mapping_plan):
    queries = {r["code"]: r["queries"] for r in mapping_plan["rows"]}
    rows = []
    for r in consensus["rows"]:
        if r["status"] != "robust_multi_method": continue
        core = " OR ".join(disease_part(queries[r["code"]][m]) for m in r["agreeing_methods"])
        q = {w: dated(core, w) for w in WINDOWS}
        for t, f in TECH.items():
            q["tech_" + t] = dated("(%s) AND %s" % (core, f), "2021_2025")
        rows.append({"code": r["code"], "label": r["label"], "chapter": r["chapter"],
                     "agreeing_methods": r["agreeing_methods"], "disease_query": core, "queries": q})
    return {"version": VERSION, "snapshot": SNAPSHOT, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def shard(planned, i, n): return dict(planned, rows=[r for k, r in enumerate(planned["rows"]) if k % n == i])


def collect(planned, out_path, fetch):
    done = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            d = json.loads(line)
            if d.get("status") == "ok": done.add((d["code"], d["metric"]))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("a", encoding="utf-8") as f:
        for p in planned["rows"]:
            for m, q in p["queries"].items():
                if (p["code"], m) in done: continue
                a = fetch(q)
                f.write(json.dumps({"code": p["code"], "metric": m, "query_sha256": sha(q), "status": a.get("status"),
                                    "count": a.get("count"), "warnings": a.get("warnings"),
                                    "http_status": a.get("http_status")}, ensure_ascii=False) + "\n"); f.flush()
                if a.get("http_status") == 429: return False
    return True


def zero_notice(d):
    """PubMed's bare "No items found." with no ignored or unfound phrases is a real zero."""
    w = d.get("warnings") or {}
    return (d.get("status") == "query_warning" and d.get("count") == 0
            and not w.get("phrasesignored") and not w.get("quotedphrasesnotfound")
            and w.get("outputmessages") == ["No items found."] and set(w) <= {"phrasesignored", "quotedphrasesnotfound", "outputmessages"})


def usable_status(d): return "ok" if d.get("status") == "ok" or zero_notice(d) else "missing_or_warning"


def to_data(planned, paths):
    """Other warnings and failures stay missing, never zero."""
    raw = C.defaultdict(dict)
    for path in paths:
        for line in Path(path).read_text().splitlines():
            d = json.loads(line)
            prev = raw[d["code"]].get(d["metric"])
            if prev is None or usable_status(prev) != "ok": raw[d["code"]][d["metric"]] = d
    data = {}
    for p in planned["rows"]:
        data[p["code"]] = {m: {"count": raw[p["code"]].get(m, {}).get("count"),
                               "status": usable_status(raw[p["code"]].get(m, {}))}
                           for m in p["queries"]}
    return data


def screen(planned, paths):
    data = to_data(planned, paths)
    labels = {r["code"]: {"label": r["label"], "chapter": r["chapter"]} for r in planned["rows"]}
    out = analyze(data, labels)
    keep = [g for g in out["candidate_gaps"] if g.get("leave_one_out_all_supported") and g.get("same_chapter", {}).get("status") == "candidate_gap"]
    out["summary"]["robust_candidates"] = len(keep)
    out["robust_candidates"] = keep
    out["source"] = {"version": VERSION, "plan_sha256": planned["plan_sha256"], "snapshot": SNAPSHOT,
                     "rule": "robust = global candidate AND same-chapter candidate AND leave-one-out supported"}
    out.pop("comparisons", None)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus-dir", default="research/icd/foundations/consensus")
    ap.add_argument("--output", default="research/icd/foundations/consensus_gap")
    ap.add_argument("--collect-shard", nargs=2, type=int)
    ap.add_argument("--screen", nargs="*")
    a = ap.parse_args(); src = Path(a.consensus_dir); out = Path(a.output)
    planned = plan(json.loads((src / "consensus_mapping.json").read_text()), json.loads((src / "plan.json").read_text()))
    if a.collect_shard:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
        i, n = a.collect_shard
        collect(shard(planned, i, n), out / ("raw-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.screen is not None:
        write(out / "gap_screen.json", screen(planned, a.screen))
    else:
        write(out / "plan.json", planned)


if __name__ == "__main__":
    main()
