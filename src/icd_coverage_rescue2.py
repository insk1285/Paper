"""12: second-pass curation for categories still discordant after 11.

Each remaining category got a rewritten pair of queries
(coverage_rescue2/curated_v2_*.txt): MeSH intersections for ICD concepts
that are narrower than any descriptor (Tetanus+Infant, Newborn), MeSH
subheadings (Lung Neoplasms/secondary), and wider title/abstract synonyms.
Residual categories without a literature concept are skipped.
Same three MeSH variants and 3x rule as 11. Terms PubMed reports as not
found are dropped from the disease query before window/technology metrics.
The matched-peer screen is re-run over all five sources.
"""
import argparse, json, re, tempfile
from pathlib import Path
from icd_consensus_gap import WINDOWS, TECH, dated, collect, shard, screen
from icd_coverage_fill import FOLD, not_found, plain, read_raw, tiab_q, usable
from icd_coverage_rescue import VARIANTS, mesh_variant
from icd_mapping_sensitivity import sha, write

VERSION = "icd-coverage-rescue2-v1"


def parse_v2(paths):
    out = {}
    for path in sorted(paths):
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#"): continue
            p = line.split("|")
            if p[0] in out: raise ValueError("duplicate " + p[0])
            if p[1].startswith("SKIP:"): out[p[0]] = {"skip": p[1][5:].strip()}; continue
            out[p[0]] = {"mesh": [t.strip() for t in p[1].split(";") if t.strip()],
                         "tiab": [t.strip() for t in p[2].split(";") if t.strip()]}
    return out


def plan(rescue_mapping, curated):
    rows = []
    for r in rescue_mapping["rows"]:
        if r["status"] not in ("still_discordant", "no_mesh_literature"): continue
        c = curated.get(r["code"])
        if c is None: raise ValueError("uncurated " + r["code"])
        base = {"code": r["code"], "label": r["label"], "chapter": r["chapter"], "rescue_status": r["status"]}
        if "skip" in c: rows.append(dict(base, skip=c["skip"], queries={})); continue
        q = {v: dated(mesh_variant(c["mesh"], tag), "total") for v, tag in VARIANTS.items()}
        q["tiab"] = dated(tiab_q(c["tiab"]), "total")
        rows.append(dict(base, mesh=c["mesh"], tiab=c["tiab"], queries=q))
    return {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def drop_missing(terms, missing):
    """Drop a term if PubMed reported it (or any AND part, or its quoted phrase) as not found."""
    norm = lambda x: re.sub(r"\[[^\]]*\]$", "", x.strip()).strip().strip('"').strip().lower()
    gone = {norm(m) for m in missing}
    return [t for t in terms if not any(norm(p) in gone for p in t.split("+"))]


def classify(planned, raw):
    rows = []
    for p in planned["rows"]:
        base = {k: p[k] for k in ("code", "label", "chapter", "rescue_status")}
        if "skip" in p: rows.append(dict(base, status="skipped_v2", reason=p["skip"])); continue
        rec = {m: raw.get((p["code"], m)) for m in p["queries"]}
        cnt = {m: (d["count"] if usable(d) else None) for m, d in rec.items()}
        t = cnt["tiab"]
        best = None
        for v in VARIANTS:
            c = cnt[v]
            if t and c:
                f = max(c, t) / min(c, t)
                if best is None or f < best[1]: best = (v, f)
        if t is None: status = "query_failed"
        elif best and best[1] <= FOLD: status = "robust_v2"
        elif best: status = "still_discordant_v2"
        elif t == 0: status = "no_tiab_literature"
        else: status = "no_mesh_literature"
        mesh_used = drop_missing(p["mesh"], not_found(rec[best[0]] or {})) if best else p["mesh"]
        tiab_used = drop_missing(p["tiab"], not_found(rec["tiab"] or {}))
        if status == "robust_v2" and (not mesh_used or not tiab_used): status = "query_failed"
        rows.append(dict(base, status=status, counts=cnt, method=best[0] if best else None,
                         fold=round(best[1], 2) if best else None, mesh_used=mesh_used, tiab_used=tiab_used,
                         dropped_terms=sorted(set(p["mesh"] + p["tiab"]) - set(mesh_used + tiab_used))))
    sc = {}
    for r in rows: sc[r["status"]] = sc.get(r["status"], 0) + 1
    return {"version": VERSION, "plan_sha256": planned["plan_sha256"], "fold_rule": FOLD, "status_counts": sc,
            "method_counts": {v: sum(1 for r in rows if r["status"] == "robust_v2" and r["method"] == v) for v in VARIANTS},
            "rows": rows}


def gap_plan(mapping):
    rows = []
    for r in mapping["rows"]:
        if r["status"] != "robust_v2": continue
        core = "(%s) OR (%s)" % (mesh_variant(r["mesh_used"], VARIANTS[r["method"]]), tiab_q(r["tiab_used"]))
        q = {w: dated(core, w) for w in WINDOWS}
        for t, f in TECH.items(): q["tech_" + t] = dated("(%s) AND %s" % (core, f), "2021_2025")
        rows.append({"code": r["code"], "label": r["label"], "chapter": r["chapter"], "source": "rescue2",
                     "disease_query": core, "queries": q})
    return {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


PLANS = ["consensus_gap/plan.json", "consensus_rescreen/plan.json", "coverage_fill/gap_plan.json",
         "coverage_rescue/gap_plan.json", "coverage_rescue2/gap_plan.json"]
COUNTS = ["consensus_gap/live_counts.jsonl.gz", "consensus_rescreen/live_counts.jsonl.gz",
          "coverage_fill/gap_counts.jsonl.gz", "coverage_rescue/gap_counts.jsonl.gz"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="research/icd/foundations")
    ap.add_argument("--map-shard", nargs=2, type=int)
    ap.add_argument("--classify", nargs="*")
    ap.add_argument("--gap-shard", nargs=2, type=int)
    ap.add_argument("--screen", nargs="*")
    ap.add_argument("--raw-dir", default="raw")
    a = ap.parse_args(); root = Path(a.root); out = root / "coverage_rescue2"; raw_dir = Path(a.raw_dir)
    load = lambda p: json.loads((root / p).read_text())
    planned = plan(load("coverage_rescue/mapping.json"), parse_v2(out.glob("curated_v2_*.txt")))
    if a.map_shard or a.gap_shard:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
    if a.map_shard:
        i, n = a.map_shard
        collect(shard(planned, i, n), raw_dir / ("map-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.classify is not None:
        write(out / "mapping.json", classify(planned, read_raw(a.classify)))
        write(out / "gap_plan.json", gap_plan(load("coverage_rescue2/mapping.json")))
    elif a.gap_shard:
        i, n = a.gap_shard
        collect(shard(load("coverage_rescue2/gap_plan.json"), i, n), raw_dir / ("gap-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.screen is not None:
        srcs = ["original", "repair", None, None, None]
        rows = []
        for s, p in zip(srcs, PLANS):
            rows += [dict(r, source=s) if s else r for r in load(p)["rows"]]
        combo = {"rows": rows, "plan_sha256": sha("".join(load(p)["plan_sha256"] for p in PLANS))}
        with tempfile.TemporaryDirectory() as tmp:
            result = screen(combo, plain([root / c for c in COUNTS] + a.screen, tmp))
        result["source"]["rows_by_source"] = {s: sum(1 for r in rows if r["source"] == s) for s in ("original", "repair", "curated", "rescue", "rescue2")}
        write(out / "gap_screen.json", result)
    else:
        write(out / "map_plan.json", planned)


if __name__ == "__main__":
    main()
