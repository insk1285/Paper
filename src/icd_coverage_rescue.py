"""11: rescue the categories coverage fill (09/10) left discordant or single-method.

Why they failed: in 388 of 406 discordant categories the MeSH count was far
above the title/abstract count, because "X"[MeSH Terms] explodes to all
narrower descriptors and some descriptors are parents of the ICD concept.
Some quoted inverted headings ("Depressive Disorder, Major"[MeSH Terms]) are
not found by PubMed at all; unquoted X[mh] is translated correctly.

Alternative MeSH methods, each compared with the same tiab count:
  mesh_mh     unquoted X[mh] (fixes not-found headings)
  mesh_noexp  X[mh:noexp]    (no explosion)
  mesh_majr   X[majr]        (major topic only)
A category becomes robust_rescued when one variant is > 0 and within 3x of the
tiab count; the variant with the smallest fold is used, and the disease query
is that variant OR tiab. A few intersection concepts are rewritten in
coverage_rescue/overrides.txt (A+B = AND). Robust categories get the usual
window and technology metrics and the matched-peer screen is re-run over
original + repair + curated + rescued rows.
"""
import argparse, json, tempfile
from pathlib import Path
from icd_consensus_gap import WINDOWS, TECH, dated, collect, shard, screen
from icd_coverage_fill import FOLD, plain, read_raw, tiab_q, usable
from icd_mapping_sensitivity import sha, write

VERSION = "icd-coverage-rescue-v1"
VARIANTS = {"mesh_mh": "mh", "mesh_noexp": "mh:noexp", "mesh_majr": "majr"}


def term_q(term, tag):
    parts = [p.strip() for p in term.split("+") if p.strip()]
    q = " AND ".join("%s[%s]" % (p, tag) for p in parts)
    return "(%s)" % q if len(parts) > 1 else q


def mesh_variant(terms, tag): return " OR ".join(term_q(t, tag) for t in terms)


def parse_overrides(path):
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"): continue
        p = line.split("|")
        if p[1].startswith("SKIP:"): out[p[0]] = {"skip": p[1][5:].strip()}; continue
        out[p[0]] = {"mesh": [t.strip() for t in p[1].split(";") if t.strip()],
                     "tiab": [t.strip() for t in p[2].split(";") if t.strip()]}
    return out


def rescue_plan(fill_mapping, fill_plan, overrides):
    src = {r["code"]: r for r in fill_plan["rows"]}
    rows = []
    for r in fill_mapping["rows"]:
        if r["status"] not in ("discordant_methods", "single_method"): continue
        base = {k: r[k] for k in ("code", "label", "chapter")}
        base["fill_status"] = r["status"]
        o = overrides.get(r["code"])
        if o and "skip" in o:
            rows.append(dict(base, skip=o["skip"], queries={})); continue
        mesh = o["mesh"] if o else src[r["code"]]["mesh"]
        tiab = o["tiab"] if o else (r["tiab_used"] or src[r["code"]]["tiab"])
        q = {v: dated(mesh_variant(mesh, tag), "total") for v, tag in VARIANTS.items()}
        q["tiab"] = dated(tiab_q(tiab), "total")
        rows.append(dict(base, mesh=mesh, tiab=tiab, overridden=bool(o), queries=q))
    return {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def classify(planned, raw):
    rows = []
    for p in planned["rows"]:
        base = {k: p[k] for k in ("code", "label", "chapter", "fill_status")}
        if "skip" in p: rows.append(dict(base, status="skipped_rescue", reason=p["skip"])); continue
        cnt = {m: (raw[(p["code"], m)]["count"] if usable(raw.get((p["code"], m))) else None) for m in p["queries"]}
        t = cnt["tiab"]
        best = None
        for v in VARIANTS:
            c = cnt[v]
            if t and c:
                f = max(c, t) / min(c, t)
                if best is None or f < best[1]: best = (v, f)
        if t is None: status = "query_failed"
        elif best and best[1] <= FOLD: status = "robust_rescued"
        elif best: status = "still_discordant"
        elif t == 0: status = "no_tiab_literature"
        else: status = "no_mesh_literature"
        rows.append(dict(base, status=status, counts=cnt, method=best[0] if best else None,
                         fold=round(best[1], 2) if best else None, mesh=p["mesh"], tiab=p["tiab"]))
    sc = {}
    for r in rows: sc[r["status"]] = sc.get(r["status"], 0) + 1
    return {"version": VERSION, "plan_sha256": planned["plan_sha256"], "fold_rule": FOLD, "status_counts": sc,
            "method_counts": {v: sum(1 for r in rows if r["status"] == "robust_rescued" and r["method"] == v) for v in VARIANTS},
            "rows": rows}


def gap_plan(mapping):
    rows = []
    for r in mapping["rows"]:
        if r["status"] != "robust_rescued": continue
        core = "(%s) OR (%s)" % (mesh_variant(r["mesh"], VARIANTS[r["method"]]), tiab_q(r["tiab"]))
        q = {w: dated(core, w) for w in WINDOWS}
        for t, f in TECH.items(): q["tech_" + t] = dated("(%s) AND %s" % (core, f), "2021_2025")
        rows.append({"code": r["code"], "label": r["label"], "chapter": r["chapter"], "source": "rescue",
                     "disease_query": core, "queries": q})
    return {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="research/icd/foundations")
    ap.add_argument("--map-shard", nargs=2, type=int)
    ap.add_argument("--classify", nargs="*")
    ap.add_argument("--gap-shard", nargs=2, type=int)
    ap.add_argument("--screen", nargs="*")
    ap.add_argument("--raw-dir", default="raw")
    a = ap.parse_args(); root = Path(a.root); out = root / "coverage_rescue"; raw_dir = Path(a.raw_dir)
    load = lambda p: json.loads((root / p).read_text())
    planned = rescue_plan(load("coverage_fill/mapping.json"), load("coverage_fill/map_plan.json"), parse_overrides(out / "overrides.txt"))
    if a.map_shard or a.gap_shard:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
    if a.map_shard:
        i, n = a.map_shard
        collect(shard(planned, i, n), raw_dir / ("map-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.classify is not None:
        write(out / "mapping.json", classify(planned, read_raw(a.classify)))
        write(out / "gap_plan.json", gap_plan(load("coverage_rescue/mapping.json")))
    elif a.gap_shard:
        i, n = a.gap_shard
        collect(shard(load("coverage_rescue/gap_plan.json"), i, n), raw_dir / ("gap-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.screen is not None:
        rows = ([dict(r, source="original") for r in load("consensus_gap/plan.json")["rows"]]
                + [dict(r, source="repair") for r in load("consensus_rescreen/plan.json")["rows"]]
                + load("coverage_fill/gap_plan.json")["rows"] + load("coverage_rescue/gap_plan.json")["rows"])
        combo = {"rows": rows, "plan_sha256": sha("".join(load(p)["plan_sha256"] for p in (
            "consensus_gap/plan.json", "consensus_rescreen/plan.json", "coverage_fill/gap_plan.json", "coverage_rescue/gap_plan.json")))}
        with tempfile.TemporaryDirectory() as tmp:
            paths = plain([root / "consensus_gap/live_counts.jsonl.gz", root / "consensus_rescreen/live_counts.jsonl.gz",
                           root / "coverage_fill/gap_counts.jsonl.gz"] + a.screen, tmp)
            result = screen(combo, paths)
        result["source"]["rows_by_source"] = {s: sum(1 for r in rows if r["source"] == s) for s in ("original", "repair", "curated", "rescue")}
        result["source"]["rescue_codes"] = [r["code"] for r in rows if r["source"] == "rescue"]
        write(out / "gap_screen.json", result)
    else:
        write(out / "map_plan.json", planned)


if __name__ == "__main__":
    main()
