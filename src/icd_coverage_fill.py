"""Fill mapping coverage for ICD categories left out of the gap screen.

Categories that are neither robust_multi_method (consensus) nor
robust_after_repair get expert-curated concept queries (coverage_fill/curated_*.txt):
  code|MeSH descriptors (;)|tiab phrases (;)   or   code|SKIP:reason
Two independent methods are counted for the full window:
  curated_mesh = OR of "X"[MeSH Terms];  curated_tiab = OR of "x"[tiab].
A category is robust_curated when both counts are > 0 and within 3x (the same
agreement rule as the consensus mapping). Terms PubMed reports as not found are
dropped from the core query. Robust categories then get the windows and
technology metrics of icd_consensus_gap, and the matched-peer screen is re-run
over original + repair + curated rows together. validated_novelty stays 0.
"""
import argparse, gzip, json, re, tempfile
from pathlib import Path
from icd_consensus_gap import WINDOWS, TECH, dated, collect, shard, screen
from icd_mapping_sensitivity import sha, write

VERSION = "icd-coverage-fill-v1"
FOLD = 3.0
SKIP_STATUS = "skipped_curated"


def parse_curated(paths):
    out = {}
    for p in sorted(paths):
        for line in Path(p).read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#"): continue
            parts = line.split("|")
            code = parts[0].strip()
            if code in out: raise ValueError("duplicate curated code " + code)
            if parts[1].startswith("SKIP:"):
                out[code] = {"skip": parts[1][5:].strip()}
                continue
            if len(parts) != 3: raise ValueError("bad curated line: " + line)
            mesh = [t.strip() for t in parts[1].split(";") if t.strip()]
            tiab = [t.strip() for t in parts[2].split(";") if t.strip()]
            if not mesh or not tiab: raise ValueError("both methods required: " + line)
            out[code] = {"mesh": mesh, "tiab": tiab}
    return out


def mesh_q(terms): return " OR ".join('"%s"[MeSH Terms]' % t for t in terms)


def tiab_q(terms): return " OR ".join('"%s"[tiab]' % t for t in terms)


def uncovered(consensus, repair):
    done = {r["code"] for r in consensus["rows"] if r["status"] == "robust_multi_method"}
    done |= {r["code"] for r in repair["rows"] if r["status"] == "robust_after_repair"}
    return [r for r in consensus["rows"] if r["code"] not in done]


def map_plan(rows, curated):
    missing = [r["code"] for r in rows if r["code"] not in curated]
    if missing: raise ValueError("uncurated codes: " + ",".join(missing))
    out = []
    for r in rows:
        c = curated[r["code"]]
        base = {"code": r["code"], "label": r["label"], "chapter": r["chapter"], "previous_status": r["status"]}
        if "skip" in c:
            out.append(dict(base, skip=c["skip"], queries={})); continue
        out.append(dict(base, mesh=c["mesh"], tiab=c["tiab"],
                        queries={"curated_mesh": dated(mesh_q(c["mesh"]), "total"),
                                 "curated_tiab": dated(tiab_q(c["tiab"]), "total")}))
    return {"version": VERSION, "codes": len(out), "query_count": sum(len(r["queries"]) for r in out),
            "plan_sha256": sha(json.dumps(out, sort_keys=True)), "rows": out}


ACCEPT_WARN = {"quotedphrasesnotfound", "phrasesnotfound", "outputmessages"}


def not_found(d):
    w = d.get("warnings") or {}
    return [str(x) for k in ("quotedphrasesnotfound", "phrasesnotfound") for x in (w.get(k) or [])]


def usable(d):
    """ok, or a count whose only warnings are not-found terms (those terms add 0)."""
    if d is None or d.get("count") is None: return False
    if d.get("status") == "ok": return True
    w = {k: v for k, v in (d.get("warnings") or {}).items() if v}
    return d.get("status") == "query_warning" and set(w) <= ACCEPT_WARN and not d.get("query_errors")


def keep_terms(terms, missing):
    low = [m.lower() for m in missing]
    return [t for t in terms if not any(t.lower() in m for m in low)]


def read_raw(paths):
    raw = {}
    for p in paths:
        op = gzip.open if str(p).endswith(".gz") else open
        with op(p, "rt", encoding="utf-8") as f:
            for line in f:
                if not line.strip(): continue
                d = json.loads(line)
                prev = raw.get((d["code"], d["metric"]))
                if prev is None or not usable(prev): raw[(d["code"], d["metric"])] = d
    return raw


def classify(planned, raw):
    rows = []
    for p in planned["rows"]:
        base = {k: p[k] for k in ("code", "label", "chapter", "previous_status")}
        if "skip" in p:
            rows.append(dict(base, status=SKIP_STATUS, reason=p["skip"])); continue
        m, t = raw.get((p["code"], "curated_mesh")), raw.get((p["code"], "curated_tiab"))
        counts = {"curated_mesh": m.get("count") if usable(m) else None,
                  "curated_tiab": t.get("count") if usable(t) else None}
        mesh = keep_terms(p["mesh"], not_found(m or {}))
        tiab = keep_terms(p["tiab"], not_found(t or {}))
        a, b = counts["curated_mesh"], counts["curated_tiab"]
        if a is None or b is None: status, fold = "query_failed", None
        elif a == 0 and b == 0: status, fold = "no_literature", None
        elif a == 0 or b == 0: status, fold = "single_method", None
        else:
            fold = max(a, b) / min(a, b)
            status = "robust_curated" if fold <= FOLD else "discordant_methods"
        rows.append(dict(base, status=status, counts=counts, fold=round(fold, 2) if fold else None,
                         mesh_used=mesh, tiab_used=tiab, dropped_terms=sorted(set(p["mesh"] + p["tiab"]) - set(mesh + tiab))))
    sc = {}
    for r in rows: sc[r["status"]] = sc.get(r["status"], 0) + 1
    by_ch = {}
    for r in rows:
        d = by_ch.setdefault(r["chapter"], {}); d[r["status"]] = d.get(r["status"], 0) + 1
    return {"version": VERSION, "plan_sha256": planned["plan_sha256"], "fold_rule": FOLD,
            "status_counts": sc, "by_chapter": by_ch, "rows": rows}


def gap_plan(mapping):
    rows = []
    for r in mapping["rows"]:
        if r["status"] != "robust_curated": continue
        parts = [x for x in (mesh_q(r["mesh_used"]), tiab_q(r["tiab_used"])) if x]
        core = " OR ".join("(%s)" % x for x in parts)
        q = {w: dated(core, w) for w in WINDOWS}
        for t, f in TECH.items(): q["tech_" + t] = dated("(%s) AND %s" % (core, f), "2021_2025")
        rows.append({"code": r["code"], "label": r["label"], "chapter": r["chapter"], "source": "curated",
                     "disease_query": core, "queries": q})
    return {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
            "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}


def combined_plan(original, repair_new, curated):
    rows = ([dict(r, source="original") for r in original["rows"]] + [dict(r, source="repair") for r in repair_new["rows"]]
            + curated["rows"])
    return {"version": VERSION, "codes": len(rows), "rows": rows,
            "plan_sha256": sha(original["plan_sha256"] + repair_new["plan_sha256"] + curated["plan_sha256"])}


def plain(paths, tmp):
    """screen() reads plain jsonl; decompress gz copies into tmp."""
    out = []
    for i, p in enumerate(paths):
        p = Path(p)
        if p.suffix == ".gz":
            q = Path(tmp) / ("in-%d.jsonl" % i)
            with gzip.open(p, "rt", encoding="utf-8") as f: q.write_text(f.read(), encoding="utf-8")
            out.append(q)
        else: out.append(p)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="research/icd/foundations")
    ap.add_argument("--map-shard", nargs=2, type=int)
    ap.add_argument("--classify", nargs="*")
    ap.add_argument("--gap-shard", nargs=2, type=int)
    ap.add_argument("--screen", nargs="*")
    ap.add_argument("--raw-dir", default="raw")
    a = ap.parse_args(); root = Path(a.root); out = root / "coverage_fill"; raw_dir = Path(a.raw_dir)
    load = lambda p: json.loads((root / p).read_text())
    rows = uncovered(load("consensus/consensus_mapping.json"), load("consensus_repair/repair_mapping.json"))
    planned = map_plan(rows, parse_curated(out.glob("curated_*.txt")))
    live = a.map_shard or a.gap_shard
    if live:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
    if a.map_shard:
        i, n = a.map_shard
        collect(shard(planned, i, n), raw_dir / ("map-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.classify is not None:
        write(out / "mapping.json", classify(planned, read_raw(a.classify)))
        write(out / "gap_plan.json", gap_plan(load("coverage_fill/mapping.json")))
    elif a.gap_shard:
        i, n = a.gap_shard
        collect(shard(load("coverage_fill/gap_plan.json"), i, n), raw_dir / ("gap-%d-of-%d.jsonl" % (i, n)), fetch)
    elif a.screen is not None:
        combo = combined_plan(load("consensus_gap/plan.json"), load("consensus_rescreen/plan.json"), load("coverage_fill/gap_plan.json"))
        with tempfile.TemporaryDirectory() as tmp:
            paths = plain([root / "consensus_gap/live_counts.jsonl.gz", root / "consensus_rescreen/live_counts.jsonl.gz"] + a.screen, tmp)
            result = screen(combo, paths)
        result["source"]["coverage_fill"] = {"curated_codes": [r["code"] for r in combo["rows"] if r["source"] == "curated"],
                                             "rows_by_source": {s: sum(1 for r in combo["rows"] if r["source"] == s) for s in ("original", "repair", "curated")}}
        write(out / "gap_screen.json", result)
    else:
        write(out / "map_plan.json", planned)


if __name__ == "__main__":
    main()
