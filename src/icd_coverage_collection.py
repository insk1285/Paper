"""Additional category-scoped literature discovery, within the existing serial collector.

Reuse reviewed literal scopes and exact mapped recent queries. Date strata are
discovery samples only, not new comparative denominators or validated mappings.
No request client, parallel source calls, or automatic reissue of prior hashes.
"""
import collections as C
import hashlib
import json

from icd_paper_corpus import hash_text

RECENT = ' AND ("2021/01/01"[Date - Publication] : "2025/12/31"[Date - Publication])'
BANDS = (("recent", "2021/01/01", "2025/12/31"),
         ("historical", "2011/01/01", "2015/12/31"),
         ("older_recent", "2016/01/01", "2020/12/31"),
         ("current", "2026/01/01", "2026/12/09"))
KEYS = {"coverage_plan", "coverage_plan_sha256", "coverage_records"}

def digest(p):
    return hash_text(json.dumps(p, sort_keys=True, ensure_ascii=False, separators=(",", ":")))

def dated(base, start, end):
    return base + f' AND ("{start}"[Date - Publication] : "{end}"[Date - Publication])'

def build(subtype, mapped, manifest, prior, archive):
    from icd_subtype_collection import literal
    labels = {r["code"]: r for r in manifest["rows"]}
    if len(labels) != 2090 or len(manifest["rows"]) != 2090:
        raise ValueError("whole scope identity mismatch")
    bases = {}
    for r in subtype["rows"]:
        for c, label in zip(r["codes"], r["labels"]):
            cat = labels[c]
            if cat["label"] != label or cat["non_disease_or_special"] or r["scope_flags"]:
                raise ValueError("unsafe literal scope")
            bases[c] = ("(" + literal(label) + ")", "reviewed_literal", r["query_sha256"])
    for r in mapped:
        if "precision:2021_2025" not in r["metrics"]:
            continue
        c, q = r["code"], r["query"]
        if labels[c]["non_disease_or_special"] or not q.endswith(RECENT):
            raise ValueError("mapped recent query mismatch")
        bases[c] = (q[:-len(RECENT)], "existing_mapped", r["query_sha256"])
    used = set(prior) | set(archive)
    rows, overlaps = [], []
    for c, (base, origin, anchor) in sorted(bases.items()):
        cat = labels[c]
        recent = hash_text(base + RECENT)
        for name, a, b in BANDS + tuple((str(y), f"{y}/01/01", f"{y}/12/31") for y in range(2021, 2026)):
            q = dated(base, a, b)
            h = hash_text(q)
            if h in used:
                overlaps.append({"code": c, "query_sha256": h, "band": name})
                continue
            used.add(h)
            rows.append({"code": c, "chapter": cat["chapter"], "label": cat["label"],
                         "query": q, "query_sha256": h, "kind": "coverage_discovery",
                         "metric": "date_stratified:" + name, "band": name,
                         "origin": origin, "anchor_sha256": anchor,
                         "recent_sha256": recent, "needs_positive_recent": name.isdigit(),
                         "mapping_validated": False})
    return {"version": 1, "subtype_plan_sha256": digest(subtype),
            "source_codes": len(bases), "rows": rows, "overlaps": overlaps,
            "validated_mapping": False, "validated_novelty": False}

def restore(state, subtype, mapped, manifest, prior, archive):
    if not KEYS & set(state):
        return None
    if not KEYS <= set(state) or subtype is None:
        raise ValueError("incomplete coverage checkpoint")
    p = state["coverage_plan"]
    if p != build(subtype, mapped, manifest, prior, archive) or digest(p) != state["coverage_plan_sha256"]:
        raise ValueError("coverage plan identity mismatch")
    records(p, state)
    return p

def activate(state, plan):
    if KEYS & set(state):
        raise ValueError("coverage plan already active")
    state.update(coverage_plan=plan, coverage_plan_sha256=digest(plan), coverage_records={})
    return plan

def records(plan, state):
    if plan is None:
        return {}
    rs = state["coverage_records"]
    allowed = {r["query_sha256"]: r for r in plan["rows"]}
    if not isinstance(rs, dict) or not set(rs) <= set(allowed):
        raise ValueError("coverage response outside plan")
    for h, r in rs.items():
        p = allowed[h]
        if any(r.get(k) != p[k] for k in ("code", "query", "query_sha256")) or r.get("status") not in ("ok", "query_warning"):
            raise ValueError("coverage response mismatch")
    return rs

def prior_results(original, state):
    pools = [original.values()] + [state.get(k, {}).values() for k in (
        "records", "literal_records", "repair_records", "atlas_records",
        "subtype_records", "repair_followup_records", "coverage_records")]
    out = {}
    for pool in pools:
        for r in pool:
            h = hash_text(r["query"])
            key = (r["code"], h)
            if key in out and out[key] != r:
                old = out[key]
                if old.get("status") != r.get("status") or old.get("count") != r.get("count"):
                    out[key] = {"code": r["code"], "query": r["query"], "status": "query_warning", "warnings": {}, "count": None}
                continue
            out[key] = r
    return out

def explicit_scope_warning(r, label):
    # A missing exact disease phrase must not be retried by changing dates.
    from icd_subtype_collection import literal
    if not r or r.get("status") != "query_warning":
        return False
    terms = r.get("warnings", {}).get("quotedphrasesnotfound", [])
    target = literal(label)
    return bool(target and any(target.casefold().strip() == t.casefold().strip() for t in terms))

def eligibility(row, sources):
    c = row["code"]
    anchor = sources.get((c, row["anchor_sha256"]))
    recent = sources.get((c, row["recent_sha256"]))
    if explicit_scope_warning(anchor, row["label"]) or explicit_scope_warning(recent, row["label"]):
        return "literal_phrase_review"
    if not row["needs_positive_recent"]:
        return "eligible"
    if not recent:
        return "recent_prerequisite_pending_or_archived"
    if recent.get("status") != "ok":
        return "recent_source_warning_review"
    if type(recent.get("count")) is not int or recent["count"] <= 10:
        return "recent_not_larger_than_existing_sample"
    return "eligible"

def pending(plan, state, original):
    if plan is None:
        return []
    rs = records(plan, state)
    sources = prior_results(original, state)
    covered = {c for (c, h), r in sources.items() if r.get("status") == "ok" and r.get("sample_pmids")}
    groups = C.defaultdict(C.deque)
    # Round-robin over chapters. Uncovered scopes first; then newly opened
    # recent queries; historical/current windows; finally annual refinements.
    for r in sorted(plan["rows"], key=lambda x: (x["band"] != "recent", x["code"], x["band"])):
        if r["query_sha256"] in rs or eligibility(r, sources) != "eligible":
            continue
        priority = (r["code"] in covered, r["needs_positive_recent"], r["band"] != "recent")
        groups[priority, r["chapter"]].append(r)
    out = []
    for priority in sorted({k[0] for k in groups}):
        keys = sorted(k for k in groups if k[0] == priority)
        while keys:
            for k in list(keys):
                out.append(groups[k].popleft())
                if not groups[k]:
                    keys.remove(k)
    return out

def summarize(plan, state, original):
    if plan is None:
        return {"active": False, "planned_queries": 0, "returned": 0, "eligible_remaining": 0, "held_remaining": 0}
    rs = records(plan, state)
    sources = prior_results(original, state)
    routes = C.Counter(eligibility(r, sources) for r in plan["rows"] if r["query_sha256"] not in rs)
    ids = {p for r in rs.values() if r["status"] == "ok" for p in r.get("sample_pmids", [])}
    return {"active": True, "source_codes": plan["source_codes"], "planned_queries": len(plan["rows"]),
            "exact_overlaps_excluded": len(plan["overlaps"]), "returned": len(rs),
            "clean": sum(r["status"] == "ok" for r in rs.values()),
            "eligible_remaining": routes["eligible"], "held_remaining": sum(routes.values())-routes["eligible"],
            "remaining_routes": dict(routes), "unique_sampled_pmids": len(ids),
            "codes_with_samples": len({r["code"] for r in rs.values() if r["status"] == "ok" and r.get("sample_pmids")}),
            "plan_sha256": digest(plan), "validated_mapping": False, "validated_novelty": False}

def append_index(index, plan, state):
    if plan is None:
        return
    from icd_paper_corpus import add_checkpoint
    by = {r["query_sha256"]: r for r in plan["rows"]}
    add_checkpoint(index, {h: v | {"kind": "coverage_discovery", "metric": by[h]["metric"]}
                           for h, v in records(plan, state).items()})

def previous_hashes(fprior, followup):
    return fprior | {r["query_sha256"] for r in (followup["rows"] if followup else [])}
