"""Scope v2 baseline collection for chapter XXII disease categories.

Collects the four-period literal baseline (total, 2016-2020, 2021-2025, 2026 YTD)
for U04, U07, U09 and U10, the codes scope v2 moved into the disease track. The
plan is fixed (16 ESearch queries at the manifest snapshot date) and separate
from the daily checkpoint plan, whose digest stays unchanged.

Requests reuse icd_checkpoint_collect.fetch: 1.2-second spacing, the
America/New_York window and bounded transient retries. Any source stop ends the
run without retry. Counts are provisional literal search hits, not validated
mappings or novelty.
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path

import icd_scope
from icd_precision_screen import queries

MANIFEST = Path("migration/evidence/48265583773/full-icd-manifest/manifest.json")
VERSION = "icd-scope-v2-collection-v1"
BASE = ("total", "2016_2020", "2021_2025", "2026_ytd")


def phrase(label):
    if not label or any(c in label for c in '"[]\r\n'):
        raise ValueError("unsafe query label")
    return f'"{label}"[tiab]'


def make_plan(manifest):
    rows = {r["code"]: r for r in manifest["rows"]}
    icd_scope.check_counts(manifest["rows"])
    tasks = []
    for code in sorted(icd_scope.DISEASE_IN_SPECIAL_CHAPTER):
        row = rows[code]
        if icd_scope.track(row) != "disease":
            raise ValueError("code not in scope v2 disease track: " + code)
        label = icd_scope.search_label(row)
        built = queries({"query_base": phrase(label)}, manifest["snapshot_date"])
        for metric in BASE:
            q = built[metric]
            tasks.append({"code": code, "who_label": row["label"], "search_label": label,
                          "metric": metric, "query": q,
                          "query_sha256": hashlib.sha256(q.encode()).hexdigest()})
    if len(tasks) != 16 or len({t["query"] for t in tasks}) != 16:
        raise ValueError("unexpected scope v2 plan")
    return tasks


def digest(tasks):
    return hashlib.sha256(json.dumps(tasks, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False).encode()).hexdigest()


def summarize(tasks, results, stop, live):
    by = {}
    for r in results:
        by.setdefault(r["code"], {})[r["metric"]] = r["count"] if r["status"] == "ok" else None
    return {"version": VERSION, "scope_version": icd_scope.SCOPE_VERSION,
            "plan_sha256": digest(tasks), "planned": len(tasks), "returned": len(results),
            "clean": sum(r["status"] == "ok" for r in results),
            "warnings": sum(r["status"] == "query_warning" for r in results),
            "stop": stop, "live_requests": live, "counts": by,
            "validated_mapping": False, "validated_novelty": False,
            "note": "Literal title/abstract hits at the manifest snapshot date. Warned or missing "
                    "queries are not zero. U04 also matches SARS-CoV-2 naming."}


def run(output, live, fetch=None, in_window=None):
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    tasks = make_plan(manifest)
    output.mkdir(parents=True, exist_ok=True)
    (output / "plan.json").write_text(json.dumps(tasks, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    results, stop = [], "dry_run"
    if live:
        if fetch is None or in_window is None:
            from icd_checkpoint_collect import fetch as live_fetch, in_window as live_window
            fetch, in_window = fetch or live_fetch, in_window or live_window
        stop = "complete"
        for t in tasks:
            if not in_window():
                stop = "outside_ncbi_window"
                break
            answer = fetch(t["query"])
            results.append({**t, **answer, "plan_sha256": digest(tasks),
                            "retrieved_at": dt.datetime.now(dt.timezone.utc).isoformat()})
            if answer["status"] == "source_stop":
                stop = "source_stop"
                break
    with (output / "results.jsonl").open("w", encoding="utf-8") as f:
        for r in results:
            f.write(json.dumps(r, ensure_ascii=False, sort_keys=True) + "\n")
    summary = summarize(tasks, results, stop, len(results))
    (output / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--live", action="store_true", help="make the 16 PubMed requests")
    a = p.parse_args()
    s = run(a.output, a.live)
    print("ICD_SCOPE_V2_COLLECTION", json.dumps(s, ensure_ascii=False))
    return 0 if s["stop"] in {"dry_run", "complete"} else 2


if __name__ == "__main__":
    raise SystemExit(main())
