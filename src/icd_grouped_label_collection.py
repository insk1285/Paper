"""Literal baseline collection for WHO labels with bracketed or parenthesised material.

Those labels never had a clean baseline: stripping the group left phrases PubMed
cannot contain, so the counts were held. icd_scope.baseline_terms now resolves
each label into the literal terms it stands for, or holds it with a reason. This
collects the four-period baseline for the resolved disease-track codes, one query
per code and period over the OR of that code's terms.

Requests reuse icd_checkpoint_collect.fetch: 1.2-second spacing, the
America/New_York window and bounded transient retries. Any source stop ends the
run without retry. Counts are provisional literal search hits, not validated
mappings or novelty, and a held or warned code is not a zero.
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path

import icd_scope
from icd_precision_screen import queries

MANIFEST = Path("migration/evidence/48265583773/full-icd-manifest/manifest.json")
VERSION = "icd-grouped-label-collection-v1"
BASE = ("total", "2016_2020", "2021_2025", "2026_ytd")


def phrase(term):
    if not term or any(c in term for c in '"[]()\r\n'):
        raise ValueError("unsafe query term: " + repr(term))
    return f'"{term}"[tiab]'


def resolved_rows(manifest):
    rows = [r for r in manifest["rows"] if icd_scope.track(r) == "disease"]
    icd_scope.check_counts(manifest["rows"])
    return [r for r in rows if icd_scope.GROUP.search(r["label"])]


def make_plan(manifest):
    tasks, held = [], []
    for row in resolved_rows(manifest):
        record = icd_scope.baseline_terms(row)
        if record["status"] == "held_administrative_label":
            held.append({"code": row["code"], "who_label": row["label"], "reason": record["reason"]})
            continue
        base = " OR ".join(phrase(t) for t in record["terms"])
        built = queries({"query_base": base}, manifest["snapshot_date"])
        for metric in BASE:
            query = built[metric]
            tasks.append({"code": row["code"], "who_label": row["label"], "terms": record["terms"],
                          "term_status": record["status"], "metric": metric, "query": query,
                          "query_sha256": hashlib.sha256(query.encode()).hexdigest()})
    if len(tasks) != len({t["query"] for t in tasks}):
        raise ValueError("duplicate query in grouped-label plan")
    if len(held) != len(icd_scope.ADMINISTRATIVE_HELD):
        raise ValueError("held codes do not match the recorded administrative labels")
    return tasks, held


def digest(tasks):
    return hashlib.sha256(json.dumps(tasks, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False).encode()).hexdigest()


def summarize(tasks, held, results, stop, live):
    by = {}
    for result in results:
        by.setdefault(result["code"], {})[result["metric"]] = result["count"] if result["status"] == "ok" else None
    return {"version": VERSION, "scope_version": icd_scope.SCOPE_VERSION,
            "plan_sha256": digest(tasks), "planned": len(tasks), "returned": len(results),
            "codes_collected": len({t["code"] for t in tasks}), "codes_held": len(held),
            "clean": sum(r["status"] == "ok" for r in results),
            "warnings": sum(r["status"] == "query_warning" for r in results),
            "stop": stop, "live_requests": live, "counts": by, "held": held,
            "validated_mapping": False, "validated_novelty": False,
            "note": "Literal title/abstract hits over each code's resolved terms at the manifest "
                    "snapshot date. A warned, missing or held code is not a zero, and an alternative "
                    "name can carry hits from another field."}


def run(output, live, fetch=None, in_window=None):
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    tasks, held = make_plan(manifest)
    output.mkdir(parents=True, exist_ok=True)
    (output / "plan.json").write_text(json.dumps(tasks, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    results, stop = [], "dry_run"
    if live:
        if fetch is None or in_window is None:
            from icd_checkpoint_collect import fetch as live_fetch, in_window as live_window
            fetch, in_window = fetch or live_fetch, in_window or live_window
        stop = "complete"
        for task in tasks:
            if not in_window():
                stop = "outside_ncbi_window"
                break
            answer = fetch(task["query"])
            results.append({**task, **answer, "plan_sha256": digest(tasks),
                            "retrieved_at": dt.datetime.now(dt.timezone.utc).isoformat()})
            if answer["status"] == "source_stop":
                stop = "source_stop"
                break
    with (output / "results.jsonl").open("w", encoding="utf-8") as handle:
        for result in results:
            handle.write(json.dumps(result, ensure_ascii=False, sort_keys=True) + "\n")
    summary = summarize(tasks, held, results, stop, len(results))
    (output / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--live", action="store_true", help="make the planned PubMed requests")
    args = parser.parse_args()
    summary = run(args.output, args.live)
    print("ICD_GROUPED_LABEL_COLLECTION", json.dumps(summary, ensure_ascii=False))
    return 0 if summary["stop"] in {"dry_run", "complete"} else 2


if __name__ == "__main__":
    raise SystemExit(main())
