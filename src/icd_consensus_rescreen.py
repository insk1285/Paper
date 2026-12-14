"""Re-run the matched-peer gap screen after the mapping repair pass.

Collects metrics only for categories that became robust_after_repair, then
screens them together with the original 254 robust categories so the peer pool
is the full robust set. Queries and screening rules are those of
icd_consensus_gap; nothing else changes.
"""
import argparse, json
from pathlib import Path
from icd_consensus_gap import WINDOWS, TECH, dated, disease_part, collect, screen
from icd_consensus_repair import read_jsonl
from icd_mapping_sensitivity import sha, write

VERSION = "icd-consensus-rescreen-v1"


def plan(repair, repair_plan, mapping_plan, original_gap_plan):
    mq = {r["code"]: r["queries"] for r in mapping_plan["rows"]}
    rq = {r["code"]: r["queries"] for r in repair_plan["rows"]}
    rows = []
    for r in repair["rows"]:
        if r["status"] != "robust_after_repair": continue
        parts = [disease_part(rq[r["code"]]["tiab_v2"])]
        for m in r["agreeing_mesh_methods"]:
            parts.append(disease_part(rq[r["code"]][m] if m == "mesh_from_atm" else mq[r["code"]][m]))
        core = " OR ".join(parts)
        q = {w: dated(core, w) for w in WINDOWS}
        for t, f in TECH.items(): q["tech_" + t] = dated("(%s) AND %s" % (core, f), "2021_2025")
        rows.append({"code": r["code"], "label": r["label"], "chapter": r["chapter"], "source": "repair",
                     "disease_query": core, "queries": q})
    new = {"version": VERSION, "codes": len(rows), "query_count": sum(len(r["queries"]) for r in rows),
           "plan_sha256": sha(json.dumps(rows, sort_keys=True)), "rows": rows}
    combined = dict(new, rows=[dict(r, source="original") for r in original_gap_plan["rows"]] + rows,
                    plan_sha256=sha(original_gap_plan["plan_sha256"] + new["plan_sha256"]))
    return new, combined


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="research/icd/foundations")
    ap.add_argument("--live", action="store_true")
    a = ap.parse_args(); root = Path(a.root); out = root / "consensus_rescreen"
    load = lambda p: json.loads((root / p).read_text())
    new, combined = plan(load("consensus_repair/repair_mapping.json"), load("consensus_repair/plan.json"),
                         load("consensus/plan.json"), load("consensus_gap/plan.json"))
    write(out / "plan.json", new)
    if a.live:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
        raw = out / "live_counts.jsonl"
        collect(new, raw, fetch)
        old = root / "consensus_gap" / "live_counts.jsonl"
        if not old.exists():
            old.write_text("".join(json.dumps(d) + "\n" for d in read_jsonl(root / "consensus_gap" / "live_counts.jsonl.gz")))
        result = screen(combined, [old, raw])
        result["source"]["new_codes"] = [r["code"] for r in new["rows"]]
        write(out / "gap_screen.json", result)
        old.unlink()


if __name__ == "__main__":
    main()
