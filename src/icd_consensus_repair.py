"""Repair pass for non-robust consensus mappings (discordant, single-method, unmapped).

Two deterministic, auditable repairs, no synonym invention:
  1. tiab_v2: cleaned phrase plus British->American spelling variants, and for
     "Malignant neoplasm of X" labels whose ATM heading is "<adj> neoplasms",
     the common free-text forms "<adj> cancer/carcinoma/neoplasm/tumor".
  2. same-concept guard for ATM: an ATM heading counts only when it names the
     same concept as the cleaned label (equal after spelling normalization, the
     neoplasm rule, or equal to a crosswalk MeSH label). A broader heading
     (e.g. "Early syphilis" -> "syphilis") is recorded as parent_concept_atm and
     never used for agreement.
Robust after repair = tiab_v2 agrees (<= 3x) with a same-concept MeSH-side count
(crosswalk MeSH, same-concept ATM, or the ATM heading alone as [MeSH Terms]).
"""
import argparse, collections as C, gzip, json, math, re
from pathlib import Path
from icd_mapping_sensitivity import quote, window, sha, write, chapter_order, median, WINDOW
from icd_consensus_mapping import FOLD, atm_mesh

VERSION = "icd-consensus-repair-v1"
TARGET = {"discordant_methods", "single_method", "unmapped"}
SPELL = [(r"oesophag", "esophag"), (r"haem", "hem"), (r"aemia", "emia"), (r"anaem", "anem"), (r"oedem", "edem"),
         (r"diarrhoea", "diarrhea"), (r"leukaem", "leukem"), (r"caesar", "cesar"), (r"foet", "fet"), (r"paediatr", "pediatr"),
         (r"tumour", "tumor"), (r"behaviour", "behavior"), (r"aetiolog", "etiolog"), (r"gynaecolog", "gynecolog"),
         (r"orthopaed", "orthoped"), (r"oestr", "estr"), (r"tularaem", "tularem"), (r"septicaem", "septicem"),
         (r"ischaem", "ischem"), (r"dyspnoea", "dyspnea"), (r"apnoea", "apnea"), (r"coeliac", "celiac"),
         (r"faec", "fec"), (r"sulph", "sulf"), (r"labour", "labor"), (r"spirochaet", "spirochet")]
NEO = re.compile(r"^malignant neoplasm of ", re.I)


def americanize(s):
    out = s
    for a, b in SPELL: out = re.sub(a, b, out, flags=re.I)
    return out


def norm(s): return re.sub(r"[^a-z0-9 ]", " ", americanize(s).lower()).split()


def same_concept(heading, phrase, crosswalk_labels, label):
    if not heading: return False
    h, p = norm(heading), norm(phrase)
    if h == p or sorted(h) == sorted(p): return True
    if heading.lower() in {x.lower() for x in crosswalk_labels}: return True
    # plural/singular only
    if [w.rstrip("s") for w in h] == [w.rstrip("s") for w in p]: return True
    return bool(NEO.match(label) and heading.lower().endswith(" neoplasms"))


def tiab_terms(row, heading):
    terms = [row["clean_phrase"]] + row.get("synonyms", [])
    terms += [americanize(t) for t in terms]
    if heading and NEO.match(row["label"]) and heading.lower().endswith(" neoplasms"):
        adj = heading[: -len(" neoplasms")]
        organ = NEO.sub("", row["clean_phrase"])
        for stem in (adj, organ):
            terms += [stem + " " + w for w in ("cancer", "carcinoma", "neoplasm", "neoplasms", "tumor", "tumour", "malignancy")]
    if heading and same_concept(heading, row["clean_phrase"], row.get("mesh_labels", []), row["label"]):
        terms.append(heading)
    seen, out = set(), []
    for t in terms:
        k = t.lower().strip()
        if k and k not in seen: seen.add(k); out.append(t.strip())
    return out


def plan(consensus, mapping_plan, raw_atm):
    rows = {r["code"]: r for r in mapping_plan["rows"]}
    out = []
    for c in consensus["rows"]:
        if c["status"] not in TARGET: continue
        r = rows[c["code"]]
        if not r["clean_phrase"]: continue
        heads = atm_mesh((raw_atm.get(c["code"]) or {}).get("query_translation"))
        heading = heads[0] if len(heads) == 1 else None
        same = same_concept(heading, r["clean_phrase"], r.get("mesh_labels", []), r["label"])
        q = {"tiab_v2": "(%s) AND %s" % (" OR ".join(quote(t) + "[tiab]" for t in tiab_terms(r, heading)), window())}
        if heading and same:
            q["mesh_from_atm"] = "(%s[MeSH Terms]) AND %s" % (quote(heading), window())
        out.append({"code": c["code"], "chapter": c["chapter"], "label": c["label"], "previous_status": c["status"],
                    "atm_heading": heading, "atm_same_concept": same, "previous_counts": c["counts"], "queries": q})
    return {"version": VERSION, "window": WINDOW, "codes": len(out), "query_count": sum(len(r["queries"]) for r in out),
            "plan_sha256": sha(json.dumps(out, sort_keys=True)), "rows": out}


def ok_count(d):
    if not d or d.get("status") != "ok" or type(d.get("count")) is not int: return None
    if (d.get("warnings") or {}).get("quotedphrasesnotfound"): return None
    return d["count"]


def agree(a, b): return abs(math.log((a + 1) / (b + 1))) <= math.log(FOLD)


def consolidate(planned, results):
    rows, st = [], C.Counter()
    for p in planned["rows"]:
        r = results.get(p["code"], {})
        tiab = ok_count(r.get("tiab_v2"))
        mesh_side = {}
        if p["previous_counts"].get("crosswalk_mesh") is not None: mesh_side["crosswalk_mesh"] = p["previous_counts"]["crosswalk_mesh"]
        if p["atm_same_concept"] and p["previous_counts"].get("atm") is not None: mesh_side["atm"] = p["previous_counts"]["atm"]
        m = ok_count(r.get("mesh_from_atm"))
        if m is not None: mesh_side["mesh_from_atm"] = m
        agreeing = sorted(k for k, v in mesh_side.items() if tiab is not None and agree(tiab, v))
        if agreeing: s = "robust_after_repair"
        elif p["atm_heading"] and not p["atm_same_concept"]: s = "parent_concept_atm"
        elif tiab is not None and mesh_side: s = "still_discordant"
        elif tiab is not None or mesh_side: s = "single_method"
        else: s = "unmapped"
        st[s] += 1
        vals = [tiab] + [mesh_side[k] for k in agreeing] if agreeing else []
        rows.append({"code": p["code"], "chapter": p["chapter"], "label": p["label"], "previous_status": p["previous_status"],
                     "status": s, "tiab_v2": tiab, "mesh_side": mesh_side, "agreeing_mesh_methods": agreeing,
                     "atm_heading": p["atm_heading"], "consensus_count": median(vals) if vals else None})
    ch = C.defaultdict(C.Counter)
    for r in rows: ch[r["chapter"]][r["status"]] += 1
    return {"version": VERSION, "plan_sha256": planned["plan_sha256"], "codes": len(rows), "status_counts": dict(st),
            "by_chapter": {k: dict(v) for k, v in sorted(ch.items(), key=lambda kv: chapter_order(kv[0]))}, "rows": rows}


def collect(planned, out_path, fetch):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            d = json.loads(line)
            if d.get("status") == "ok": done.add((d["code"], d["method"]))
    with out_path.open("a", encoding="utf-8") as f:
        for p in planned["rows"]:
            for m, q in p["queries"].items():
                if (p["code"], m) in done: continue
                a = fetch(q)
                f.write(json.dumps({"code": p["code"], "method": m, "query": q, "status": a.get("status"), "count": a.get("count"),
                                    "warnings": a.get("warnings"), "query_translation": a.get("query_translation")}, ensure_ascii=False) + "\n"); f.flush()
                if a.get("http_status") == 429: return False
    return True


def read_jsonl(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8") as f: return [json.loads(l) for l in f if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus-dir", default="research/icd/foundations/consensus")
    ap.add_argument("--output", default="research/icd/foundations/consensus_repair")
    ap.add_argument("--live", action="store_true")
    a = ap.parse_args(); src = Path(a.consensus_dir); out = Path(a.output)
    atm = {d["code"]: d for d in read_jsonl(src / "live_counts.jsonl.gz") if d["method"] == "atm"}
    planned = plan(json.loads((src / "consensus_mapping.json").read_text()), json.loads((src / "plan.json").read_text()), atm)
    write(out / "plan.json", planned)
    if a.live:
        from icd_checkpoint_collect import fetch, in_window
        if not in_window(): raise SystemExit("outside NCBI off-hours window")
        raw = out / "live_counts.jsonl"
        collect(planned, raw, fetch)
        res = C.defaultdict(dict)
        for d in read_jsonl(raw): res[d["code"]][d["method"]] = d
        write(out / "repair_mapping.json", consolidate(planned, res))


if __name__ == "__main__":
    main()
