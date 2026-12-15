"""18: shortlist = holes PubMed confirms (17) that authors also ask for in their own gap sentences (16).

  python src/deep5_shortlist.py [--min-demand 3]

Reads research/icd/deep5/validated_holes.json and research/icd/deep5/<KEY>/pmc_summary.json and
writes research/icd/deep5/shortlist.json:
  confirmed_and_demanded  kept hole whose row x method also appears in >= min-demand papers' gap sentences
  confirmed_only          kept hole nobody asks for (may be a hole for a reason)
  demanded_not_hole       much-requested row x method that is not thin in the literature (already being filled)
"""
import argparse, json, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import deep5  # noqa: E402


def facet_of(h):
    return ("q:" if h["kind"] == "subheading" else "x:") + h["row"]


def shortlist(min_demand):
    holes = json.loads((deep5.OUT / "validated_holes.json").read_text(encoding="utf-8"))["holes"]
    demand = {}
    for k in deep5.DISEASES:
        f = deep5.OUT / k / "pmc_summary.json"
        if f.exists():
            for d in json.loads(f.read_text(encoding="utf-8")).get("author_demand", []):
                demand[(k, d["facet"], d["method"])] = d
    both, only = [], []
    kept_keys = set()
    for h in holes:
        if not h["kept"]: continue
        key = (h["disease"], facet_of(h), h["method"]); kept_keys.add(key)
        d = demand.get(key)
        row = {"disease": h["disease"], "facet": facet_of(h), "method": h["method"],
               "pubmed": h["pubmed"][h["disease"]], "ratio": h.get("broad_ratio_vs_others") or h["pubmed_ratio_vs_others"],
               "authors_asking": d["papers"] if d else 0, "examples": d["examples"] if d else []}
        (both if d and d["papers"] >= min_demand else only).append(row)
    hot = sorted(({"disease": k, "facet": f, "method": m, "authors_asking": d["papers"], "examples": d["examples"]}
                  for (k, f, m), d in demand.items() if (k, f, m) not in kept_keys), key=lambda z: -z["authors_asking"])[:60]
    res = {"version": "deep5-shortlist-v1", "min_demand": min_demand,
           "confirmed_and_demanded": sorted(both, key=lambda z: -z["authors_asking"]),
           "confirmed_only": sorted(only, key=lambda z: z["ratio"] if z["ratio"] is not None else 9),
           "demanded_not_hole": hot}
    (deep5.OUT / "shortlist.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("confirmed_and_demanded", len(both), "confirmed_only", len(only), "demanded_not_hole", len(hot), flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-demand", type=int, default=3)
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.out: deep5.OUT = Path(a.out)
    shortlist(a.min_demand)


if __name__ == "__main__":
    main()
