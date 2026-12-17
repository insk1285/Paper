"""13: probe public data for the F60 proteome-wide MR design.

Lists the files of the PGC borderline personality disorder GWAS on figshare,
finds the supplementary tables of the UKB-PPP pQTL paper (Sun et al. 2023),
and records each table's sheets and header rows. Nothing is downloaded into
the repository beyond this small manifest.
"""
import argparse, io, json, re, urllib.request
from pathlib import Path

FIGSHARE = "https://api.figshare.com/v2/articles/30777305"
UKBPPP = "https://www.nature.com/articles/s41586-023-06592-6"
UA = {"User-Agent": "icd-gap-research/1.0"}


def get(url, limit=None):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read(limit) if limit else r.read()


def esm_links(html):
    return sorted(set(re.findall(r'https://static-content\.springer\.com/esm/[^"\']+?\.(?:xlsx|xls|csv|zip|pdf)', html)))


def sheet_headers(blob, rows=3):
    from openpyxl import load_workbook
    wb = load_workbook(io.BytesIO(blob), read_only=True)
    out = {}
    for ws in wb.worksheets:
        head = []
        for i, row in enumerate(ws.iter_rows(values_only=True)):
            head.append([str(c)[:60] for c in row[:40] if c is not None])
            if i + 1 >= rows: break
        out[ws.title] = {"first_rows": head, "max_row": ws.max_row}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="research/icd/foundations/f60_mr/data_probe.json")
    a = ap.parse_args()
    res = {"version": "f60-data-probe-v1"}
    try:
        meta = json.loads(get(FIGSHARE))
        res["bpd_figshare"] = {"title": meta.get("title"), "license": (meta.get("license") or {}).get("name"),
                               "files": [{"name": f["name"], "size": f["size"], "url": f["download_url"]} for f in meta.get("files", [])]}
    except Exception as e:
        res["bpd_figshare"] = {"error": str(e)}
    try:
        links = esm_links(get(UKBPPP).decode("utf-8", "replace"))
        tables = {}
        for u in links:
            if not u.endswith(".xlsx"): tables[u] = {"skipped": "not xlsx"}; continue
            try: tables[u] = sheet_headers(get(u))
            except Exception as e: tables[u] = {"error": str(e)}
        res["ukbppp_supplement"] = tables
    except Exception as e:
        res["ukbppp_supplement"] = {"error": str(e)}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({k: (list(v)[:5] if isinstance(v, dict) else v) for k, v in res.items()}, ensure_ascii=False))


if __name__ == "__main__":
    main()
