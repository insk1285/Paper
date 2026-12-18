"""Registry readback for the result-posted trials in the 2026-12-17 evidence review.

Reads each candidate's current ClinicalTrials.gov record and records whether the
registry itself shows per-patient outcome and specimen linkage. Lexical specimen
and biomarker cues are review leads, never assertions, and a posted result set is
not patient-level data access. Nothing here validates novelty or clinical effect.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://clinicaltrials.gov/api/v2/studies/"
ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = ROOT / "research/icd/evidence/fulltext_review_20261217/trial_candidates.tsv"
OUT = ROOT / "research/icd/evidence/trial_linkage_readback"
UA = "ICD-Research-Intelligence/1.0"
# Outcome wording that points at a stored specimen or a measured biomarker. A cue
# only marks a record for reading; it does not establish that a specimen exists.
SPECIMEN_CUES = (
    "biopsy", "serum", "plasma", "blood", "urine", "urinary", "csf", "cerebrospinal",
    "saliva", "tissue", "biomarker", "antibody", "immunoglobulin", "complement",
    "cytokine", "proteom", "transcriptom", "metabolom", "genotype", "methylation",
    "mrna", "fmrp", "eeg", "sample", "specimen",
)
BASELINE_CUES = ("baseline", "change from", "ratio to", "week", "month", "day", "year")


def load_candidates(path=CANDIDATES, posted_only=True):
    with Path(path).open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    seen, out = set(), []
    for row in rows:
        if posted_only and row["posted"] != "1":
            continue
        if row["nct"] in seen:
            continue
        seen.add(row["nct"])
        out.append({"context": row["context"], "nct_id": row["nct"], "group": row["group"],
                    "original_codes": row["original_codes"]})
    return out


def fetch(nct, pause=0.5):
    url = API + urllib.parse.quote(nct)
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as response:
                body = response.read()
            time.sleep(pause)
            return json.loads(body.decode("utf-8")), hashlib.sha256(body).hexdigest()
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            if isinstance(error, urllib.error.HTTPError) and error.code not in (408, 429, 500, 502, 503, 504):
                raise
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


def cues(outcomes):
    hits = []
    for outcome in outcomes:
        measure = (outcome.get("measure") or "")
        found = sorted({cue for cue in SPECIMEN_CUES if cue in measure.casefold()})
        if found:
            hits.append({"measure": measure, "time_frame": outcome.get("timeFrame"), "cues": found})
    return hits


def linkage(study):
    protocol = study.get("protocolSection", {})
    design = protocol.get("designModule", {})
    outcomes = protocol.get("outcomesModule", {})
    sharing = protocol.get("ipdSharingStatementModule", {})
    primary = outcomes.get("primaryOutcomes", []) or []
    secondary = outcomes.get("secondaryOutcomes", []) or []
    posted = bool(study.get("hasResults"))
    repeated = [o for o in primary if any(cue in (o.get("timeFrame") or "").casefold() for cue in BASELINE_CUES)]
    specimen = cues(primary) + cues(secondary)
    biospec = {"retention": design.get("bioSpec", {}).get("retention"),
               "description": design.get("bioSpec", {}).get("description")}
    ipd = sharing.get("ipdSharing")
    if posted and specimen:
        route = "registry_results_and_specimen_cue"
    elif posted:
        route = "registry_results_only"
    elif specimen:
        route = "specimen_cue_only"
    else:
        route = "no_registry_linkage_evidence"
    return {
        "study_type": design.get("studyType"),
        "results_posted": posted,
        "primary_outcomes_with_time_frame": len(repeated),
        "primary_outcome_count": len(primary),
        "secondary_outcome_count": len(secondary),
        "specimen_or_biomarker_outcome_cues": specimen,
        "biospec": biospec,
        "ipd_sharing_declared": ipd,
        "ipd_sharing_detail": {k: sharing.get(k) for k in ("ipdSharingInfoTypeList", "ipdSharingTimeFrame", "ipdSharingAccessCriteria") if sharing.get(k)},
        "route": route,
        "per_patient_linkage_validated": False,
    }


def readback(candidate, study, digest, today=None):
    protocol = study.get("protocolSection", {})
    ident = protocol.get("identificationModule", {})
    status = protocol.get("statusModule", {})
    design = protocol.get("designModule", {})
    outcomes = protocol.get("outcomesModule", {})
    nct = ident.get("nctId") or candidate["nct_id"]
    if nct != candidate["nct_id"]:
        raise ValueError("registry record identity mismatch for " + candidate["nct_id"])
    return {
        "nct_id": nct,
        "context_question_scope": candidate["context"],
        "original_codes": candidate["original_codes"],
        "source_url": "https://clinicaltrials.gov/study/" + nct,
        "sha256": digest,
        "readback_date": (today or dt.date.today()).isoformat(),
        "title": ident.get("briefTitle"),
        "status": status.get("overallStatus"),
        "status_verified_date": status.get("statusVerifiedDate"),
        "lead_sponsor": protocol.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}),
        "conditions": protocol.get("conditionsModule", {}).get("conditions", []),
        "phases": design.get("phases", []),
        "enrollment": design.get("enrollmentInfo"),
        "design_info": design.get("designInfo", {}),
        "primary_outcomes": outcomes.get("primaryOutcomes", []) or [],
        "secondary_outcomes": outcomes.get("secondaryOutcomes", []) or [],
        "linkage": linkage(study),
    }


def summarize(records):
    routes, contexts = {}, {}
    for record in records:
        route = record["linkage"]["route"]
        routes[route] = routes.get(route, 0) + 1
        bucket = contexts.setdefault(record["context_question_scope"], {})
        bucket[route] = bucket.get(route, 0) + 1
    return {
        "records": len(records),
        "routes": dict(sorted(routes.items())),
        "routes_by_question_scope": {k: dict(sorted(v.items())) for k, v in sorted(contexts.items())},
        "read_first": sorted(r["nct_id"] for r in records if r["linkage"]["route"] == "registry_results_and_specimen_cue"),
        "note": "Registry readback only. Posted results are not patient-level data access, "
                "specimen and biomarker wording is a reading lead, and no linkage is validated.",
    }


def write(records, out=OUT, run_id=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "readbacks.json").write_text(json.dumps(records, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary = summarize(records)
    summary["run_id"] = run_id
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true", help="read the registry; without it nothing is fetched")
    parser.add_argument("--run-id", default=None)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args(argv)
    candidates = load_candidates()
    if args.limit:
        candidates = candidates[: args.limit]
    if not args.live:
        print("offline mode:", len(candidates), "result-posted candidates, no registry call made")
        return 0
    records = []
    for candidate in candidates:
        study, digest = fetch(candidate["nct_id"])
        records.append(readback(candidate, study, digest))
    summary = write(records, run_id=args.run_id)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
