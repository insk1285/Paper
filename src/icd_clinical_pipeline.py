"""Clinical registry census and evidence-routed research-gap discovery.

Trial registration is not clinical success, causal evidence, or novelty.
All lexical disease mappings and text cues are review leads, not assertions.
"""
import argparse
import collections as C
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://clinicaltrials.gov/api/v2/"
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "migration/evidence/48281236248/full-icd-manifest/manifest.json"
SCHEMES = ROOT / "research/icd/molecular_subtype_reference.json"
REVIEWS = ROOT / "research/icd/clinical_origin_reviews.json"
CROSSWALK = ROOT / "migration/evidence/48264663303/icd-ontology-crosswalk/results/ontology_crosswalk.json"
GROUPS = {
    "active": ["RECRUITING", "NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING", "ENROLLING_BY_INVITATION"],
    "completed": ["COMPLETED"],
    "stopped": ["TERMINATED", "WITHDRAWN", "SUSPENDED"],
    "unknown": ["UNKNOWN"],
}
QUERY = "AREA[StudyType]INTERVENTIONAL AND (AREA[InterventionType]DRUG OR AREA[InterventionType]BIOLOGICAL OR AREA[InterventionType]GENETIC)"
KINDS = {"DRUG", "BIOLOGICAL", "GENETIC"}
CONTEXT = {
    "prior_treatment_inadequate": r"\b(refractory|resistant|inadequate response|failed (?:to respond|prior|standard)|progress(?:ed|ion) (?:after|on|despite)|non[- ]responders?)\b",
    "unmet_need_explicit": r"\b(unmet (?:medical |clinical )?need|no (?:approved|effective|curative) (?:treatments?|therap(?:y|ies))|limited (?:therapeutic|treatment) options)\b",
    "safety_tolerability": r"\b(intoleran\w*|toxicity|tolerability|adverse effects?)\b",
    "relapse_recurrence": r"\b(relaps\w*|recur(?:ren\w*|red)|disease flare)\b",
    "biomarker_selection": r"\b(biomarker\w*|mutation\w*|genotyp\w*|molecular subtype|expression level|overexpression|fusion-positive|antigen-positive)\b",
    "target_pathway": r"\b(target(?:ing|ed|s)?|inhibit(?:or|ion|s)?|agonist|antagonist|pathway|receptor|CAR[- ]T|gene editing)\b",
    "delivery_or_access": r"\b(inhalation|subcutaneous|oral formulation|delivery system|manufacturing|access to treatment)\b",
    "repurposing": r"\b(repurpos\w*|reposition\w*|new indication)\b",
    "combination_strategy": r"\b(combination therap\w*|in combination with|dual[- ]target\w*|synerg\w*)\b",
    "standard_care_comparison": r"\b(standard of care|standard therap\w*|standard treatment|active comparator)\b",
}
GAP_QUESTIONS = {
    "prior_treatment_inadequate": "What distinguishes responders from patients with inadequate response to prior therapy?",
    "unmet_need_explicit": "Which unmet clinical outcome and patient population remain unserved after the investigated intervention?",
    "safety_tolerability": "Which biological or clinical features predict toxicity, and can benefit-risk be improved?",
    "relapse_recurrence": "Which longitudinal molecular changes precede relapse or loss of response?",
    "biomarker_selection": "Is the selection marker predictive rather than merely prognostic, and what about marker-negative patients?",
    "target_pathway": "Does independent human evidence support this target, direction of effect, and relevant disease cell state?",
    "delivery_or_access": "Does the new delivery or implementation context solve exposure, tolerability, or access limitations?",
    "repurposing": "Does the shared mechanism transfer to the new indication and independently defined phenotype?",
    "combination_strategy": "Which mechanism supports the combination, and which resistance or interaction risks remain?",
    "standard_care_comparison": "Does comparative evidence demonstrate added benefit over relevant contemporary care?",
}

def load(path):
    return json.loads(path.read_text(encoding="utf-8"))

def write(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

def norm(s):
    return " ".join(re.findall(r"[a-z0-9]+", s.casefold()))

def get(endpoint, params=None):
    url = API + endpoint + ("?" + urllib.parse.urlencode(params) if params else "")
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ICD-Research-Intelligence/1.0", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            if isinstance(e, urllib.error.HTTPError) and e.code not in (408, 429, 500, 502, 503, 504):
                raise
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)

def disease_index(manifest, schemes, reviews, crosswalk=None):
    idx = C.defaultdict(set)
    allowed = {r["code"] for r in manifest["rows"] if not r["non_disease_or_special"]}
    for r in manifest["rows"]:
        if r["code"] in allowed:
            idx[norm(r["label"])].add((r["code"], "exact_icd_label_candidate"))
            if r.get("mapping_status") == "seed_candidate":
                for term in re.findall(r'"([^"]+)"\[tiab\]', r.get("query_base", "")):
                    idx[norm(term)].add((r["code"], "existing_seed_query_alias_candidate"))
    for s in schemes:
        for code in s["codes"]:
            if code in allowed:
                for term in s.get("disease_terms", []):
                    idx[norm(term)].add((code, "published_subtype_scope_alias_candidate"))
    for r in reviews["condition_aliases"]:
        if r["code"] not in allowed or not r["source_url"].startswith("https://"):
            raise ValueError("invalid condition alias")
        idx[norm(r["condition"])].add((r["code"], "curated_scope_alias_candidate"))
    if crosswalk is not None:
        manifest_labels = {r["code"]: r["label"] for r in manifest["rows"]}
        if manifest_labels != {r["code"]: r["label"] for r in crosswalk["rows"]}:
            raise ValueError("crosswalk scope/label mismatch")
        for r in crosswalk["rows"]:
            if r["code"] not in allowed:
                continue
            if r["status"] not in {"concordant_candidate", "lexical_only_candidate", "ontology_candidate"}:
                continue
            for ident in set(r["lexical_mesh_ids"]) | set(r["ontology_mesh_ids"]):
                idx["mesh:" + ident].add((r["code"], "registry_mesh_" + r["status"]))
    return idx

def split_criteria(text):
    out = []
    section = "eligibility_unspecified"
    for line in text.splitlines():
        low = line.strip().casefold()
        if re.match(r"^(?:key |major |main )?inclusion criteria\b", low):
            section = "eligibility_inclusion"
        elif re.match(r"^(?:key |major |main )?exclusion criteria\b", low):
            section = "eligibility_exclusion"
        if line.strip():
            out.append((section, line.strip()))
    return out

def evidence_cues(sections):
    out = []
    for field, text in sections:
        for cue, pattern in CONTEXT.items():
            m = re.search(pattern, text, re.I)
            if m:
                left = max(0, m.start() - 105)
                right = min(len(text), m.end() + 130)
                out.append({"cue": cue, "field": field, "excerpt": text[left:right],
                            "evidence_status": "text_cue_review_required"})
    return out

def extract(study, index, registry):
    p = study["protocolSection"]
    ident = p["identificationModule"]
    nct = ident["nctId"]
    if not re.fullmatch(r"NCT\d{8}", nct):
        raise ValueError("invalid NCT identifier")
    status = p.get("statusModule", {})
    sponsor = p.get("sponsorCollaboratorsModule", {})
    cond = p.get("conditionsModule", {})
    desc = p.get("descriptionModule", {})
    design = p.get("designModule", {})
    eligibility = p.get("eligibilityModule", {})
    arm = p.get("armsInterventionsModule", {})
    outcomes = p.get("outcomesModule", {})
    contacts = p.get("contactsLocationsModule", {})
    interventions = arm.get("interventions", [])
    sections = [("brief_title", ident.get("briefTitle", "")), ("brief_summary", desc.get("briefSummary", "")),
                ("detailed_description", desc.get("detailedDescription", ""))]
    for i, item in enumerate(interventions):
        sections.append(("intervention:" + str(i), item.get("description", "")))
    sections += split_criteria(eligibility.get("eligibilityCriteria", ""))
    if status.get("whyStopped"):
        sections.append(("why_stopped", status["whyStopped"]))
    cues = evidence_cues(sections)
    # Exclusion criteria are not evidence for positive patient selection.
    positive_cues = sorted({r["cue"] for r in cues if r["field"] != "eligibility_exclusion"})
    mappings = []
    for label in cond.get("conditions", []):
        matches = sorted(index.get(norm(label), set()))
        for code, reason in matches:
            mappings.append({"code": code, "condition": label, "mapping_basis": reason,
                             "ambiguous": len({x[0] for x in matches}) > 1, "validated": False})
    # Registry-derived descriptor matches are trial-level cues, not a direct
    # equivalence to an individual condition or ICD parent. Never use ancestors.
    meshes = study.get("derivedSection", {}).get("conditionBrowseModule", {}).get("meshes", [])
    for mesh in meshes:
        matches = sorted(index.get("mesh:" + mesh["id"], set()))
        for code, reason in matches:
            mappings.append({"code": code, "condition": None, "mesh_id": mesh["id"],
                             "mesh_term": mesh["term"], "mapping_basis": reason,
                             "ambiguous": len({x[0] for x in matches}) > 1, "validated": False})
    collaborators = sponsor.get("collaborators", [])
    lead = sponsor.get("leadSponsor", {})
    companies = [{"name": lead.get("name"), "role": "lead_sponsor"}] if lead.get("class") == "INDUSTRY" else []
    companies += [{"name": r.get("name"), "role": "collaborator"} for r in collaborators if r.get("class") == "INDUSTRY"]
    experimental_arms = {r.get("label") for r in arm.get("armGroups", []) if r.get("type") == "EXPERIMENTAL"}
    assets = [dict(r, experimental_arm_link=bool(experimental_arms & set(r.get("armGroupLabels", []))))
              for r in interventions if r.get("type") in KINDS]
    # An intervention may be a comparator, placebo, or background medication.
    # Only arm-linked assets are leads; even these are not independent drug programs.
    review = registry.get(nct)
    return {"nct_id": nct, "source_url": "https://clinicaltrials.gov/study/" + nct,
            "title": ident.get("briefTitle"), "org_study_id": ident.get("orgStudyIdInfo"),
            "secondary_ids": ident.get("secondaryIdInfos", []), "conditions": cond.get("conditions", []),
            "condition_keywords": cond.get("keywords", []), "registry_condition_meshes": meshes, "icd_mapping_candidates": mappings,
            "mapping_status": "candidate_review_required" if mappings else "unmapped_review_required",
            "healthy_volunteers_allowed": eligibility.get("healthyVolunteers"),
            "lead_sponsor": lead, "collaborators": collaborators, "reported_industry_roles": companies,
            "status": status.get("overallStatus"), "status_verified_date": status.get("statusVerifiedDate"),
            "status_dates": {k: v for k, v in status.items() if "Date" in k},
            "why_stopped_reported": status.get("whyStopped"),
            "phases": design.get("phases", []), "study_design": design.get("designInfo", {}),
            "enrollment": design.get("enrollmentInfo"), "countries": sorted({r["country"] for r in contacts.get("locations", []) if r.get("country")}),
            "interventions": interventions, "therapeutic_intervention_leads": assets,
            "arms": arm.get("armGroups", []), "primary_outcomes": outcomes.get("primaryOutcomes", []),
            "secondary_outcomes": outcomes.get("secondaryOutcomes", []),
            "results_posted": study.get("hasResults"), "references": p.get("referencesModule", {}).get("references", []),
            "description": desc, "eligibility_criteria": eligibility.get("eligibilityCriteria"),
            "context_cues": cues, "gap_questions": [{"cue": k, "question": GAP_QUESTIONS[k], "status": "hypothesis_only"} for k in positive_cues],
            "origin_review": review, "origin_review_status": "source_review_record_present" if review else "requires_dated_source_review",
            "target_mechanism_validated": False, "clinical_success_validated": False,
            "unmet_need_validated": False, "novelty_validated": False}

def collect(group, page_size, max_pages, output):
    manifest, schemes, reviews = load(MANIFEST), load(SCHEMES), load(REVIEWS)
    index = disease_index(manifest, schemes, reviews, load(CROSSWALK))
    registry = {r["nct_id"]: r for r in reviews["reviews"]}
    if len(registry) != len(reviews["reviews"]):
        raise ValueError("duplicate origin reviews")
    output.mkdir(parents=True, exist_ok=True)
    params = {"filter.advanced": QUERY, "filter.overallStatus": ",".join(GROUPS[group]),
              "countTotal": "true", "pageSize": page_size, "sort": "LastUpdatePostDate:desc"}
    started = dt.datetime.now(dt.timezone.utc).isoformat()
    version_start = get("version")
    seen, tokens = set(), set()
    status_counts, industry_names, cue_counts, mapping_counts = C.Counter(), C.Counter(), C.Counter(), C.Counter()
    covered = C.defaultdict(set)
    total, pages, unmapped, industry, origin, token = None, 0, 0, 0, 0, None
    with (output / "trials.jsonl").open("w", encoding="utf-8") as f:
        while True:
            q = dict(params)
            if token:
                q["pageToken"] = token
            data = get("studies", q)
            if total is None:
                total = data.get("totalCount")
            elif data.get("totalCount", total) != total:
                raise ValueError("registry total drift during pagination")
            pages += 1
            for study in data.get("studies", []):
                r = extract(study, index, registry)
                if r["nct_id"] in seen:
                    raise ValueError("duplicate NCT across pages")
                if r["status"] not in GROUPS[group] or study["protocolSection"]["designModule"]["studyType"] != "INTERVENTIONAL":
                    raise ValueError("source status/type violates filter")
                if not r["therapeutic_intervention_leads"]:
                    raise ValueError("source intervention type violates filter")
                seen.add(r["nct_id"])
                status_counts[r["status"]] += 1
                industry += bool(r["reported_industry_roles"])
                for name in {x["name"] for x in r["reported_industry_roles"] if x["name"]}:
                    industry_names[name] += 1
                origin += bool(r["origin_review"])
                unmapped += not bool(r["icd_mapping_candidates"])
                for cue in {x["cue"] for x in r["context_cues"] if x["field"] != "eligibility_exclusion"}:
                    cue_counts[cue] += 1
                for m in r["icd_mapping_candidates"]:
                    covered[m["code"]].add(r["nct_id"])
                mapping_counts[r["mapping_status"]] += 1
                f.write(json.dumps(r, ensure_ascii=False) + "\n")
            token = data.get("nextPageToken")
            # Persist incomplete census progress even if a later request fails.
            write(output / "checkpoint.json", {"query": params, "pages": pages, "unique_nct_ids": len(seen),
                  "reported_total": total, "next_page_available": bool(token), "complete": False})
            print("CLINICAL_PAGE", group, pages, len(seen), total, flush=True)
            if not token or (max_pages and pages >= max_pages):
                break
            if token in tokens:
                raise ValueError("pagination token cycle")
            tokens.add(token)
            time.sleep(.35)
    if group == "active":
        reviewed_trials = []
        for nct, review in sorted(registry.items()):
            record = extract(get("studies/" + nct), index, registry)
            if record["nct_id"] != nct:
                raise ValueError("origin study identifier mismatch")
            expected_start = review.get("trial_start")
            actual_start = record["status_dates"].get("startDateStruct", {}).get("date")
            if expected_start and actual_start != expected_start:
                raise ValueError("review trial start changed; reappraise " + nct)
            expected_sponsor = review.get("sponsor_as_registered")
            if expected_sponsor and record["lead_sponsor"].get("name") != expected_sponsor:
                raise ValueError("review sponsor changed; reappraise " + nct)
            reviewed_trials.append(record)
        write(output / "curated_trial_readback.json", reviewed_trials)
    version_end = get("version")
    complete = not token and total is not None and len(seen) == total and version_start == version_end
    category_rows = [{"code": r["code"], "label": r["label"], "special": r["non_disease_or_special"],
                      "candidate_trial_count": len(covered[r["code"]]),
                      "status": "special_scope_separate_review" if r["non_disease_or_special"] else
                      "candidate_matches_require_review" if covered[r["code"]] else "unresolved_not_evidence_of_absence"}
                     for r in manifest["rows"]]
    summary = {"group": group, "started_at_utc": started, "finished_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
               "source": API + "studies", "query": params, "version_start": version_start, "version_end": version_end,
               "pages": pages, "registry_reported_total": total, "unique_trials": len(seen), "complete_census": complete,
               "industry_involved_trials": industry, "reported_industry_names": len(industry_names),
               "unmapped_trials": unmapped, "icd_categories": len(category_rows), "candidate_mapped_categories": sum(bool(v) for v in covered.values()),
               "source_origin_review_records_present": origin, "separate_curated_readbacks": len(registry) if group == "active" else 0, "status_counts": dict(status_counts),
               "cue_counts_not_validated": dict(cue_counts), "mapping_counts": dict(mapping_counts),
               "validated_novelty": 0, "validated_target_claims": 0, "validated_absence": 0}
    write(output / "summary.json", summary)
    write(output / "icd_category_coverage.json", category_rows)
    write(output / "industry_names.json", dict(industry_names.most_common()))
    write(output / "checkpoint.json", {**summary, "next_page_available": bool(token)})
    print("ICD_CLINICAL_PIPELINE", json.dumps(summary, sort_keys=True), flush=True)
    if not max_pages and not complete:
        raise ValueError("incomplete or drifting full census; inspect checkpoint")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group", required=True, choices=GROUPS)
    p.add_argument("--page-size", type=int, default=100)
    p.add_argument("--max-pages", type=int, default=0, help="0 means all pages; positive is explicitly partial")
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    if not 1 <= a.page_size <= 1000 or a.max_pages < 0:
        p.error("invalid paging")
    collect(a.group, a.page_size, a.max_pages, a.output)

if __name__ == "__main__":
    main()
