"""Corrected review scope for the WHO ICD-10 2019 category inventory (scope v2).

The pinned WHO manifest flags every chapter XVIII-XXII category as special and
keeps all chapter XXII placeholders. Scope v2 corrects three things without
changing the manifest, its hash or any frozen collection plan:

1. U07 is labelled "Emergency use of U07", but in the WHO 2019 file it holds
   COVID-19 (U07.1 virus identified, U07.2 virus not identified). It is a
   disease category and is searched as "COVID-19", not treated as reserved.
2. U04 (SARS), U07 (COVID-19), U09 (post COVID-19 condition) and U10
   (multisystem inflammatory syndrome associated with COVID-19) are diseases,
   so they move from the special-purpose track to the disease track.
3. The remaining "Emergency use of Uxx" categories (U13-U49) are empty
   placeholders. They stay in the inventory but leave every denominator.

Frozen live collection plans and archived readouts were built under scope v1
and are not recomputed here; see ICD_INDEX.md.
"""
import collections as C
import re

SCOPE_VERSION = "who2019-scope-v2"
PLACEHOLDER = re.compile(r"^Emergency use of U[0-9]{2}$")
# WHO ICD-10 2019 chapter XXII categories that describe a disease.
DISEASE_IN_SPECIAL_CHAPTER = {
    "U04": "Severe acute respiratory syndrome [SARS]",
    "U07": "COVID-19 (U07.1 virus identified; U07.2 virus not identified)",
    "U09": "Post COVID-19 condition",
    "U10": "Multisystem inflammatory syndrome associated with COVID-19",
}
# Search label used when the WHO category label is an administrative placeholder.
SEARCH_LABELS = {"U07": "COVID-19",
                 # WHO label "Severe acute respiratory syndrome [SARS]"; the bracketed
                 # abbreviation is dropped so the literal phrase can occur in a title.
                 # It also matches "severe acute respiratory syndrome coronavirus 2".
                 "U04": "Severe acute respiratory syndrome"}
# Disease assignments corrected in reviewed records. The search code stays the
# key that linked the papers; the assigned codes are where the phenotype belongs.
PHENOTYPE_CODE_CORRECTIONS = {
    "idiopathic_inflammatory_myopathy": {
        "search_code": "M60",
        "assigned_codes": ["M33", "G72.4"],
        "basis": "WHO ICD-10 2019: dermatomyositis and polymyositis are M33; "
                 "inclusion body myositis is G72.4; M60 covers infective, interstitial, "
                 "foreign-body and other myositis.",
    },
}
EXPECTED_COUNTS = {"categories": 2090, "placeholders": 37, "active": 2053,
                   "disease": 1302, "special": 751}


def is_placeholder(row):
    return row["code"] not in DISEASE_IN_SPECIAL_CHAPTER and bool(PLACEHOLDER.fullmatch(row["label"].strip()))


def is_special(row):
    """Special-track review, after scope corrections. Placeholders are not special."""
    if is_placeholder(row):
        return False
    return bool(row["non_disease_or_special"]) and row["code"] not in DISEASE_IN_SPECIAL_CHAPTER


def track(row):
    if is_placeholder(row):
        return "placeholder_excluded"
    return "special" if is_special(row) else "disease"


def search_label(row):
    return SEARCH_LABELS.get(row["code"], row["label"])


def corrected(row):
    """Return a copy of a manifest row with the v2 scope applied."""
    return {**row, "label": search_label(row), "who_label": row["label"],
            "non_disease_or_special": is_special(row), "placeholder": is_placeholder(row),
            "scope_version": SCOPE_VERSION}


def counts(rows):
    tracks = C.Counter(track(r) for r in rows)
    return {"categories": len(rows), "placeholders": tracks["placeholder_excluded"],
            "active": len(rows) - tracks["placeholder_excluded"],
            "disease": tracks["disease"], "special": tracks["special"]}


def check_counts(rows):
    observed = counts(rows)
    if observed != EXPECTED_COUNTS:
        raise ValueError(f"scope v2 counts changed: {observed}")
    return observed
