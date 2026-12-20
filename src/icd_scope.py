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


# WHO labels carry parenthesised and bracketed material that a title never
# contains verbatim, so stripping it produced phrases PubMed cannot match and
# the baseline was held rather than counted. The rules below turn such a label
# into the literal phrases that can occur, or hold the label with its reason.
GROUP = re.compile(r"[\[(]([^\])]*)[\])]")
PLURAL_GROUP = re.compile(r"\(e?s\)")
ORDINAL_NOTE = re.compile(r"^[0-9]+(?:st|nd|rd|th)?$")
# Labels whose wording is administrative: no literal phrase exists, so the
# baseline stays held until a curated term is reviewed and recorded.
ADMINISTRATIVE_HELD = {
    "B20": "HIV disease subdivided by the resulting condition group",
    "B21": "HIV disease subdivided by the resulting condition group",
    "B22": "HIV disease subdivided by the resulting condition group",
    "B23": "HIV disease subdivided by the resulting condition group",
    "B24": "unspecified HIV disease residual category",
    "C97": "independent multiple primary sites, an administrative grouping",
    "F39": "unspecified mood disorder residual category",
    "H48": "optic nerve disorders in diseases classified elsewhere",
    "H54": "visual impairment grade grouping, not a disease phrase",
}
# Labels where the rules below give the wrong term, with the reviewed phrase.
# A60, H47, O12 and Q74 were added after run 50205883891 returned no title or
# abstract hits for any rule-derived phrase: the labels read as classification
# sentences rather than as terms the literature uses. Each phrase here is the
# clinical wording for the code's own content, so a count can overlap a
# neighbouring code and is still a literal hit, not a validated mapping.
CURATED_VARIANTS = {
    "A55": ["lymphogranuloma venereum"],
    "A60": ["genital herpes", "anogenital herpes", "herpes genitalis"],
    "H47": ["optic neuropathy", "optic atrophy", "papilloedema", "papilledema"],
    "J05": ["acute obstructive laryngitis", "croup", "epiglottitis"],
    "O12": ["gestational proteinuria", "gestational oedema", "gestational edema"],
    "O68": ["labour and delivery complicated by fetal stress", "fetal distress"],
    "Q74": ["congenital limb malformation", "congenital limb malformations",
            "congenital limb anomaly", "congenital limb anomalies"],
    "U04": ["severe acute respiratory syndrome"],
    "U07": ["COVID-19"],
}


def _clean(text):
    return re.sub(r"\s+", " ", text).strip()


def label_variants(label):
    """Literal phrases for a WHO label, longest-standing wording first.

    A trailing group is an alternative name and becomes its own phrase. An
    inline group replaces the word before it, unless the label joins two
    conditions with "and", where the substitution would not be a real term.
    An ordinal note is dropped and an inclusion note keeps only its term.
    """
    if not GROUP.search(label):
        return [_clean(label)]
    if PLURAL_GROUP.search(label):
        stem = _clean(PLURAL_GROUP.sub("", label))
        return [stem, stem + "s"]
    match = GROUP.search(label)
    inner = _clean(match.group(1))
    outside = _clean(GROUP.sub(" ", label))
    variants = [outside]
    trailing = match.end() >= len(label.rstrip())
    if ORDINAL_NOTE.fullmatch(inner):
        return variants
    if inner.lower().startswith("including "):
        return variants + [_clean(inner.split(" ", 1)[1])]
    if trailing:
        variants.append(inner)
    elif " and " not in label.lower():
        before = label[: match.start()].rstrip().rsplit(" ", 1)
        variants.append(_clean((before[0] if len(before) > 1 else "") + " " + inner + label[match.end():]))
    return [v for i, v in enumerate(variants) if v and v not in variants[:i]]


def baseline_terms(row):
    """Literal baseline terms for a row, or the reason the baseline is held."""
    code = row["code"]
    if code in ADMINISTRATIVE_HELD:
        return {"code": code, "status": "held_administrative_label",
                "reason": ADMINISTRATIVE_HELD[code], "terms": []}
    if code in CURATED_VARIANTS:
        return {"code": code, "status": "curated_term", "terms": list(CURATED_VARIANTS[code])}
    terms = label_variants(row["label"])
    status = "rule_derived_terms" if GROUP.search(row["label"]) else "who_label"
    return {"code": code, "status": status, "terms": terms}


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
