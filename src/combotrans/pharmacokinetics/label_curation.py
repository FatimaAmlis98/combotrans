"""PK curation aid: candidate PK statements from FDA drug labels (openFDA).

This module **does not curate PK values**. It retrieves the pharmacokinetics /
clinical-pharmacology sections of FDA labels through the openFDA API
(https://open.fda.gov/apis/drug/label/), splits them into sentences, and lists every
number-with-unit in sentences that mention a PK parameter as a *candidate* with its full
sentence and label provenance. A human curator must read each candidate (it may be a CI
bound, a fold change, a fed-state value or a different population) and copy confirmed
values into ``data/reference/pk_curated.csv``. Nothing here writes to that file.

Output columns: drug, parameter_guess, value, unit, qualifier, context_flag (e.g. value inside
parentheses — often a CI or range bound), dose_hint, steady_state_hint,
sentence, section, set_id, effective_time, manufacturer, label_url, status.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET  # noqa: N817 - expat in Python 3.12 limits entity expansion
from dataclasses import asdict, dataclass

import httpx
import pandas as pd

from combotrans.biology.http import CachedClient
from combotrans.core.exceptions import DataSourceUnavailableError

BASE = "https://api.fda.gov/drug/label.json"
DAILYMED = "https://dailymed.nlm.nih.gov/dailymed/services/v2"
_HL7 = "{urn:hl7-org:v3}"
# LOINC section codes in structured product labels
_LOINC = {"43682-4": "pharmacokinetics", "34090-1": "clinical_pharmacology"}
SECTIONS = ("pharmacokinetics", "clinical_pharmacology")

_CONC_UNIT = r"(?:ng|mcg|µg|μg|ug|mg|pg)\s*/\s*(?:mL|L|dL)|(?:nM|µM|μM|uM|mM|nmol/L|µmol/L|μmol/L)"
_DOT = r"[.·•∙⋅*×x]"  # multiplication dots used in labels (incl. U+2219, U+22C5)
_AUC_UNIT = (r"(?:ng|mcg|µg|μg|ug|mg)\s*" + _DOT + r"?\s*(?:h|hr|hour)s?\s*/\s*(?:mL|L)"
             r"|(?:ng|mcg|µg|μg|ug|mg)\s*/\s*(?:mL|L)\s*" + _DOT + r"?\s*(?:h|hr|hour)s?"
             r"|(?:nM|µM|μM|uM)\s*" + _DOT + r"?\s*(?:h|hr)")
_TIME_UNIT = r"(?:hours?|hrs?|h|days?|minutes?|min)\b"
_NUM = (r"(?P<num>\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?)"
        r"(?:\s*±\s*(?P<sd>\d+(?:\.\d+)?))?"  # "1.2±0.53 µM" -> value 1.2, spread 0.53
        r"(?:\s*\((?P<cv>\d+(?:\.\d+)?)\s*%\))?")  # "621 (73%) ng/mL" -> value 621, CV 73%

PATTERNS: dict[str, tuple[re.Pattern, re.Pattern]] = {
    # parameter: (sentence trigger, value pattern)
    "auc_total": (re.compile(r"\bAUC", re.I),
                  re.compile(_NUM + r"\s*(?P<unit>" + _AUC_UNIT + r")", re.I)),
    "cmax_total": (re.compile(r"\bC\s?max\b|peak (?:plasma )?concentration", re.I),
                   re.compile(_NUM + r"\s*(?P<unit>" + _CONC_UNIT + r")(?!\s*" + _DOT + r"?\s*h)",
                              re.I)),
    "half_life": (re.compile(r"half[- ]life|t\s?½|t1/2", re.I),
                  re.compile(_NUM + r"\s*(?P<unit>" + _TIME_UNIT + r")", re.I)),
    "protein_binding_percent": (re.compile(r"\bbound\b|protein binding|binding to", re.I),
                                re.compile(r"(?P<qual>greater than|more than|>|≥|approximately|"
                                           r"about|~)?\s*" + _NUM + r"\s*(?P<unit>%)", re.I)),
    "tmax": (re.compile(r"\bT\s?max\b|time to (?:peak|maximum)", re.I),
             re.compile(_NUM + r"\s*(?P<unit>" + _TIME_UNIT + r")", re.I)),
}
_DOSE = re.compile(r"(\d{1,3}(?:,\d{3})*(?:\.\d+)?\s*mg(?:/m2|/kg)?)(?:\s+(?:once|twice)\s+daily|"
                   r"\s+daily|\s+QD|\s+BID)?", re.I)


@dataclass
class Candidate:
    drug: str
    parameter_guess: str
    value: float
    unit: str
    qualifier: str
    context_flag: str
    dose_hint: str
    steady_state_hint: bool
    sentence: str
    section: str
    set_id: str
    effective_time: str
    manufacturer: str
    label_url: str
    status: str = "needs_review"


def sentences(text: str) -> list[str]:
    text = re.sub(r"\s+", " ", text)
    # split on sentence ends not inside decimals ("2.43") or abbreviations ("approx.")
    parts = re.split(r"(?<=[.;])\s+(?=[A-Z(])", text)
    return [p.strip() for p in parts if len(p.strip()) > 15]


def _paren_depth(s: str, pos: int) -> int:
    depth = 0
    for ch in s[:pos]:
        if ch in "([":
            depth += 1
        elif ch in ")]" and depth:
            depth -= 1
    return depth


_RANGE_BEFORE = re.compile(r"(?:\bto|\bfrom|\bbetween|\branges?|–|-)\s*$", re.I)
_RANGE_AFTER = re.compile(r"^\s*(?:%|[a-zA-Zµμ/·∙.]+)?\s*(?:to|–|-)\s*\d", re.I)


def context_flag(s: str, m: re.Match) -> str:
    """Why a value may not be a point estimate (empty string if no reason found)."""
    flags = []
    if _paren_depth(s, m.start()):
        flags.append("inside parentheses (often a CI or range bound)")
    if _RANGE_BEFORE.search(s[max(0, m.start() - 12):m.start()]) or \
            _RANGE_AFTER.search(s[m.end():m.end() + 14]):
        flags.append("range endpoint")
    if "±" in s[max(0, m.start() - 3):m.start()]:
        flags.append("spread (± SD/SE), not a point estimate")
    return "; ".join(flags)


_NOT_BINDING = re.compile(r"clearance|volume of distribution", re.I)
_NON_STANDARD_DOSE = re.compile(r"times the (?:recommended|approved|maximum)", re.I)
# body-surface dosing (mg/m2) is standard adult dosing for cytotoxics, so it is NOT flagged
_SPECIAL_POPULATION = re.compile(r"pediatric|paediatric|children|adolescent|infant|"
                                 r"hepatic impairment|renal impairment", re.I)


def extract_candidates(text: str, meta: dict, section: str) -> list[Candidate]:
    out: list[Candidate] = []
    prev = ""
    for s in sentences(text):
        # a population is often named in the preceding sentence ("In pediatric patients, ...")
        # unless this sentence itself says it is about adults
        special = bool(_SPECIAL_POPULATION.search(s) or (
            _SPECIAL_POPULATION.search(prev) and not re.search(
                r"\b(?:in|among|for) adults\b|\badult (?:patients|subjects)\b", s, re.I)))
        nonstd = bool(_NON_STANDARD_DOSE.search(s))
        prev = s
        dose = "; ".join(sorted({m.group(0).strip() for m in _DOSE.finditer(s)}))
        ss = bool(re.search(r"steady[- ]state", s, re.I))
        for param, (trigger, value_re) in PATTERNS.items():
            if not trigger.search(s):
                continue
            for m in value_re.finditer(s):
                num = float(m.group("num").replace(",", ""))
                qual = (m.groupdict().get("qual") or "").strip()
                if m.groupdict().get("sd"):
                    qual = (qual + f" ± {m.group('sd')}").strip()
                if m.groupdict().get("cv"):
                    qual = (qual + f" CV {m.group('cv')}%").strip()
                out.append(Candidate(
                    drug=meta["drug"], parameter_guess=param, value=num,
                    unit=re.sub(r"\s+", "", m.group("unit")), qualifier=qual,
                    context_flag="; ".join(f for f in (
                        context_flag(s, m),
                        "sentence about clearance/volume, not a binding statement"
                        if param == "protein_binding_percent" and _NOT_BINDING.search(s) else "",
                        "special population (not a typical adult value)"
                        if param in ("cmax_total", "auc_total") and special else "",
                        "non-standard dose (multiple of the recommended dose)"
                        if param in ("cmax_total", "auc_total") and nonstd else "")
                        if f), dose_hint=dose,
                    steady_state_hint=ss, sentence=s, section=section,
                    set_id=meta["set_id"], effective_time=meta["effective_time"],
                    manufacturer=meta["manufacturer"], label_url=meta["label_url"]))
    return out


class OpenFDALabels:
    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("openfda", transport, cache)
        self.provenance: list[dict] = []

    def labels(self, generic_name: str, limit: int = 5) -> list[dict]:
        payload, prov = self.http.get_json(
            BASE, {"search": f'openfda.generic_name:"{generic_name}"', "limit": limit})
        self.provenance.append(prov)
        return (payload or {}).get("results", [])


class DailyMedLabels:
    """Fallback source: DailyMed SPL documents (used when openFDA has no label for a name)."""

    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("dailymed", transport, cache)
        self.provenance: list[dict] = []

    def labels(self, name: str, limit: int = 5) -> list[dict]:
        """openFDA-like dicts: set_id, effective_time, openfda.manufacturer_name and the
        pharmacokinetics / clinical_pharmacology section text."""
        payload, prov = self.http.get_json(f"{DAILYMED}/spls.json",
                                           {"drug_name": name, "pagesize": limit})
        self.provenance.append(prov)
        out = []
        for item in (payload or {}).get("data", [])[:limit]:
            setid = item.get("setid", "")
            xml, prov = self.http.get_json(f"{DAILYMED}/spls/{setid}.xml", as_text=True)
            self.provenance.append(prov)
            if not xml:
                continue
            root = ET.fromstring(xml)
            eff = root.find(f"{_HL7}effectiveTime")
            lab: dict = {"set_id": setid,
                         "effective_time": eff.get("value", "") if eff is not None else "",
                         "openfda": {"manufacturer_name": re.findall(r"\[([^\]]+)\]\s*$",
                                                                     item.get("title", ""))},
                         "source": "dailymed"}
            for sec in root.iter(f"{_HL7}section"):
                code = sec.find(f"{_HL7}code")
                key = _LOINC.get(code.get("code", "") if code is not None else "")
                if key and key not in lab:
                    lab[key] = [" ".join("".join(sec.itertext()).split())]
            out.append(lab)
        return out


def label_candidates(drug: str, client: OpenFDALabels | None = None, max_labels: int = 5,
                     dailymed: DailyMedLabels | None = None) -> tuple[pd.DataFrame, list[str]]:
    """Return (candidates table, notes). Candidates from every retrieved label are kept so a
    curator can see when labels of different manufacturers agree or differ."""
    client = client or OpenFDALabels()
    notes: list[str] = []
    try:
        labels = client.labels(drug, max_labels)
    except DataSourceUnavailableError as exc:
        return pd.DataFrame(columns=list(Candidate.__dataclass_fields__)), [
            f"openFDA unavailable for {drug!r}: {exc} (retry later; not evidence of absence)."]
    if not labels:
        try:
            labels = (dailymed or DailyMedLabels()).labels(drug, max_labels)
        except (DataSourceUnavailableError, ET.ParseError) as exc:
            notes.append(f"DailyMed fallback failed for {drug!r}: {exc}")
            labels = []
        if labels:
            notes.append(f"No openFDA label for {drug!r}; used DailyMed SPL documents.")
    if not labels:
        return pd.DataFrame(columns=list(Candidate.__dataclass_fields__)), notes + [
            f"No FDA label found for generic name {drug!r} (openFDA or DailyMed)."]
    rows: list[Candidate] = []
    for lab in labels:
        of = lab.get("openfda", {})
        meta = {"drug": drug, "set_id": lab.get("set_id", ""),
                "effective_time": lab.get("effective_time", ""),
                "manufacturer": "; ".join(of.get("manufacturer_name", [])),
                "label_url": f"https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid="
                             f"{lab.get('set_id', '')}"}
        used = False
        for sec in SECTIONS:
            text = " ".join(lab.get(sec, []) or [])
            if text:
                rows += extract_candidates(text, meta, f"{sec} (DailyMed SPL)" if
                                           lab.get("source") == "dailymed" else sec)
                used = True
                break  # 'pharmacokinetics' preferred; fall back to clinical pharmacology
        if not used:
            notes.append(f"Label {meta['set_id']} has no pharmacokinetics section.")
    df = pd.DataFrame([asdict(r) for r in rows],
                      columns=list(Candidate.__dataclass_fields__))
    notes.append(f"{len(df)} candidate values from {len(labels)} label(s); every candidate "
                 "requires curator review before use.")
    return df.drop_duplicates(subset=["parameter_guess", "value", "unit", "sentence"]), notes
