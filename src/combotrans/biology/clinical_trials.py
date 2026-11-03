"""ClinicalTrials.gov (API v2) integration.

Searches registered studies whose interventions include **both** drugs. The result is
evidence of *registration* (and, where ``hasResults`` is true, that results were posted);
it is never interpreted as evidence that the combination works. Trial phase, status and
results availability are recorded separately so the evidence hierarchy can distinguish:
registered → completed → results posted → (published outcome / approval: not inferred).
"""

from __future__ import annotations

from datetime import date

import httpx

from combotrans.biology.http import CachedClient
from combotrans.core.enums import EvidenceLevel
from combotrans.core.models import ClinicalTrialRecord

BASE = "https://clinicaltrials.gov/api/v2/studies"


class ClinicalTrialsClient:
    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("clinicaltrials", transport, cache)
        self.provenance: list[dict] = []

    def search_combination(self, drug_a: str, drug_b: str, condition: str | None = None,
                           max_pages: int = 3) -> list[ClinicalTrialRecord]:
        params = {"query.intr": f"{drug_a} AND {drug_b}", "pageSize": 100,
                  "fields": "NCTId,BriefTitle,Phase,OverallStatus,Condition,InterventionName,"
                            "HasResults"}
        if condition:
            params["query.cond"] = condition
        out: list[ClinicalTrialRecord] = []
        token = None
        for _ in range(max_pages):
            p = dict(params)
            if token:
                p["pageToken"] = token
            payload, prov = self.http.get_json(BASE, p)
            self.provenance.append(prov)
            for s in (payload or {}).get("studies", []):
                ps = s.get("protocolSection", {})
                interventions = [i.get("name", "") for i in
                                 ps.get("armsInterventionsModule", {}).get("interventions", [])]
                low = " ".join(interventions).lower()
                # require both drug names among the listed interventions
                if drug_a.lower() not in low or drug_b.lower() not in low:
                    continue
                nct = ps.get("identificationModule", {}).get("nctId")
                out.append(ClinicalTrialRecord(
                    nct_id=nct, title=ps.get("identificationModule", {}).get("briefTitle", ""),
                    phases=ps.get("designModule", {}).get("phases", []) or [],
                    overall_status=ps.get("statusModule", {}).get("overallStatus"),
                    conditions=ps.get("conditionsModule", {}).get("conditions", []) or [],
                    interventions=interventions, has_results=bool(s.get("hasResults")),
                    source_url=f"https://clinicaltrials.gov/study/{nct}",
                    accessed=date.today()))
            token = (payload or {}).get("nextPageToken")
            if not token:
                break
        return out


def clinical_evidence_level(trials: list[ClinicalTrialRecord]) -> tuple[EvidenceLevel | None,
                                                                         list[str]]:
    """Highest level justified by registry metadata alone: at most CLINICAL_TRIAL_REGISTERED.

    Posted results are flagged for manual review but not converted into an outcome level,
    because registry results do not state whether the combination was beneficial.
    """
    if not trials:
        return None, ["No registered trial of the combination was found."]
    notes = [f"{len(trials)} registered trial(s); registration is not evidence of efficacy."]
    with_results = [t.nct_id for t in trials if t.has_results]
    if with_results:
        notes.append("Results posted for: " + ", ".join(with_results) +
                     " — requires manual review; not interpreted automatically.")
    phases = sorted({p for t in trials for p in t.phases})
    notes.append("Phases: " + (", ".join(phases) or "not stated"))
    return EvidenceLevel.CLINICAL_TRIAL_REGISTERED, notes
