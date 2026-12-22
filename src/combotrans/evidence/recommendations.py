"""Experimental follow-up recommendations generated from detected gaps.

Each recommendation is instantiated with the specifics of the gap (drugs, cell line,
conditions, missing parameters). Combinations without a given gap never receive that
recommendation.
"""

from __future__ import annotations

from combotrans.core.enums import GapCategory
from combotrans.evidence.models import EvidenceGap


def recommend(gap: EvidenceGap, drug_a: str, drug_b: str, cell_line: str) -> str:
    d = gap.details
    cond = []
    if d.get("duration_h"):
        cond.append(f"{d['duration_h']:g} h exposure")
    if d.get("assay"):
        cond.append(f"the same readout ({d['assay']})")
    cond_txt = f", using {', '.join(cond)}" if cond else ""
    c = gap.category
    if c == GapCategory.MISSING_NORMAL_CELL:
        existing = d.get("normal_models") or []
        extra = (f" Existing normal models ({', '.join(existing)}) were tested with single "
                 "agents only; extend them to the combination." if existing else "")
        off = d.get("off_compartment_models") or []
        off_txt = (f" The available comparators ({', '.join(off)}) are out of compartment and "
                   "are reported as context only." if off else "")
        # Deliberately NOT tissue-matched: see selectivity/toxicity_evidence.py and
        # configs/evidence_rules.yaml -> selectivity.permitted_comparator_tissues.
        return (f"Conduct normal-cell dose-response testing of {drug_a} + {drug_b} "
                f"(full matrix with both monotherapies) on a haematopoietic readout "
                f"(bone-marrow colony-forming units, or primary mononuclear cells) and on a "
                f"gut-epithelial readout{cond_txt}, to determine whether the activity observed "
                f"in {cell_line} is selective. A tissue-matched non-malignant model is not "
                f"preferable here: the dose-limiting toxicities of cancer medicines are "
                f"frequently in tissues other than the tumour's origin, so a tissue-matched "
                f"model measures the wrong compartment.{off_txt}{extra}")
    if c == GapCategory.NONCOMPARABLE_SELECTIVITY:
        return (f"Repeat the normal-cell experiment under conditions matched to the {cell_line} "
                f"experiment{cond_txt} and on a shared concentration grid, so that cancer and "
                "normal responses can be compared directly.")
    if c == GapCategory.MISSING_PK:
        return (f"Curate human pharmacokinetic data for {d['drug']} (Cmax, AUC, half-life, "
                "plasma protein binding, dose, route, regimen, population) from the drug label, "
                "regulatory review or peer-reviewed PK studies, with citations.")
    if c == GapCategory.MISSING_UNBOUND_EXPOSURE:
        return (f"Obtain the plasma unbound fraction (or unbound Cmax) of {d['drug']} and compare "
                "the unbound exposure profile with the experimental concentration-time profile.")
    if c == GapCategory.EXPOSURE_INCOMPATIBILITY:
        return (f"Test {drug_a} + {drug_b} at concentrations at or below unbound human Cmax "
                "(extend the dose matrix downwards) to determine whether synergy persists at "
                "clinically achievable exposures; consider schedules that match human "
                "concentration-time profiles.")
    if c == GapCategory.MISSING_MONOTHERAPY_CONTROLS:
        return (f"Include full single-agent dose series of {drug_a} and {drug_b} on the same "
                f"plates as the combination in {cell_line}, so that non-interaction "
                "expectations can be computed.")
    if c == GapCategory.INSUFFICIENT_DOSE_COVERAGE:
        return (f"Extend the dose matrix for {drug_a} + {drug_b} in {cell_line} to at least "
                f"5×5 log-spaced concentrations spanning each drug's EC50 (current design: "
                f"{d.get('design', 'unknown')}, {d.get('n_conc_a', '?')}×{d.get('n_conc_b', '?')})"
                " to support curve-based (Loewe/ZIP) analysis.")
    if c == GapCategory.INSUFFICIENT_REPLICATION:
        return (f"Repeat {drug_a} + {drug_b} in {cell_line} in an independent biological "
                "experiment (different day/passage, ideally a different laboratory) using a "
                "matched dose matrix and validated monotherapy controls; add at least one "
                "additional cancer model of the same type.")
    if c == GapCategory.CONFLICTING_EVIDENCE:
        return ("Investigate sources of disagreement between studies (cell-line identity and "
                "passage, assay, exposure duration, schedule, dose range) and perform a "
                "harmonised replication under pre-specified conditions.")
    if c == GapCategory.INCONSISTENT_MODELS:
        return (f"Characterise which cancer models respond to {drug_a} + {drug_b} (e.g. by "
                "molecular subtype) before generalising; test additional models of the "
                "responsive and non-responsive groups.")
    if c == GapCategory.MISSING_SCHEDULE:
        return (f"Report the treatment schedule and evaluate simultaneous and sequential "
                f"({drug_a}→{drug_b}, {drug_b}→{drug_a}) administration to determine whether "
                "activity depends on treatment order.")
    if c == GapCategory.MISSING_BIOLOGICAL_CONTEXT:
        return (f"Annotate drug targets (e.g. ChEMBL mechanisms) and retrieve {cell_line} "
                "molecular context (DepMap) to support biological interpretation.")
    if c == GapCategory.UNCERTAIN_DRUG_IDENTITY:
        return (f"Resolve the identity of {d.get('drug')} to a structure-level identifier "
                "(ChEMBL ID / InChIKey, salt form) before interpreting results.")
    if c == GapCategory.INCOMPLETE_PROVENANCE:
        return ("Record the publication / dataset of origin for every experiment so that "
                "independent studies can be distinguished from re-analyses.")
    return "Obtain the missing evidence described."


def attach_recommendations(gaps: list[EvidenceGap], drug_a: str, drug_b: str, cell_line: str
                           ) -> list[EvidenceGap]:
    return [g.model_copy(update={"recommendation": recommend(g, drug_a, drug_b, cell_line)})
            for g in gaps]
