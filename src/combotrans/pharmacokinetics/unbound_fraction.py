"""Unbound (free) concentration derivation.

    fu  = fraction unbound in plasma (0 < fu <= 1);  fu = 1 - PPB% / 100
    Cu  = C_total × fu

Only free drug is generally considered pharmacologically available. The derivation is
applied only when both inputs are plasma (or serum) measurements; when they come from
different sources/populations a caveat is attached. Concentration-dependent binding is not
modelled. Experimental media also contain serum proteins (e.g. 10 % FBS), so nominal
in-vitro concentrations are not fully unbound either — this is reported as a limitation,
not corrected.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from combotrans.core.exceptions import InsufficientDataError

PLASMA_LIKE = {"plasma", "serum"}


@dataclass
class UnboundDerivation:
    value_um: float
    method: str  # "reported" | "derived"
    inputs: dict
    caveats: list[str] = field(default_factory=list)


def fu_from_protein_binding(ppb_percent: float) -> float:
    if not 0 <= ppb_percent < 100:
        raise ValueError("protein binding must be in [0, 100)")
    return 1.0 - ppb_percent / 100.0


def derive_unbound(c_total_um: float, fu: float, total_rec: dict, fu_rec: dict
                   ) -> UnboundDerivation:
    if c_total_um is None or fu is None:
        raise InsufficientDataError("Total concentration and fraction unbound are both required")
    if not 0 < fu <= 1:
        raise ValueError(f"fraction unbound must be in (0, 1], got {fu}")
    caveats = []
    if str(total_rec.get("matrix", "plasma")).lower() not in PLASMA_LIKE or \
            str(fu_rec.get("matrix", "plasma")).lower() not in PLASMA_LIKE:
        raise InsufficientDataError("Unbound derivation requires plasma/serum measurements")
    if total_rec.get("source_citation") != fu_rec.get("source_citation"):
        caveats.append("Cmax and fraction unbound come from different sources.")
    if (total_rec.get("population") or "") != (fu_rec.get("population") or ""):
        caveats.append("Cmax and fraction unbound refer to different populations.")
    caveats.append("Assumes concentration-independent plasma protein binding.")
    return UnboundDerivation(
        value_um=c_total_um * fu, method="derived",
        inputs={"c_total_um": c_total_um, "fu": fu,
                "total_record": total_rec.get("record_id"), "fu_record": fu_rec.get("record_id")},
        caveats=caveats)
