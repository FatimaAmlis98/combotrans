"""Experimental effective concentrations and exposure ratios.

A single IC50 does not describe combination activity, so the comparison is made on the
**combination dose matrix** itself:

* *Effective cells*: combination cells whose mean inhibition reaches the target level
  (default 50 %).
* *Synergistic effective cells*: effective cells whose Bliss synergy also exceeds the
  synergy threshold (is synergy present at those concentrations?).
* For every such cell and each drug: exposure ratio = experimental concentration / human
  reference concentration (unbound Cmax preferred, total Cmax otherwise).
* The *limiting ratio* of a cell is the larger of the two drugs' ratios (both drugs must be
  achievable simultaneously). The most favourable cell is the one with the smallest
  limiting ratio.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from combotrans.efficacy.matrix import DoseMatrix
from combotrans.pharmacokinetics.exposure import DrugPKSummary


@dataclass
class CellExposure:
    conc_a_um: float
    conc_b_um: float
    inhibition: float
    bliss_synergy: float | None
    ratio_a: float | None
    ratio_b: float | None
    basis_a: str | None
    basis_b: str | None

    @property
    def limiting_ratio(self) -> float | None:
        vals = [r for r in (self.ratio_a, self.ratio_b) if r is not None]
        if len(vals) < 2:
            return None
        return max(vals)


@dataclass
class ExposureComparison:
    target_inhibition: float
    n_effective_cells: int
    effective_conc_range_a: tuple[float, float] | None
    effective_conc_range_b: tuple[float, float] | None
    best_cell: CellExposure | None
    best_synergistic_cell: CellExposure | None
    cells: list[CellExposure] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        def c(x: CellExposure | None):
            if x is None:
                return None
            d = x.__dict__.copy()
            d["limiting_ratio"] = x.limiting_ratio
            return d
        return {"target_inhibition": self.target_inhibition,
                "n_effective_cells": self.n_effective_cells,
                "effective_conc_range_a_um": self.effective_conc_range_a,
                "effective_conc_range_b_um": self.effective_conc_range_b,
                "best_cell": c(self.best_cell),
                "best_synergistic_cell": c(self.best_synergistic_cell),
                "cells": [c(x) for x in self.cells], "notes": self.notes}


def reference_concentration(pk: DrugPKSummary) -> tuple[float | None, str | None]:
    if pk.cmax_unbound_um is not None:
        return pk.cmax_unbound_um, "unbound_cmax"
    if pk.cmax_total_um is not None:
        return pk.cmax_total_um, "total_cmax"
    return None, None


def compare_matrix_to_pk(
    m: DoseMatrix,
    pk_a: DrugPKSummary,
    pk_b: DrugPKSummary,
    bliss: np.ndarray | None,
    target_inhibition: float = 0.5,
    synergy_threshold: float = 10.0,
) -> ExposureComparison:
    ref_a, basis_a = reference_concentration(pk_a)
    ref_b, basis_b = reference_concentration(pk_b)
    cells: list[CellExposure] = []
    for i in range(1, len(m.conc_a)):
        for j in range(1, len(m.conc_b)):
            y = m.mean[i, j]
            if not np.isfinite(y) or y < target_inhibition:
                continue
            a, b = float(m.conc_a[i]), float(m.conc_b[j])
            syn = None if bliss is None or not np.isfinite(bliss[i, j]) else float(bliss[i, j])
            cells.append(CellExposure(
                conc_a_um=a, conc_b_um=b, inhibition=float(y), bliss_synergy=syn,
                ratio_a=a / ref_a if ref_a else None, ratio_b=b / ref_b if ref_b else None,
                basis_a=basis_a, basis_b=basis_b))
    notes = []
    if not cells:
        notes.append(f"No combination cell reached {target_inhibition:.0%} inhibition.")
    scored = [c for c in cells if c.limiting_ratio is not None]
    best = min(scored, key=lambda c: c.limiting_ratio) if scored else None
    syn_cells = [c for c in scored if c.bliss_synergy is not None and
                 c.bliss_synergy > synergy_threshold]
    best_syn = min(syn_cells, key=lambda c: c.limiting_ratio) if syn_cells else None
    ra = (min(c.conc_a_um for c in cells), max(c.conc_a_um for c in cells)) if cells else None
    rb = (min(c.conc_b_um for c in cells), max(c.conc_b_um for c in cells)) if cells else None
    return ExposureComparison(target_inhibition, len(cells), ra, rb, best, best_syn, cells, notes)
