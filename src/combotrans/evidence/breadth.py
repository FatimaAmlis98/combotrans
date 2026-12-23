"""Breadth of synergy across tested units — the dimension of implementation plan §7 (D2).

Pre-specified in ``docs/validation_protocol.md`` **Addendum I** (2026-12-23), before any
breadth value was computed, with the ``breadth`` block of ``configs/evidence_rules.yaml``.
This module implements that addendum and nothing else: no threshold here is derived, fitted
or chosen from data, and every cut-off is read from the configuration rather than written
into the code.

**The direction is inverted.** This is the one dimension of the framework where the
favourable status is the *lower* value: synergy seen across unrelated tumour types suggests
non-specificity, hence likely clinical toxicity. ``narrow`` is favourable, ``broad`` is
unfavourable. (Christian Meyer, St Jude, Dec 2026; Meyer CT et al. *Med* 2026;7(5):101103.)

**Two quantities, never collapsed into one** (Addendum I "Units"):

* **panel-level breadth** on NCI-ALMANAC — unit = one of the nine NCI-60 tissue panels;
* **cell-line-level breadth** on O'Neil — unit = one cell line.

They are computed by the same functions but are reported separately everywhere, and a
cell-line-level fraction is labelled as breadth *across lines*, never as tissue breadth:
O'Neil's 39 lines span far fewer than 39 tissues, so the distinct-tissue count travels with
the fraction (:attr:`BreadthResult.n_tissues`).

**The denominator travels with the numerator.** Every rendering of a fraction in this module
— :meth:`BreadthResult.describe`, the dimension's ``uncertainty`` list, the CSV and JSON
writers — carries ``synergistic/tested``. Addendum I forbids a bare fraction: a pair
synergistic in 3 of 3 panels and one synergistic in 7 of 9 are not the same evidence.

**Exact comparisons.** 1/3 and 2/3 are not representable in binary, so the status is decided
on :class:`~fractions.Fraction` arithmetic: the configured floats are recovered as the
rationals they are meant to be and compared exactly against ``k/n``. A float comparison can
drop 3/9 or 6/9 out of the status Addendum I pre-specifies for them, and the same exactness
is what lets the pre-specified sensitivity grid run (1/3, 1/2) and (1/4, 3/4) without
rounding either.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np
import pandas as pd

from combotrans.config import analysis_defaults, evidence_rules
from combotrans.core.enums import TranslationalCategory
from combotrans.evidence.models import DimensionAssessment
from combotrans.evidence.prioritization import CATEGORY_ORDER
from combotrans.evidence.uncertainty import completeness
from combotrans.reproducibility.agreement import wilson

#: Breadth statuses. ``insufficient`` is applied first and overrides the cut-offs.
NARROW, CONTEXT_DEPENDENT, BROAD, INSUFFICIENT = (
    "narrow", "context_dependent", "broad", "insufficient")
STATUSES = (NARROW, CONTEXT_DEPENDENT, BROAD, INSUFFICIENT)

#: Addendum I "Effect on the category": narrow never promotes, context_dependent changes
#: nothing, broad demotes. The direction is inverted relative to every other dimension.
BREADTH_DIRECTION = {
    NARROW: "favourable",
    CONTEXT_DEPENDENT: "context_dependent",
    BROAD: "unfavourable",
    INSUFFICIENT: "insufficient",
}

#: Ordinal order used by the demotion rule, lowest classified category last.
_ORDER_BY_SCORE = {v: k for k, v in CATEGORY_ORDER.items()}
_LOWEST_CLASSIFIED = min(
    (s for c, s in CATEGORY_ORDER.items() if c != TranslationalCategory.UNCLASSIFIED.value),
)


def breadth_rules(rules: Mapping | None = None) -> dict:
    """The ``breadth`` block of ``configs/evidence_rules.yaml``.

    Accepts either the whole rule set or the ``breadth`` block itself, so that a caller can
    pass on whatever it already holds without unwrapping it twice.
    """
    r = dict(rules) if rules is not None else dict(evidence_rules())
    if "max_narrow_fraction" in r:
        return r
    if "breadth" not in r:
        raise KeyError("evidence_rules.yaml has no 'breadth' block (Addendum I)")
    return dict(r["breadth"])


def synergy_threshold_pp() -> float:
    """The existing ``synergy_threshold`` (10 pp), which breadth inherits unchanged.

    It lives in ``configs/analysis_defaults.yaml`` with the rest of the efficacy settings;
    Addendum I inherits it rather than restating it, so there is one value and not two.
    """
    return float(analysis_defaults()["efficacy"]["synergy_threshold"])


def unit_is_synergistic(values: Sequence[float], threshold: float) -> bool | None:
    """Addendum I: a tested unit is synergistic when the **median** of its estimable
    per-matrix mean Bliss values is **strictly greater** than ``threshold``.

    The median, not the mean and not "any matrix in the unit": an ALMANAC panel holds five
    to nine cell lines and an O'Neil cell line four blocks, so an any-matrix rule would make
    breadth grow with how many matrices a unit happens to contain — a property of the
    screen's construction, not of the drug pair.

    Returns ``None`` when the unit has no estimable value, i.e. is **not tested**.
    """
    v = np.asarray([x for x in values], dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return None
    return bool(np.median(v) > threshold)


def breadth_status(n_synergistic: int, n_tested: int, n_tissues: int,
                   rules: Mapping | None = None) -> tuple[str, list[str]]:
    """Status of one pair from its counts, with the reasons that produced it.

    The insufficient gates are applied **first** and override the cut-offs
    (Addendum I "Cut-offs"): untested is not the same as negative, so a pair tested in one
    tissue returns ``insufficient``, never ``narrow``.
    """
    r = breadth_rules(rules)
    min_units = int(r["min_tested_units"])
    min_tissues = int(r["min_tested_tissues"])
    reasons: list[str] = []
    if n_tested < min_units:
        reasons.append(f"{n_tested} tested unit(s), fewer than the {min_units} at which no "
                       "single unit can move the pair between narrow and broad")
    if n_tissues < min_tissues:
        reasons.append(f"tested units span {n_tissues} distinct tissue(s), fewer than "
                       f"{min_tissues}: untested is not the same as negative")
    if reasons:
        return INSUFFICIENT, reasons

    lo, hi = cutoffs(r)
    k, n = int(n_synergistic), int(n_tested)
    status = _bare_status(k, n, lo, hi)
    reasons.append(f"{k}/{n} tested units synergistic ({k / n:.2f}); "
                   f"narrow at f <= {lo}, broad at f >= {hi}, both bounds inclusive")
    caveat_below = int(r.get("low_denominator_caveat_below", 0) or 0)
    if n < caveat_below:
        flip = _units_to_change_status(k, n, lo, hi)
        reasons.append(f"LOW DENOMINATOR ({n} tested units): a change of {flip} unit(s) "
                       "would alter the status")
    return status, reasons


def cutoffs(rules: Mapping | None = None) -> tuple[Fraction, Fraction]:
    """The configured cut-offs as exact rationals.

    ``configs/evidence_rules.yaml`` stores 1/3 and 2/3 as the nearest doubles; those are
    recovered here as the rationals they stand for, so that 3/9 is narrow and 6/9 is broad
    as Addendum I pre-specifies, with no value falling in a gap.
    """
    r = breadth_rules(rules)
    lo = Fraction(float(r["max_narrow_fraction"])).limit_denominator(1000)
    hi = Fraction(float(r["min_broad_fraction"])).limit_denominator(1000)
    if lo > hi:
        raise ValueError(f"breadth cut-offs are inverted: narrow {lo} > broad {hi}")
    return lo, hi


def _bare_status(k: int, n: int, lo: Fraction, hi: Fraction) -> str:
    f = Fraction(k, n)
    if f <= lo:
        return NARROW
    if f >= hi:
        return BROAD
    return CONTEXT_DEPENDENT


def _units_to_change_status(k: int, n: int, lo: Fraction, hi: Fraction) -> int:
    """Smallest number of units whose flip changes the status, at this denominator."""
    now = _bare_status(k, n, lo, hi)
    for d in range(1, n + 1):
        for alt in (k - d, k + d):
            if 0 <= alt <= n and _bare_status(alt, n, lo, hi) != now:
                return d
    return n


@dataclass
class BreadthResult:
    """Breadth of one drug pair in one screen, at one unit level."""

    pair: str
    screen: str
    unit_type: str  # "panel" | "cell_line"
    n_tested: int
    n_synergistic: int
    n_tissues: int
    status: str
    n_units_without_tissue: int = 0
    reasons: list[str] = field(default_factory=list)
    synergistic_units: list[str] = field(default_factory=list)
    tested_units: list[str] = field(default_factory=list)
    synergy_threshold: float = 10.0

    @property
    def fraction(self) -> float | None:
        return None if self.n_tested == 0 else self.n_synergistic / self.n_tested

    @property
    def direction(self) -> str:
        return BREADTH_DIRECTION[self.status]

    @property
    def wilson_ci(self) -> tuple[float | None, float | None]:
        """Wilson 95 % interval on the fraction (Addendum I reporting item 2)."""
        return wilson(self.n_synergistic, self.n_tested)

    def describe(self) -> str:
        """One line, denominator always present (Addendum I: never a bare fraction)."""
        if self.n_tested == 0:
            return (f"{self.status}: no tested {self.unit_type} in {self.screen} "
                    f"(0 tested units)")
        lo, hi = self.wilson_ci
        ci = "" if lo is None else f", Wilson 95% CI {lo:.2f} to {hi:.2f}"
        tis = (f", at least {self.n_tissues} distinct tissue term(s) "
               f"({self.n_units_without_tissue} tested unit(s) unannotated)"
               if self.n_units_without_tissue else
               f", {self.n_tissues} distinct tissue(s)")
        label = ("breadth across cell lines" if self.unit_type == "cell_line"
                 else "breadth across panels")
        return (f"{self.screen} {label}: {self.status}, "
                f"{self.n_synergistic}/{self.n_tested} {self.unit_type}s synergistic "
                f"({self.fraction:.2f}{ci}){tis}")

    def to_row(self) -> dict:
        lo, hi = self.wilson_ci
        return {
            "pair": self.pair, "screen": self.screen, "unit_type": self.unit_type,
            "n_synergistic": self.n_synergistic, "n_tested": self.n_tested,
            "fraction": self.fraction, "wilson_low": lo, "wilson_high": hi,
            "n_tissues": self.n_tissues,
            "n_units_without_tissue": self.n_units_without_tissue,
            "status": self.status,
            "direction": self.direction, "synergy_threshold_pp": self.synergy_threshold,
            "synergistic_units": "|".join(self.synergistic_units),
            "tested_units": "|".join(self.tested_units),
            "reasons": " ; ".join(self.reasons),
        }


def compute_breadth(blocks: pd.DataFrame, *, screen: str, unit_type: str,
                    pair_col: str = "pair", unit_col: str = "unit",
                    tissue_col: str = "tissue", value_col: str = "Bliss",
                    matrix_col: str | None = None,
                    synergy_threshold: float | None = None,
                    rules: Mapping | None = None) -> list[BreadthResult]:
    """Breadth for every pair in ``blocks``.

    ``blocks`` is one row per *matrix* (an ALMANAC/O'Neil dose block), carrying the pair,
    the unit the matrix belongs to, that unit's tissue and the matrix's mean Bliss. Rows
    whose value is not estimable are dropped per unit; a unit with no estimable value is
    **not tested** and enters neither the numerator nor the denominator.
    """
    r = breadth_rules(rules)
    threshold = float(synergy_threshold if synergy_threshold is not None
                      else synergy_threshold_pp())
    out: list[BreadthResult] = []
    for pair, g in blocks.groupby(pair_col, sort=True):
        tested, synergistic, tissues, unannotated = [], [], set(), 0
        for unit, gu in g.groupby(unit_col, sort=True):
            call = unit_is_synergistic(gu[value_col].to_numpy(), threshold)
            if call is None:
                continue  # not tested: no estimable per-matrix value
            tested.append(str(unit))
            known = {str(t) for t in gu[tissue_col].dropna().unique() if str(t).strip()}
            if known:
                tissues.update(known)
            else:
                # A tested unit whose tissue is not annotated is counted, and the pair's
                # distinct-tissue number is then a LOWER BOUND, never a 0 and never a
                # tissue of its own.
                unannotated += 1
            if call:
                synergistic.append(str(unit))
        status, reasons = breadth_status(len(synergistic), len(tested), len(tissues), r)
        if unannotated:
            reasons.append(f"{unannotated} tested unit(s) have no tissue annotation, so "
                           f"{len(tissues)} is a lower bound on the distinct tissues")
        out.append(BreadthResult(
            pair=str(pair), screen=screen, unit_type=unit_type,
            n_tested=len(tested), n_synergistic=len(synergistic), n_tissues=len(tissues),
            status=status, n_units_without_tissue=unannotated, reasons=reasons,
            synergistic_units=synergistic, tested_units=tested,
            synergy_threshold=threshold))
    return out


def breadth_table(results: Iterable[BreadthResult]) -> pd.DataFrame:
    rows = [r.to_row() for r in results]
    cols = list(BreadthResult("", "", "", 0, 0, 0, INSUFFICIENT).to_row())
    return pd.DataFrame(rows, columns=cols)


# --------------------------------------------------------------------------- modifier


def apply_breadth_modifier(category: TranslationalCategory | str, breadth_status_value: str,
                           rules: Mapping | None = None
                           ) -> tuple[TranslationalCategory, list[str]]:
    """Addendum I "Effect on the category": breadth is a **modifier**, never a fifth
    dimension of the STRONG rule.

    1. ``broad`` demotes by exactly ``demotion_steps`` ordinal step(s) of
       :data:`~combotrans.evidence.prioritization.CATEGORY_ORDER`, never below the lowest
       classified category;
    2. ``narrow`` never promotes and ``context_dependent`` changes nothing;
    3. ``insufficient`` is recorded and reported but does **not** count towards
       ``categories.max_insufficient_dimensions_for_classification`` — that coupling is
       handled by *not* passing breadth into :func:`~combotrans.evidence.integration.classify`
       at all, and is the user's to override (Addendum I item 3).

    ``unclassified`` is never demoted: it is the output of R0 (QC does not support the
    analysis), not a rung of the ladder.
    """
    r = breadth_rules(rules)
    cat = TranslationalCategory(category) if isinstance(category, str) else category
    if breadth_status_value != BROAD:
        return cat, []
    if cat == TranslationalCategory.UNCLASSIFIED:
        return cat, ["broad breadth: not demoted, the combination is unclassified "
                     "(efficacy QC does not support the analysis)"]
    steps = int(r.get("demotion_steps", 1))
    score = CATEGORY_ORDER[cat.value]
    new_score = max(score - steps, _LOWEST_CLASSIFIED)
    new = TranslationalCategory(_ORDER_BY_SCORE[new_score])
    if new == cat:
        return cat, [f"broad breadth (unfavourable): already at the lowest classified "
                     f"category ({cat.value}), not demoted further"]
    return new, [f"broad breadth (unfavourable): demoted {score - new_score} step(s), "
                 f"{cat.value} -> {new.value}"]


def breadth_dimension(result: BreadthResult) -> DimensionAssessment:
    """A :class:`DimensionAssessment`-shaped record for the report writers.

    ``dimension`` is deliberately **not** one of the four names the ``DimensionAssessment``
    model accepts, because breadth is a modifier and not a dimension of the STRONG rule;
    this returns a plain object with the same fields via ``model_construct`` so that the
    report writers can render it without breadth entering :func:`classify`.
    """
    items = {
        "units_tested": result.n_tested > 0,
        "enough_units_for_a_status": result.status != INSUFFICIENT,
        "more_than_one_tissue": result.n_tissues >= 2,
        "denominator_above_low_caveat": result.n_tested >= 6,
    }
    lo, hi = result.wilson_ci
    unc = [result.describe()]
    if lo is not None:
        unc.append(f"The interval, not the status, is what a reader should weigh: "
                   f"Wilson 95% CI {lo:.2f} to {hi:.2f} on {result.n_synergistic}/"
                   f"{result.n_tested}.")
    limitations = [
        "Breadth cut-offs (1/3, 2/3) are documented heuristics, calibrated against nothing "
        "(Addendum I). No empirical result supports them over (1/4, 3/4).",
        f"Breadth inherits the {result.synergy_threshold:g} pp synergy threshold; V9 found "
        "no threshold qualifying to replace it, which is not the same as establishing it.",
        "Nothing here is validated against a clinical outcome. A broad status means synergy "
        "was seen in most of the units tested, and nothing more.",
    ]
    if result.unit_type == "cell_line":
        limitations.append(
            f"Cell-line-level breadth is breadth across lines, not across tissues: these "
            f"{result.n_tested} line(s) span {result.n_tissues} distinct tissue(s).")
    else:
        limitations.append(
            "An ALMANAC panel's call is a median over five to nine cell lines with one "
            "biological replicate each, all from one publication, so matrices within a "
            "panel are not independent repeats.")
    return DimensionAssessment.model_construct(
        dimension="breadth", status=result.status, direction=result.direction,
        rationale=result.reasons, supporting_records=result.tested_units,
        completeness=completeness(items), completeness_items=items,
        study_quality=f"{result.n_tested} tested {result.unit_type}(s) in {result.screen}",
        uncertainty=unc, conflicts=[], limitations=limitations)
