"""Breadth of synergy: every rule of validation protocol Addendum I, checked literally.

The addendum fixes the cut-offs *before* any value was computed, so the point of these
tests is that the code cannot drift away from the document: the integer boundaries on nine
panels, the two insufficiency gates, the inverted direction, and the modifier that demotes
by one step and never promotes.
"""

import pandas as pd
import pytest

from combotrans.core.enums import TranslationalCategory
from combotrans.evidence.breadth import (
    BROAD,
    CONTEXT_DEPENDENT,
    INSUFFICIENT,
    NARROW,
    BreadthResult,
    apply_breadth_modifier,
    breadth_dimension,
    breadth_rules,
    breadth_status,
    breadth_table,
    compute_breadth,
    cutoffs,
    synergy_threshold_pp,
    unit_is_synergistic,
)

# --------------------------------------------------------------- the cut-offs as written


@pytest.mark.parametrize("k, expected", [
    (0, NARROW), (1, NARROW), (2, NARROW), (3, NARROW),          # f <= 1/3, inclusive
    (4, CONTEXT_DEPENDENT), (5, CONTEXT_DEPENDENT),              # 1/3 < f < 2/3
    (6, BROAD), (7, BROAD), (8, BROAD), (9, BROAD),              # f >= 2/3, inclusive
])
def test_nine_panel_boundaries_are_exactly_addendum_i(k, expected):
    """"<= 3 of 9 is narrow, >= 6 of 9 is broad, 4 and 5 of 9 are context-dependent."""
    status, _ = breadth_status(k, 9, n_tissues=9)
    assert status == expected


def test_the_two_inclusive_bounds_are_not_lost_to_floating_point():
    """3/9 and 6/9 are the values a float comparison drops; they must not fall in a gap."""
    assert breadth_status(3, 9, 9)[0] == NARROW
    assert breadth_status(6, 9, 9)[0] == BROAD
    assert breadth_status(1, 3, 3)[0] == INSUFFICIENT  # n < 4, gate first
    assert breadth_status(2, 6, 6)[0] == NARROW
    assert breadth_status(4, 6, 6)[0] == BROAD
    # every denominator up to 60: no pair of adjacent counts may both be unclassified
    for n in range(4, 61):
        for k in range(n + 1):
            assert breadth_status(k, n, n)[0] in (NARROW, CONTEXT_DEPENDENT, BROAD)


def test_configured_cutoffs_are_recovered_as_exact_thirds():
    lo, hi = cutoffs()
    assert (lo.numerator, lo.denominator) == (1, 3)
    assert (hi.numerator, hi.denominator) == (2, 3)


def test_the_committed_config_still_says_what_addendum_i_fixed():
    r = breadth_rules()
    assert r["min_tested_units"] == 4
    assert r["min_tested_tissues"] == 2
    assert r["demotion_steps"] == 1
    assert r["insufficient_counts_towards_classification_limit"] is False
    assert r["low_denominator_caveat_below"] == 6
    assert synergy_threshold_pp() == 10.0


# ------------------------------------------------------------- insufficiency comes first


def test_insufficient_gates_are_applied_first_and_override_the_cutoffs():
    # 0/3 would be "narrow" on the fraction alone; three units is below the gate.
    status, reasons = breadth_status(0, 3, n_tissues=3)
    assert status == INSUFFICIENT
    assert "fewer than the 4" in " ".join(reasons)
    # 0/9 in a single tissue is insufficient, NEVER narrow: untested is not negative.
    status, reasons = breadth_status(0, 9, n_tissues=1)
    assert status == INSUFFICIENT
    assert "untested is not the same as negative" in " ".join(reasons)
    # and a broad fraction does not escape the gate either
    assert breadth_status(9, 9, n_tissues=1)[0] == INSUFFICIENT


def test_four_units_is_the_smallest_denominator_no_single_unit_can_flip():
    """Addendum I "Why a minimum of 4": at n = 4 a one-unit change always passes through
    context_dependent, and at n = 3 it would flip narrow straight to broad."""
    for k in range(5):
        for alt in (k - 1, k + 1):
            if not 0 <= alt <= 4:
                continue
            a, b = breadth_status(k, 4, 4)[0], breadth_status(alt, 4, 4)[0]
            assert {a, b} != {NARROW, BROAD}
    # at n = 3 the flip the gate exists to prevent is real, on the bare cut-offs
    lo, hi = cutoffs()
    from combotrans.evidence.breadth import _bare_status
    assert _bare_status(1, 3, lo, hi) == NARROW
    assert _bare_status(2, 3, lo, hi) == BROAD


def test_low_denominator_carries_the_mandatory_caveat_with_the_flip_count():
    _, reasons = breadth_status(2, 5, n_tissues=3)
    joined = " ".join(reasons)
    assert "LOW DENOMINATOR (5 tested units)" in joined
    assert "a change of 1 unit(s) would alter the status" in joined
    # at six units or more the caveat is gone
    assert "LOW DENOMINATOR" not in " ".join(breadth_status(3, 6, 3)[1])


# ------------------------------------------------------------------ the within-unit call


def test_unit_call_is_the_median_strictly_greater_than_the_threshold():
    assert unit_is_synergistic([5.0, 30.0, 30.0], 10.0) is True
    assert unit_is_synergistic([5.0, 5.0, 30.0], 10.0) is False
    assert unit_is_synergistic([10.0, 10.0, 10.0], 10.0) is False   # strictly greater
    assert unit_is_synergistic([10.001], 10.0) is True
    # an untested unit is None, and is neither numerator nor denominator
    assert unit_is_synergistic([], 10.0) is None
    assert unit_is_synergistic([float("nan")], 10.0) is None


def test_median_not_any_matrix_so_breadth_does_not_grow_with_unit_size():
    """Addendum I's stated reason for the median: an any-matrix rule would make breadth a
    property of how many cell lines a panel happens to hold."""
    big = [40.0] + [0.0] * 8   # one strongly synergistic line in a nine-line panel
    assert unit_is_synergistic(big, 10.0) is False
    assert max(big) > 10.0


# --------------------------------------------------------------------- end-to-end frames


def _blocks() -> pd.DataFrame:
    """Two pairs over four panels, two matrices each; A is broad, B is narrow."""
    rows = []
    calls = {"A": [30.0, 30.0, 30.0, 0.0], "B": [30.0, 0.0, 0.0, 0.0]}
    panels = ["Colon Cancer", "Melanoma", "Leukemia", "Renal Cancer"]
    for pair, values in calls.items():
        for panel, v in zip(panels, values, strict=True):
            rows += [{"pair": pair, "unit": panel, "tissue": panel, "Bliss": v},
                     {"pair": pair, "unit": panel, "tissue": panel, "Bliss": v + 1.0}]
    return pd.DataFrame(rows)


def test_compute_breadth_end_to_end_and_denominators_travel():
    res = {r.pair: r for r in compute_breadth(
        _blocks(), screen="almanac", unit_type="panel", synergy_threshold=10.0)}
    a, b = res["A"], res["B"]
    assert (a.n_synergistic, a.n_tested, a.status) == (3, 4, BROAD)
    assert (b.n_synergistic, b.n_tested, b.status) == (1, 4, NARROW)
    assert a.n_tissues == b.n_tissues == 4
    # the denominator is in every rendering of the fraction
    assert "3/4" in a.describe() and "panels synergistic" in a.describe()
    assert "Wilson 95% CI" in a.describe()
    row = a.to_row()
    assert row["n_synergistic"] == 3 and row["n_tested"] == 4
    assert breadth_table([a, b]).shape[0] == 2


def test_a_unit_with_no_estimable_value_is_not_tested_at_all():
    blocks = _blocks()
    blocks.loc[blocks["unit"] == "Renal Cancer", "Bliss"] = float("nan")
    res = {r.pair: r for r in compute_breadth(
        blocks, screen="almanac", unit_type="panel", synergy_threshold=10.0)}
    # A loses its one non-synergistic panel from the DENOMINATOR, not from the numerator
    assert (res["A"].n_synergistic, res["A"].n_tested) == (3, 3)
    assert res["A"].status == INSUFFICIENT          # now below the four-unit gate
    assert "Renal Cancer" not in res["A"].tested_units


def test_threshold_choice_moves_the_call_and_is_recorded_on_the_result():
    blocks = _blocks()
    at_12_5 = {r.pair: r for r in compute_breadth(
        blocks, screen="almanac", unit_type="panel", synergy_threshold=12.5)}
    assert at_12_5["A"].synergy_threshold == 12.5
    assert at_12_5["A"].n_synergistic == 3          # 30 pp clears 12.5 pp too


# ------------------------------------------------------------------- direction, modifier


def test_the_direction_is_inverted_broad_is_unfavourable():
    def r(status):
        return BreadthResult("A", "almanac", "panel", 9, 6, 9, status).direction
    assert r(NARROW) == "favourable"
    assert r(BROAD) == "unfavourable"
    assert r(CONTEXT_DEPENDENT) == "context_dependent"
    assert r(INSUFFICIENT) == "insufficient"


def test_broad_demotes_by_exactly_one_step_and_narrow_never_promotes():
    strong = TranslationalCategory.STRONG
    new, reasons = apply_breadth_modifier(strong, BROAD)
    assert new == TranslationalCategory.PROMISING_INCOMPLETE
    assert "demoted 1 step(s)" in reasons[0]
    for status in (NARROW, CONTEXT_DEPENDENT, INSUFFICIENT):
        assert apply_breadth_modifier(strong, status) == (strong, [])


def test_demotion_never_goes_below_the_lowest_classified_category():
    low = TranslationalCategory.INSUFFICIENT
    new, reasons = apply_breadth_modifier(low, BROAD)
    assert new == low
    assert "already at the lowest classified category" in reasons[0]


def test_unclassified_is_not_demoted_it_is_not_a_rung_of_the_ladder():
    new, reasons = apply_breadth_modifier(TranslationalCategory.UNCLASSIFIED, BROAD)
    assert new == TranslationalCategory.UNCLASSIFIED
    assert "not demoted" in reasons[0]


def test_every_step_of_the_ladder_demotes_to_its_neighbour():
    ladder = [TranslationalCategory.STRONG, TranslationalCategory.PROMISING_INCOMPLETE,
              TranslationalCategory.CONTEXT_DEPENDENT,
              TranslationalCategory.LIMITED_OR_CONFLICTING,
              TranslationalCategory.INSUFFICIENT]
    for here, below in zip(ladder, ladder[1:], strict=False):
        assert apply_breadth_modifier(here, BROAD)[0] == below


# ---------------------------------------------------------------------- reported record


def test_dimension_record_carries_the_denominator_and_the_limitations():
    res = BreadthResult("A | B", "oneil", "cell_line", n_tested=39, n_synergistic=30,
                        n_tissues=11, status=BROAD, reasons=["30/39"])
    dim = breadth_dimension(res)
    assert dim.dimension == "breadth"
    assert dim.direction == "unfavourable"
    assert any("30/39" in u for u in dim.uncertainty)
    assert any("Wilson 95% CI" in u for u in dim.uncertainty)
    joined = " ".join(dim.limitations)
    assert "calibrated against nothing" in joined
    assert "Nothing here is validated against a clinical outcome" in joined
    # cell-line-level breadth is labelled as breadth across lines, never tissue breadth
    assert "breadth across lines, not across tissues" in joined
    assert "breadth across cell lines" in res.describe()
    panel = breadth_dimension(BreadthResult("A | B", "almanac", "panel", 9, 6, 9, BROAD))
    assert "breadth across panels" in panel.uncertainty[0]
    assert any("not independent repeats" in x for x in panel.limitations)


def test_an_unannotated_tissue_makes_the_count_a_lower_bound_never_a_zero():
    blocks = _blocks()
    blocks.loc[blocks["unit"] == "Renal Cancer", "tissue"] = None
    res = {r.pair: r for r in compute_breadth(
        blocks, screen="oneil", unit_type="cell_line", synergy_threshold=10.0)}
    a = res["A"]
    assert a.n_tested == 4                 # the unit is still tested
    assert a.n_tissues == 3                # and is not a tissue of its own
    assert a.n_units_without_tissue == 1
    assert "at least 3 distinct tissue term(s)" in a.describe()
    assert any("lower bound" in r for r in a.reasons)
