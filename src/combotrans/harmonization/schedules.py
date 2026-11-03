"""Treatment-schedule normalisation.

Different schedules (simultaneous vs sequential, and the order of a sequence) are
biologically distinct and are never pooled unless explicitly stratified.
"""

from __future__ import annotations

import pandas as pd

from combotrans.core.enums import Schedule

_ALIASES: dict[str, Schedule] = {
    "simultaneous": Schedule.SIMULTANEOUS,
    "concurrent": Schedule.SIMULTANEOUS,
    "co-treatment": Schedule.SIMULTANEOUS,
    "cotreatment": Schedule.SIMULTANEOUS,
    "combined": Schedule.SIMULTANEOUS,
    "a_then_b": Schedule.A_THEN_B,
    "a->b": Schedule.A_THEN_B,
    "a>b": Schedule.A_THEN_B,
    "b_then_a": Schedule.B_THEN_A,
    "b->a": Schedule.B_THEN_A,
    "b>a": Schedule.B_THEN_A,
    "sequential": Schedule.SEQUENTIAL_UNSPECIFIED,
    "sequential_unspecified": Schedule.SEQUENTIAL_UNSPECIFIED,
    "overlapping": Schedule.OVERLAPPING,
    "unknown": Schedule.UNKNOWN,
    "": Schedule.UNKNOWN,
}


def normalize_schedule(value: object) -> Schedule:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return Schedule.UNKNOWN
    key = str(value).strip().lower().replace(" ", "")
    return _ALIASES.get(key, Schedule.UNKNOWN)


def swap_schedule(s: Schedule) -> Schedule:
    """Schedule after swapping drug A and B (A_THEN_B <-> B_THEN_A)."""
    if s == Schedule.A_THEN_B:
        return Schedule.B_THEN_A
    if s == Schedule.B_THEN_A:
        return Schedule.A_THEN_B
    return s
