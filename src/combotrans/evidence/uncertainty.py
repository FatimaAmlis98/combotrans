"""Evidence completeness and uncertainty bookkeeping.

Completeness is a checklist per dimension (each item true/false) and the reported value is
the fraction of items present. It measures *how much* of the expected evidence exists, not
how good it is; quality and uncertainty are reported separately and completeness is never
used to raise a classification.
"""

from __future__ import annotations

COMPLETENESS_ITEMS = {
    "efficacy": ["combination_measurements", "monotherapy_a", "monotherapy_b",
                 "full_dose_matrix", "biological_replicates", "acceptable_curve_fits"],
    "exposure": ["cmax_a", "cmax_b", "unbound_a", "unbound_b", "half_life_a", "half_life_b",
                 "exposure_duration_known"],
    "selectivity": ["normal_model_tested", "normal_combination_tested", "comparable_assay",
                    "shared_dose_grid"],
    "reproducibility": ["multiple_experiments", "multiple_independent_units",
                        "standard_errors_available", "schedule_known"],
}


def completeness(items: dict[str, bool]) -> float:
    return sum(bool(v) for v in items.values()) / len(items) if items else 0.0


def overall_completeness(per_dim: dict[str, float]) -> float:
    return sum(per_dim.values()) / len(per_dim) if per_dim else 0.0
