"""Compute the regression snapshot (deterministic: bootstrap disabled).

Regenerate ONLY after an intentional, reviewed change to scientific calculations:
    python -m tests.regression.snapshot > tests/regression/expected_demo.json
"""

import json

from combotrans.workflow import Workspace, assess_combination

PAIRS = [("DEMO-01", "DEMO-02"), ("DEMO-03", "DEMO-04"), ("DEMO-05", "DEMO-06"),
         ("DEMO-07", "DEMO-08"), ("DEMO-09", "DEMO-10"), ("DEMO-11", "DEMO-12")]


def snapshot() -> dict:
    ws = Workspace.load_demo()
    out = {}
    for a, b in PAIRS:
        r = assess_combination(ws, a, b, bootstrap=False)
        s = r.efficacy.synergy_summary
        out[f"{a}+{b}"] = {
            "cell_line": r.assessment.cell_line,
            "category": r.assessment.category.value,
            "dimensions": {k: v.status for k, v in r.assessment.dimensions.items()},
            "synergy_mean": {k: v.get("mean") for k, v in s.items()},
            "max_combination_inhibition": r.efficacy.efficacy_summary[
                "max_combination_inhibition"],
            "ec50": {k: (f["ec50"] if f else None) for k, f in
                     r.efficacy.to_dict()["monotherapy_fits"].items()},
            "gaps": [g.category.value for g in r.assessment.gaps],
        }
    return out


if __name__ == "__main__":
    print(json.dumps(snapshot(), indent=2, sort_keys=True))
