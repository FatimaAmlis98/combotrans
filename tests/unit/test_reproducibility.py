import pandas as pd

from combotrans.core.enums import MatchCategory, ReproducibilityStatus
from combotrans.reproducibility.engine import assess_reproducibility
from combotrans.reproducibility.experiment_independence import independent_units
from combotrans.reproducibility.study_matching import classify_match, experiments_for_pair
from tests.conftest import hill


def surf(shift=0.0, antag=0.0):
    def f(a, b):
        yb = float(hill(b, 0.3, 1))
        ya0 = float(hill(a, 0.3, 1))
        ya = float(hill(a * (1 + shift * yb), 0.3, 1))
        return ya + yb - ya * yb - antag * ya0 * yb
    return f


def studies(block_factory, specs):
    frames = []
    for i, (study, dataset, kw) in enumerate(specs):
        frames.append(block_factory(kw.pop("surface"), study_id=study, dataset_id=dataset,
                                    n_bio=3, noise=0.01, seed=i, **kw))
    df = pd.concat(frames, ignore_index=True)
    df["measurement_id"] = [f"m{i}" for i in range(len(df))]
    return df


def test_match_categories():
    base = dict(cell_line="A", schedule="simultaneous", duration_h=72.0, assay="CTG")
    assert classify_match(base, dict(base)) == MatchCategory.EXACT_REPLICATION
    assert classify_match(base, {**base, "assay": "MTT"}) == MatchCategory.SAME_PAIR_SAME_CELL_LINE
    assert classify_match(base, {**base, "cell_line": "B"}) == \
        MatchCategory.SAME_PAIR_DIFFERENT_MODEL
    assert classify_match(base, {**base, "schedule": "a_then_b"}) == \
        MatchCategory.SAME_PAIR_DIFFERENT_CONDITIONS


def test_derived_copy_not_independent(block_factory):
    df = studies(block_factory, [
        ("S1", "src", dict(surface=surf(60))),
        ("S2", "src", dict(surface=surf(60))),
        ("AGG", "agg", dict(surface=surf(60))),
    ])
    # aggregator copy of S1: identical measurements, flagged with parent dataset
    s1 = df[df["study_id"] == "S1"]
    agg_idx = df.index[df["study_id"] == "AGG"]
    df.loc[agg_idx, "inhibition"] = s1["inhibition"].to_numpy()
    df.loc[agg_idx, "parent_dataset"] = "src"
    exps, _ = independent_units(experiments_for_pair(df, "DrugA", "DrugB"))
    units = exps.set_index("study_id")["unit_id"]
    assert units["AGG"] == units["S1"]
    assert units["S2"] != units["S1"]  # independent study of the parent is NOT merged


def test_reproduced_and_contradictory(block_factory):
    df = studies(block_factory, [("S1", "d1", dict(surface=surf(60))),
                                 ("S2", "d2", dict(surface=surf(60)))])
    r = assess_reproducibility(df, "DrugA", "DrugB", n_resamples=60)
    assert r.status == ReproducibilityStatus.REPRODUCED and r.reproduced_direction == "synergy"
    assert r.meta_analysis is not None and r.meta_analysis["k"] == 2
    df = studies(block_factory, [("S1", "d1", dict(surface=surf(60))),
                                 ("S2", "d2", dict(surface=surf(0, antag=0.8)))])
    r = assess_reproducibility(df, "DrugA", "DrugB", n_resamples=60)
    assert r.status == ReproducibilityStatus.CONTRADICTORY and r.contradictions


def test_single_study_and_schedules(block_factory):
    df = studies(block_factory, [("S1", "d1", dict(surface=surf(60))),
                                 ("S2", "d2", dict(surface=surf(0), schedule="a_then_b"))])
    r = assess_reproducibility(df, "DrugA", "DrugB", n_resamples=60)
    assert r.status == ReproducibilityStatus.SINGLE_STUDY
    assert set(r.by_schedule) == {"simultaneous", "a_then_b"}
    assert any("schedule" in x for x in r.reasons)


def test_no_data(block_factory):
    df = studies(block_factory, [("S1", "d1", dict(surface=surf(0)))])
    r = assess_reproducibility(df, "DrugA", "DrugZ")
    assert r.status == ReproducibilityStatus.INSUFFICIENT_EVIDENCE
