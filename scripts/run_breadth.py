"""Phase D: the breadth-of-synergy metric (validation protocol Addendum I).

Pre-specified in ``docs/validation_protocol.md`` Addendum I (2026-12-23) with the ``breadth``
block of ``configs/evidence_rules.yaml``, before any breadth value was computed. This script
implements that addendum and changes nothing in it.

Two quantities, computed and reported **separately and never collapsed into one**:

* **panel-level breadth on NCI-ALMANAC** — unit = one of the nine NCI-60 tissue panels. The
  ``PANEL`` column is not in ``drugcombs_scored.csv``; ``data/reference/breadth_units.csv``
  (built by ``scripts/build_breadth_reference.py`` from the ALMANAC source file) supplies it.
* **cell-line-level breadth on O'Neil** — unit = one cell line. Reported as breadth *across
  lines*, never as tissue breadth, with the distinct-tissue count beside every fraction.

Effects are DrugCombDB's published block Bliss, as in V8, V9 and H3; the dose-level file is
not available, so ComboTrans' recomputed Bliss is not run here and no claim is made about it.

Pre-specified outputs (Addendum I "Pre-specified reporting"):

1. the joint distribution of fraction and denominator per quantity, and the status counts;
2. a Wilson 95 % interval on each pair's fraction, and a cluster bootstrap over drug pairs
   (2,000 resamples, seed 20261223) on every population-level proportion;
3. the number of units demoted by the modifier rule, with the demotions listed;
4. the pre-specified sensitivity grid: cut-off pairs (1/3, 1/2), (1/3, 2/3) and (1/4, 3/4)
   crossed with synergy thresholds 7.5, 10 and 12.5 pp. The primary result stays (1/3, 2/3)
   at 10 pp whatever the sensitivity shows.

    uv run python scripts/run_breadth.py --scored drugcombs_scored.csv \\
        --units data/reference/breadth_units.csv --out validation/results/breadth
"""

from __future__ import annotations

import argparse
import json
import platform
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans import __version__
from combotrans.config import evidence_rules
from combotrans.core.provenance import sha256_file
from combotrans.evidence.breadth import (
    BROAD,
    STATUSES,
    breadth_rules,
    breadth_table,
    compute_breadth,
    synergy_threshold_pp,
)
from combotrans.harmonization.drug_normalization import normalize_name
from combotrans.reproducibility.agreement import cluster_bootstrap, spearman, wilson

SEED = 20261223           # Addendum I, following H1 and H4
N_BOOT = 2000
PRIMARY_THRESHOLD = synergy_threshold_pp()  # the existing synergy_threshold; breadth inherits it

# Addendum F's contiguous ID ranges. Addendum I's ALMANAC description says "IDs >= 132,369",
# which also sweeps in the 54,893 blocks Addendum F assigns to OTHER; this script uses
# Addendum F's ALMANAC range, and summarise() reports both counts so the difference is
# visible rather than silently resolved. See the run's "addendum_i_coverage_check".
SOURCE_BOUNDS = {"oneil": (1, 92_208), "almanac": (132_369, 443_972)}
OTHER_LOWER = 443_973

# Addendum I §"Pre-specified reporting" item 4, fixed in advance and not fitted.
SENSITIVITY_CUTOFFS = [(1, 3, 1, 2), (1, 3, 2, 3), (1, 4, 3, 4)]
SENSITIVITY_THRESHOLDS = [7.5, 10.0, 12.5]


def load_blocks(scored: str, units: str) -> dict[str, pd.DataFrame]:
    """One row per dose block, annotated with its pair, unit and tissue, per screen."""
    d = pd.read_csv(scored)
    ref = pd.read_csv(units, dtype=str).fillna("")
    out = {}
    for screen, (lo, hi) in SOURCE_BOUNDS.items():
        sub = d[(d["ID"] >= lo) & (d["ID"] <= hi)].copy()
        k1, k2 = sub["Drug1"].map(normalize_name), sub["Drug2"].map(normalize_name)
        sub["pair"] = [" | ".join(sorted([str(a), str(b)]))
                       for a, b in zip(k1, k2, strict=True)]
        r = ref[ref["screen"] == screen].set_index("cell_line_label")
        label = sub["Cell line"].astype(str)
        sub["unit"] = label.map(r["unit"]).replace("", np.nan)
        sub["tissue"] = label.map(r["tissue"]).replace("", np.nan)
        missing = sorted(label[sub["unit"].isna()].unique())
        if missing:
            raise SystemExit(
                f"{screen}: {len(missing)} cell-line label(s) have no unit in {units}: "
                f"{missing[:10]}. Rebuild with scripts/build_breadth_reference.py.")
        out[screen] = sub
    return out


def population_proportions(res: pd.DataFrame, rng_seed: int = SEED) -> dict:
    """Status proportions with cluster-bootstrap CIs, resampling whole drug pairs.

    Every pair contributes one row here, so the cluster bootstrap over pairs and a simple
    bootstrap coincide; it is run as Addendum I specifies it so that the same code serves
    the per-matrix resampling the toxicity endpoint (Addendum J) will need.
    """
    if res.empty:
        return {"n_pairs": 0}
    clusters = res["pair"].to_numpy()
    stats = {s: (lambda idx, s=s: float(np.mean(res["status"].to_numpy()[idx] == s)))
             for s in STATUSES}
    cis = cluster_bootstrap(clusters, stats, seed=rng_seed, n=N_BOOT)
    out = {"n_pairs": int(len(res))}
    for s in STATUSES:
        k = int((res["status"] == s).sum())
        lo, hi = wilson(k, len(res))
        out[s] = {"n": k, "proportion": k / len(res),
                  "wilson_95ci": [lo, hi], "cluster_bootstrap_95ci": cis[s]}
    return out


def distribution(res: pd.DataFrame) -> dict:
    """Addendum I item 1: the joint distribution of fraction and denominator."""
    if res.empty:
        return {}
    joint = (res.groupby(["n_tested", "n_synergistic"]).size()
             .rename("n_pairs").reset_index())
    return {
        "denominator_counts": res["n_tested"].value_counts().sort_index().to_dict(),
        "tissue_counts": res["n_tissues"].value_counts().sort_index().to_dict(),
        "fraction_quantiles": {
            q: (None if res["fraction"].isna().all() else float(res["fraction"].quantile(q)))
            for q in (0.05, 0.25, 0.5, 0.75, 0.95)},
        "joint_fraction_denominator": joint.to_dict("records"),
        "n_pairs_with_low_denominator_caveat": int(
            (res["n_tested"] < int(breadth_rules()["low_denominator_caveat_below"])).sum()),
        # Addendum I: "A status call at n = 9 will often have a Wilson interval spanning two
        # statuses. ... the interval, not the status, is what a reader should weigh."
        "n_pairs_whose_wilson_interval_spans_two_statuses": int(
            ((res["wilson_low"] <= 1 / 3) & (res["wilson_high"] > 1 / 3)
             | (res["wilson_low"] < 2 / 3) & (res["wilson_high"] >= 2 / 3)).sum()),
        "n_broad_pairs_whose_interval_reaches_below_the_broad_cut": int(
            ((res["status"] == BROAD) & (res["wilson_low"] < 2 / 3)).sum()),
    }


def demotions(res: pd.DataFrame, blocks: pd.DataFrame, max_listed: int = 200) -> dict:
    """Addendum I item 3: how many units the modifier demotes, and which.

    The demotion acts on a *unit of classification*, which in this repository is a drug pair
    in a cell line, not a drug pair. Breadth is a per-pair quantity, so a ``broad`` pair
    demotes every classified unit of that pair; the count of affected pair-by-cell-line
    units is reported beside the count of pairs, because the two differ by the screen's
    coverage and quoting only one of them would misstate the size of the effect.
    """
    broad = res[res["status"] == BROAD]
    pairs = set(broad["pair"])
    affected = int(blocks[blocks["pair"].isin(pairs)]
                   .groupby("pair")["Cell line"].nunique().sum()) if pairs else 0
    return {
        "rule": "broad demotes by exactly one ordinal step of CATEGORY_ORDER, never below "
                "the lowest classified category; narrow never promotes; context_dependent "
                "changes nothing; insufficient does not count towards the insufficiency "
                "limit (Addendum I, 'Effect on the category')",
        "n_pairs_broad": int(len(broad)),
        "n_pair_by_cell_line_units_affected": affected,
        "pairs_demoted": sorted(broad["pair"].tolist())[:max_listed],
        "pairs_demoted_listed": min(len(broad), max_listed),
        "pairs_demoted_total": int(len(broad)),
        "note": "No category is actually demoted by this run: breadth outputs remain "
                "descriptive until a rule-set release turns the modifier on (Addendum I "
                "'Pre-stated limitations'; Addendum J 'Interpretation rule'). This is the "
                "set that would be demoted.",
    }


def sensitivity(blocks: pd.DataFrame, screen: str, unit_type: str, rules: dict) -> list[dict]:
    """Addendum I item 4: the pre-specified grid, recomputed, never fitted."""
    rows = []
    for ln, ld, hn, hd in SENSITIVITY_CUTOFFS:
        for thr in SENSITIVITY_THRESHOLDS:
            r = dict(rules)
            r["breadth"] = dict(rules["breadth"])
            r["breadth"]["max_narrow_fraction"] = ln / ld
            r["breadth"]["min_broad_fraction"] = hn / hd
            res = breadth_table(compute_breadth(
                blocks, screen=screen, unit_type=unit_type,
                synergy_threshold=thr, rules=r))
            counts = {s: int((res["status"] == s).sum()) for s in STATUSES}
            rows.append({
                "cutoffs": f"({ln}/{ld}, {hn}/{hd})", "synergy_threshold_pp": thr,
                "n_pairs": int(len(res)), **counts,
                "n_pairs_demoted": counts[BROAD],
                "is_primary": (ln, ld, hn, hd) == (1, 3, 2, 3) and thr == PRIMARY_THRESHOLD,
            })
    return rows


def addendum_i_coverage_check(scored: str) -> dict:
    """What Addendum I says the coverage grid is, against what the committed file holds.

    Addendum I's ALMANAC paragraph describes "IDs >= 132,369", which includes the blocks
    Addendum F assigns to OTHER. Both readings are reported here. No threshold depends on
    this: the counts are descriptive context in the addendum, and the discrepancy is
    recorded rather than corrected in a document that is deliberately frozen.
    """
    d = pd.read_csv(scored, usecols=["ID", "Drug1", "Drug2", "Cell line"])

    def grid(sub: pd.DataFrame) -> dict:
        s = sub.copy()
        # raw labels, as the addendum's own counts were produced
        s["pair"] = [" | ".join(sorted([str(a), str(b)]))
                     for a, b in zip(s["Drug1"], s["Drug2"], strict=True)]
        cov = s.groupby("pair")["Cell line"].nunique()
        return {"n_pairs": int(len(cov)), "n_cell_line_labels": int(s["Cell line"].nunique()),
                "n_pairs_in_one_cell_line": int((cov == 1).sum()),
                "n_pairs_in_30_or_more": int((cov >= 30).sum())}

    lo, hi = SOURCE_BOUNDS["almanac"]
    return {
        "addendum_i_states": {"n_pairs": 41_973, "n_cell_line_labels": 92,
                              "n_pairs_in_one_cell_line": 31_439,
                              "n_pairs_in_30_or_more": 5_129},
        "as_written_ids_ge_132369": grid(d[d["ID"] >= lo]),
        "addendum_f_almanac_range_only": grid(d[(d["ID"] >= lo) & (d["ID"] <= hi)]),
        "n_other_blocks_excluded": int((d["ID"] >= OTHER_LOWER).sum()),
        "finding": "Addendum I's ALMANAC coverage counts were computed over IDs >= 132,369, "
                   "which includes the 54,893 blocks Addendum F assigns to OTHER. On "
                   "Addendum F's ALMANAC range the slice is 5,142 raw-label pairs over the "
                   "60 NCI-60 labels, every pair tested in at least two cell lines. The "
                   "5,129 pairs in 30 or more cell lines are the same set under both "
                   "readings. This run uses Addendum F's range; no cut-off depends on it.",
        "oneil": grid(d[d["ID"] <= SOURCE_BOUNDS["oneil"][1]]),
    }


#: Meyer et al. Med 2026;7(5):101103 (doi:10.1016/j.medj.2026.101103), the paper the
#: dimension's premise comes from, states its O'Neil figures in the text of section 2.1 and
#: the legend of its Figure 3: 583 unique combinations across 39 cell lines; adavosertib
#: (WEE1i) + MK-8776 (Chk1i) the most synergistic by mean Bliss; niraparib + temozolomide
#: second; gemcitabine + MK-8776 the third highlighted combination. Those are the published
#: numbers compared against here. Screen names: AZD1775 is adavosertib, MK-4827 niraparib.
MEYER = {
    "citation": "Meyer CT et al. Med 2026;7(5):101103. doi:10.1016/j.medj.2026.101103",
    "published_n_combinations": 583,
    "published_n_cell_lines": 39,
    "named_most_synergistic_by_bliss": {
        "azd1775 | mk 8776": {"drug_names": "adavosertib (WEE1i) + MK-8776 (Chk1i)",
                              "published_bliss_rank": 1},
        "mk 4827 | temozolomide": {"drug_names": "niraparib (PARPi) + temozolomide",
                                   "published_bliss_rank": 2},
        "gemcitabine | mk 8776": {"drug_names": "gemcitabine + MK-8776 (Chk1i)",
                                  "published_bliss_rank": None},
    },
}


def meyer_comparison(res: pd.DataFrame, blocks: pd.DataFrame) -> dict:
    """Descriptive comparison with Meyer et al.'s published O'Neil result (plan §7.6).

    **This is not Addendum J §6.4.** That endpoint needs the clinical-toxicity reference
    standard, which does not exist, and *both* scorings — DrugCombDB's published block Bliss
    and ComboTrans' recomputed Bliss — and the dose-level file the second needs is not
    available here. What is reported is the part that can be checked without either: whether
    the screen's shape and the paper's named combinations come out of this repository's data
    the way the paper states them, and where the breadth fraction puts those combinations.
    """
    mean_bliss = blocks.groupby("pair")["Bliss"].mean().sort_values(ascending=False)
    ranks = {p: i for i, p in enumerate(mean_bliss.index, start=1)}
    table = res.set_index("pair")
    named = {}
    for pair, meta in MEYER["named_most_synergistic_by_bliss"].items():
        if pair not in table.index:
            named[pair] = {**meta, "found_in_screen": False}
            continue
        row = table.loc[pair]
        named[pair] = {
            **meta, "found_in_screen": True,
            "recomputed_mean_block_bliss": float(mean_bliss[pair]),
            "recomputed_mean_bliss_rank": int(ranks[pair]),
            "breadth": f"{int(row['n_synergistic'])}/{int(row['n_tested'])}",
            "breadth_fraction": float(row["fraction"]),
            "breadth_status": str(row["status"]),
        }
    j = table.join(mean_bliss.rename("mean_bliss"))
    rho = spearman(j["fraction"].to_numpy(), j["mean_bliss"].to_numpy())
    top3 = list(mean_bliss.index[:3])
    return {
        "what_this_is": "Descriptive only. NOT the Addendum J §6.4 endpoint: no toxicity "
                        "reference standard exists and only one scoring is available.",
        "published": {k: MEYER[k] for k in
                      ("citation", "published_n_combinations", "published_n_cell_lines")},
        "screen_shape_agrees": {
            "n_combinations_here": int(len(res)),
            "n_cell_lines_here": int(blocks["Cell line"].nunique()),
            "agrees_with_published": bool(
                len(res) == MEYER["published_n_combinations"]
                and blocks["Cell line"].nunique() == MEYER["published_n_cell_lines"]),
        },
        "named_combinations": named,
        "top_3_by_recomputed_mean_block_bliss": [
            {"pair": p, "mean_bliss": float(mean_bliss[p]),
             "named_by_meyer": p in MEYER["named_most_synergistic_by_bliss"]} for p in top3],
        "spearman_breadth_fraction_vs_mean_block_bliss": rho,
        "reading": "Mean Bliss and the breadth fraction are different quantities, and the "
                   "Spearman between them says how much of breadth is already in the mean. "
                   "A high value means the dimension adds little beyond ranking by mean "
                   "synergy, which is the comparison a reader needs in order to judge "
                   "whether breadth earns its place.",
        "scoring_caveat": "Every figure here is on DrugCombDB's published block Bliss. "
                          "Addendum J §6.4 requires that the scoring be named in every "
                          "sentence giving a figure, because the two scorings agree only "
                          "moderately (rho 0.75 on ALMANAC) and disagree on which units are "
                          "synergistic at all (report §5.6, E1).",
    }


def summarise(screen: str, unit_type: str, res: pd.DataFrame, blocks: pd.DataFrame,
              rules: dict) -> dict:
    return {
        "screen": screen,
        "unit_type": unit_type,
        "label": ("breadth across cell lines (NOT tissue breadth: O'Neil's lines span far "
                  "fewer tissues than lines)" if unit_type == "cell_line"
                  else "breadth across NCI-60 tissue panels"),
        "n_blocks": int(len(blocks)),
        "n_units_available": int(blocks["unit"].nunique()),
        "n_tissues_available": int(blocks["tissue"].nunique()),
        "synergy_threshold_pp": PRIMARY_THRESHOLD,
        "cutoffs": "narrow f <= 1/3, broad f >= 2/3, both inclusive",
        "insufficient_gates": {
            "min_tested_units": int(rules["breadth"]["min_tested_units"]),
            "min_tested_tissues": int(rules["breadth"]["min_tested_tissues"])},
        "status_counts_with_denominators": population_proportions(res),
        "distribution": distribution(res),
        "demotions": demotions(res, blocks),
        "sensitivity": sensitivity(blocks, screen, unit_type, rules),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scored", required=True, help="DrugCombDB drugcombs_scored.csv")
    ap.add_argument("--units", default="data/reference/breadth_units.csv")
    ap.add_argument("--out", default="validation/results/breadth")
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rules = evidence_rules()
    blocks = load_blocks(a.scored, a.units)

    summary = {"analysis": "Phase D: breadth of synergy (validation protocol Addendum I)",
               "quantities_are_reported_separately_and_never_collapsed": True}
    for screen, unit_type in (("almanac", "panel"), ("oneil", "cell_line")):
        b = blocks[screen]
        res = breadth_table(compute_breadth(
            b, screen=screen, unit_type=unit_type,
            synergy_threshold=PRIMARY_THRESHOLD, rules=rules))
        res.to_csv(out / f"breadth_{screen}_{unit_type}.csv", index=False)
        block = summarise(screen, unit_type, res, b, rules)
        if screen == "oneil":
            block["meyer_published_comparison"] = meyer_comparison(res, b)
        summary[f"{screen}_{unit_type}_level"] = block

    summary["addendum_i_coverage_check"] = addendum_i_coverage_check(a.scored)
    summary["scoring"] = {
        "effects": "DrugCombDB published block Bliss (drugcombs_scored.csv), as in V8, V9 "
                   "and H3. ComboTrans' recomputed Bliss needs the dose-level file, which "
                   "is not available here, so the two-scoring comparison Addendum J §6.4 "
                   "requires is NOT run and nothing in this output speaks for it.",
        "unit_call": "median of the unit's estimable per-matrix mean Bliss values, strictly "
                     "greater than the synergy threshold",
    }
    summary["provenance"] = {
        "scored_sha256": sha256_file(a.scored),
        "units_sha256": sha256_file(a.units),
        "combotrans_version": __version__,
        "rule_set_version": rules.get("rule_set_version"),
        "seed": SEED, "n_bootstrap": N_BOOT,
        "python": platform.python_version(),
        "run_utc": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    summary["limitations"] = [
        "The cut-offs are not calibrated against anything (Addendum I). The sensitivity "
        "grid beside each result is the honest statement of how much they move it.",
        "Breadth inherits the 10 pp synergy threshold; V9 found no threshold qualifying to "
        "replace it, which is not the same as establishing it as optimal.",
        "Nothing here is validated against a clinical outcome. Addendum J's reference "
        "standard does not exist yet, so every figure in this file is DESCRIPTIVE and a "
        "'broad' status means synergy was seen in most of the units tested, nothing more.",
        "An ALMANAC panel's call is a median over five to nine cell lines with one "
        "biological replicate each, all from one publication: repeats within a panel are "
        "not independent.",
        "Cell-line-level breadth on O'Neil is breadth across lines, not across tissues.",
    ]

    (out / "breadth.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
