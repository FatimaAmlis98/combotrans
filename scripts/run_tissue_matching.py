"""How much does tissue matching change a selectivity estimate?

The question Phase B left open. ComboTrans stopped treating a *tissue-matched* normal model
as the preferable comparator because dose-limiting toxicities sit in bone marrow and gut
epithelium rather than in the tumour's tissue of origin. That was an argument. This script
is the measurement.

The melanoma screen of Ayuda-Durán P, Hanes R et al. (*Commun Med* 2026;6(1), Zenodo
18962045) is the best-matched comparison public data offers: 61 drugs run on 23 melanoma
lines and 2 non-malignant melanocyte lines, same laboratory, same assay, same plates. If
tissue matching is what makes a selectivity estimate meaningful, it should be at its most
informative here.

Endpoints (all pre-stated, no model fitting, no thresholds beyond the repository's own):

E1  Selectivity index SI = ED50_normal / ED50_cancer, the definition in
    ``selectivity/selectivity_index.py``, with the melanoma panel median as the cancer term
    and each melanocyte line as the normal term. Classified by the repository's own
    ``configs/evidence_rules.yaml`` thresholds (selective >= 3.0, non-selective <= 1.5).

E2  Comparator-choice effect: |log10 SI(Hermes 3) - log10 SI(Hermes 4)|. Both comparators
    are perfectly tissue-matched, so this is how much the estimate moves for a reason that
    has nothing to do with tissue at all.

E3  Panel position: the percentile of each melanocyte line's ED50 inside the 23 melanoma
    ED50s for the same drug. If a matched normal model behaved as a normal model should, it
    would sit above the panel. If it sits inside it, it is indistinguishable from one more
    tumour line and carries no selectivity information.

E4  Rank-level robustness on the deposit's independent AUC table (Spearman, no ratios: the
    AUC values include negatives).

    python scripts/run_tissue_matching.py \
        --activity data/raw/melanoma_ayuda_duran_activity/Suppl\\ Data\\ 09.zip \
        --wells data/raw/melanoma_ayuda_duran_combination/Suppl\\ Data\\ 12.zip \
        --auc data/raw/melanoma_ayuda_duran_auc/Suppl\\ Data\\ 11.zip \
        --out validation/results/tissue_matching
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import percentileofscore, spearmanr

from combotrans import __version__
from combotrans.config import evidence_rules
from combotrans.ingestion.melanoma_screen import (
    DATASET_ID,
    MELANOCYTE_LINES,
    PUBLICATION,
    censor_to_tested_range,
    concentration_ranges_tested,
    read_activity_range,
    read_auc,
    read_combination_wells,
)

# A comparator is "inside the panel" when its ED50 percentile falls in the melanoma panel's
# central INSIDE_PANEL_CENTRAL_PCT %, i.e. strictly between the 2.5th and 97.5th percentile
# at 95 %. The test is TWO-SIDED on purpose: a comparator far BELOW the whole panel (more
# sensitive than every tumour line) is not "inside" it either, and counting it as inside
# would understate how often the comparator is distinguishable from a tumour line. Stated
# here rather than tuned; the conclusion does not turn on the exact cut.
INSIDE_PANEL_CENTRAL_PCT = 95.0


def selectivity_table(activity: pd.DataFrame) -> pd.DataFrame:
    """E1/E2: per drug, SI against each melanocyte line and against both combined."""
    value, qual = "ed50_um_censored", "ed50_um_qualifier"
    usable = activity[activity[qual] != "?"].copy()
    cancer = usable[usable["model_type"] == "cancer"]
    normal = usable[usable["model_type"] == "normal"]

    rows = []
    for drug, g in cancer.groupby("drug"):
        n = normal[normal["drug"] == drug].set_index("cell_line")
        if not set(MELANOCYTE_LINES).issubset(n.index):
            continue
        ed_cancer = float(g[value].median())
        si = {cl: float(n.loc[cl, value]) / ed_cancer for cl in MELANOCYTE_LINES}
        rec = {
            "drug": drug,
            "n_melanoma_lines": int(len(g)),
            "ed50_melanoma_median_um": ed_cancer,
            "ed50_melanoma_min_um": float(g[value].min()),
            "ed50_melanoma_max_um": float(g[value].max()),
            "log10_panel_spread": float(np.log10(g[value].max() / g[value].min())),
            # censoring is reported, never hidden: a drug whose panel median or either
            # comparator is censored yields a bounded SI, not a point estimate.
            "n_melanoma_censored": int((g[qual] != "=").sum()),
            # The cancer term is the panel median, so a few censored lines at either end do
            # not censor it; it is censored only when half the panel or more is censored the
            # same way.
            "melanoma_median_censored": bool(
                (g[qual] == ">").sum() * 2 >= len(g) or (g[qual] == "<").sum() * 2 >= len(g)),
            "any_comparator_censored": bool((n.loc[list(MELANOCYTE_LINES), qual] != "=").any()),
        }
        for cl in MELANOCYTE_LINES:
            rec[f"ed50_{cl}_um"] = float(n.loc[cl, value])
            rec[f"si_{cl}"] = si[cl]
        rec["si_matched"] = float(np.sqrt(si["Hermes 3"] * si["Hermes 4"]))
        rec["log10_comparator_gap"] = float(
            abs(np.log10(si["Hermes 3"]) - np.log10(si["Hermes 4"])))
        rows.append(rec)
    return pd.DataFrame(rows).sort_values("si_matched", ascending=False).reset_index(drop=True)


def panel_position(activity: pd.DataFrame) -> pd.DataFrame:
    """E3: percentile of each melanocyte ED50 inside the melanoma panel, per drug."""
    value = "ed50_um_censored"
    usable = activity[activity["ed50_um_qualifier"] != "?"]
    cancer = usable[usable["model_type"] == "cancer"]
    normal = usable[usable["model_type"] == "normal"]
    rows = []
    for drug, g in cancer.groupby("drug"):
        panel = g[value].to_numpy(dtype=float)
        n = normal[normal["drug"] == drug].set_index("cell_line")
        for cl in MELANOCYTE_LINES:
            if cl not in n.index:
                continue
            rows.append({"drug": drug, "comparator": cl,
                         "percentile_in_melanoma_panel":
                             float(percentileofscore(panel, float(n.loc[cl, value])))})
    return pd.DataFrame(rows)


def auc_direction(auc: pd.DataFrame, activity: pd.DataFrame) -> float:
    """Which way the deposit's AUC scale runs, measured rather than assumed.

    The deposit documents no direction for its AUC column. Within a drug, Spearman's rho
    between log10 ED50 and AUC across cell lines is strongly negative, so a HIGHER AUC means
    a MORE sensitive line. The sparing gap in :func:`auc_check` is signed accordingly; this
    function returns the median within-drug rho so the sign is checked at every run and not
    carried as an assumption.
    """
    m = (activity[activity["ed50_um_qualifier"] != "?"]
         .merge(auc, on=["drug", "cell_line"], how="inner")
         .dropna(subset=["auc", "ed50_um_censored"]))
    rhos = [spearmanr(np.log10(g["ed50_um_censored"]), g["auc"]).statistic
            for _, g in m.groupby("drug") if g["ed50_um_censored"].nunique() > 4]
    return float(np.nanmedian(rhos))


def auc_check(auc: pd.DataFrame, sel: pd.DataFrame, activity: pd.DataFrame) -> dict:
    """E4: does the independent AUC table rank the same drugs as melanocyte-sparing?"""
    direction = auc_direction(auc, activity)
    mel = auc[~auc["is_melanocyte"]].groupby("drug")["auc"].median().rename("auc_melanoma")
    nor = auc[auc["is_melanocyte"]].groupby("drug")["auc"].mean().rename("auc_melanocyte")
    j = pd.concat([mel, nor], axis=1).dropna()
    # Difference, not ratio: the deposit's AUC values include negatives. Higher AUC = more
    # sensitive (verified by `direction`), so melanoma minus melanocyte is positive when the
    # comparator is spared — the same direction as SI > 1.
    j["auc_sparing_gap"] = j["auc_melanoma"] - j["auc_melanocyte"]
    m = sel.set_index("drug").join(j, how="inner")
    if direction >= 0:
        return {"n_drugs": int(len(m)), "spearman_rho": None,
                "within_drug_rho_ed50_vs_auc": direction,
                "note": "AUC does not run opposite to ED50 in this file; the sign convention "
                        "this check depends on does not hold, so no correlation is reported."}
    if len(m) < 3:
        return {"n_drugs": int(len(m)), "spearman_rho": None,
                "within_drug_rho_ed50_vs_auc": direction,
                "note": "too few overlapping drugs to correlate"}
    r = spearmanr(np.log10(m["si_matched"]), m["auc_sparing_gap"])
    return {"n_drugs": int(len(m)), "spearman_rho": float(r.statistic),
            "p_value": float(r.pvalue),
            "within_drug_rho_ed50_vs_auc": direction,
            "median_auc_sparing_gap": float(j["auc_sparing_gap"].median()),
            "note": "Sparing gap = melanoma median AUC minus melanocyte AUC; positive = "
                    "melanocytes less affected, the same direction as SI > 1. Rank-level "
                    "only; AUC values include negatives, so no ratio is formed."}


def summarise(sel: pd.DataFrame, pos: pd.DataFrame, rules: dict) -> dict:
    selective, nonselective = rules["min_selectivity_index"], rules["max_nonselective_index"]
    flips = (sel["si_Hermes 3"] >= selective) != (sel["si_Hermes 4"] >= selective)
    flip = int(flips.sum())
    # The drugs the matched comparator actually calls selective on real numbers rather than
    # on a censoring bound — and how many of those the two matched comparators disagree about.
    called = sel["si_matched"] >= selective
    uncensored = ~sel["any_comparator_censored"] & ~sel["melanoma_median_censored"]
    firm = called & uncensored
    tail = (100.0 - INSIDE_PANEL_CENTRAL_PCT) / 2.0
    inside = pos.groupby("comparator")["percentile_in_melanoma_panel"].apply(
        lambda s: float(((s > tail) & (s < 100.0 - tail)).mean()))
    return {
        "n_drugs": int(len(sel)),
        "n_melanoma_lines": int(sel["n_melanoma_lines"].max()),
        "comparators": sorted(MELANOCYTE_LINES),
        "thresholds": {"selective_si": selective, "nonselective_si": nonselective,
                       "inside_panel_central_pct": INSIDE_PANEL_CENTRAL_PCT},
        "E1_selectivity_against_matched_normal": {
            "median_si": float(sel["si_matched"].median()),
            "iqr_si": [float(sel["si_matched"].quantile(0.25)),
                       float(sel["si_matched"].quantile(0.75))],
            "n_selective": int(called.sum()),
            "n_nonselective": int((sel["si_matched"] <= nonselective).sum()),
            "n_selective_resting_on_a_censoring_bound": int((called & ~uncensored).sum()),
            "n_selective_uncensored": int(firm.sum()),
            "selective_uncensored_drugs": sorted(sel.loc[firm, "drug"]),
            "n_selective_uncensored_that_the_two_comparators_disagree_about":
                int((firm & flips).sum()),
        },
        "E2_comparator_choice_effect": {
            "median_fold_change": float(10 ** sel["log10_comparator_gap"].median()),
            "p90_fold_change": float(10 ** sel["log10_comparator_gap"].quantile(0.90)),
            "max_fold_change": float(10 ** sel["log10_comparator_gap"].max()),
            "n_drugs_classification_flips": flip,
            "median_log10_panel_spread": float(sel["log10_panel_spread"].median()),
        },
        "E3_panel_position": {
            "median_percentile": {cl: float(g["percentile_in_melanoma_panel"].median())
                                  for cl, g in pos.groupby("comparator")},
            "fraction_inside_melanoma_panel": inside.to_dict(),
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--activity", required=True, help="Suppl Data 09.zip (Drug Activity Range)")
    ap.add_argument("--wells", required=True, help="Suppl Data 12.zip (combination wells)")
    ap.add_argument("--auc", help="Suppl Data 11.zip (AUCs)")
    ap.add_argument("--out", default="validation/results/tissue_matching")
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    activity = read_activity_range(a.activity)
    wells = read_combination_wells(a.wells)
    ranges = concentration_ranges_tested(wells)
    activity = censor_to_tested_range(activity, ranges, "ed50_um")

    sel = selectivity_table(activity)
    pos = panel_position(activity)
    rules = evidence_rules()["selectivity"]
    summary = summarise(sel, pos, rules)

    summary["coverage"] = {
        "cell_lines_in_activity_table": int(activity["cell_line"].nunique()),
        "drugs_in_activity_table": int(activity["drug"].nunique()),
        # Censored means the value was clipped to a tested-range bound ("<" or ">"). A "?"
        # row is a drug with NO recorded tested range: it is excluded from every endpoint,
        # not censored, and must not be counted here.
        "ed50_censored_fraction": float(
            activity["ed50_um_qualifier"].isin(("<", ">")).mean()),
        "ed50_no_tested_range_fraction": float(
            (activity["ed50_um_qualifier"] == "?").mean()),
        "cell_lines_in_combination_screen": int(wells["cell_line"].nunique()),
        "melanocyte_lines_in_combination_screen": sorted(
            wells.loc[wells["is_melanocyte"], "cell_line"].unique()),
        "monotherapy_wells": int((wells["arm"] == "monotherapy").sum()),
    }
    if a.auc:
        summary["E4_auc_rank_check"] = auc_check(read_auc(a.auc), sel, activity)

    summary["provenance"] = {
        "dataset_id": DATASET_ID, "publication": PUBLICATION,
        "combotrans_version": __version__,
        "run_utc": datetime.now(UTC).isoformat(timespec="seconds"),
    }

    sel.to_csv(out / "selectivity_by_drug.csv", index=False)
    pos.to_csv(out / "panel_position.csv", index=False)
    (out / "tissue_matching.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
