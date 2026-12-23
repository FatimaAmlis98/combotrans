"""What does matched efficacy-and-toxicity data say about selectivity?

Every combination dataset ComboTrans reads measures cancer models only. The selectivity
dimension therefore returns *insufficient evidence* almost everywhere, and the one toxicity
input the repository had — ``chembl_normal_cell_toxicity_proxy`` — is monotherapy potency
from unrelated publications, a labelled proxy that measures the wrong construct in the wrong
compartment and showed no detectable association.

The SynToxProfiler T-PLL example set is the construct that proxy failed to supply: 20 drug
pairs, each a full 8 x 8 dose matrix, measured in a T-PLL patient's mononuclear cells and in
a healthy volunteer's mononuclear cells, in one laboratory, on the same plates, with both
monotherapy arms present. The comparator is haematopoietic, so it is also the first dataset
whose normal model is *in compartment* under Phase B's
``selectivity.permitted_comparator_tissues``.

Endpoints, all pre-stated, no model fitting beyond the repository's own:

E1  Efficacy against toxicity across the 20 pairs. Efficacy is the normalised volume under
    the combination surface in patient cells (the paper's ``E_AB``), toxicity the same in
    healthy cells (``T_AB``), selective efficacy their difference (``sE_AB``). Spearman and
    Pearson correlation, with a bootstrap over pairs — pairs, not wells, because there is
    exactly one well per concentration pair and one donor per arm.

E2  ComboTrans' own selectivity rule, through ``selectivity/response_comparison.py``: the
    mean cancer-minus-normal inhibition difference over the cancer-effective cells of the
    shared grid, classified by ``configs/evidence_rules.yaml``. Reported with the number of
    cancer-effective cells, because a verdict resting on one cell is not a verdict.

E3  Does synergy carry into the healthy compartment? Mean Bliss excess computed separately
    for each arm from its own observed monotherapy arms, and the correlation between synergy
    and selective efficacy.

E4  Correspondence with the paper's Table 1, which is the check the implementation plan
    (section 9.1, item 4) asks for before anything is published on this file.

    python scripts/run_syntox_matched.py \
        --annotation data/raw/syntoxprofiler_tpll/AnnotExample.xlsx \
        --out validation/results/syntoxprofiler
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, wilcoxon

from combotrans import __version__
from combotrans.config import analysis_defaults, evidence_rules
from combotrans.core.provenance import sha256_file
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.harmonization.pipeline import ColumnMapping, harmonize
from combotrans.ingestion.syntoxprofiler import (
    ASSAY_FROM_PUBLICATION,
    CONDITIONS,
    DATASET_ID,
    DURATION_H_FROM_PUBLICATION,
    PUBLICATION,
    bliss_excess,
    design_summary,
    normalised_volume,
    read_annotated_example,
    response_grid,
    to_template,
)
from combotrans.selectivity.normal_models import is_permitted_comparator
from combotrans.selectivity.response_comparison import compare_combination

#: Ianevski A et al., PLoS Comput Biol 2020;16(2):e1007604, Table 1: synergy (ZIP), efficacy
#: and toxicity over the most synergistic 3x3 window. Transcribed from the published table
#: for E4. The ``Trametinib + S-63845`` row is internally inconsistent in the publication
#: (efficacy 2.00, toxicity 12.43, selective efficacy 35.97, where every other row satisfies
#: selective efficacy = efficacy - toxicity); it is recorded as printed and flagged.
PAPER_TABLE_1 = {
    ("Cytarabine", "Daunorubicin"): (6.70, 58.73, 20.86),
    ("Trametinib", "S-63845"): (4.20, 2.00, 12.43),
    ("Ibrutinib", "Navitoclax"): (1.53, 71.69, 19.92),
    ("Quizartinib", "S-63845"): (0.69, 56.38, 27.43),
    ("Omacetaxine", "Ipatasertib"): (0.19, 70.10, 11.36),
    ("Gefitinib", "Omacetaxine"): (0.69, 69.36, 17.07),
    ("Clofarabine", "Idarubicin"): (2.08, 73.88, 27.53),
    ("Omacetaxine", "Alpelisib"): (-0.72, 70.87, 10.95),
    ("Clofarabine", "Prexasertib"): (1.59, 19.70, 8.90),
    ("Gefitinib", "Trametinib"): (0.40, 10.25, 4.51),
    ("Buparlisib", "Ibrutinib"): (0.94, 4.45, 1.33),
    ("Ibrutinib", "Doxorubicin"): (0.84, 9.82, 1.73),
    ("Vinorelbine", "Clofarabine"): (-1.14, 66.46, 21.40),
    ("Clofarabine", "Omacetaxine"): (-4.27, 20.34, 0.59),
    ("Dexamethasone", "Clofarabine"): (-16.37, 0.00, 0.00),
    ("Dasatinib", "Ipatasertib"): (0.24, 0.67, 2.08),
    ("Carboplatin", "Dexamethasone"): (-0.51, 0.00, 0.00),
    ("Ipatasertib", "ASP3026"): (-0.01, 0.00, 0.00),
    ("Idarubicin", "Ibrutinib"): (-0.89, 0.69, 2.28),
    ("Trametinib", "Dasatinib"): (-2.05, 0.00, 1.23),
}
PAPER_TABLE_1_BY_PAIR = {" + ".join(sorted(k)): v for k, v in PAPER_TABLE_1.items()}

#: A mean difference over very few cells is noise, not a selectivity verdict. Stated here
#: rather than tuned; results are reported both with and without the restriction.
MIN_EFFECTIVE_CELLS = 5


def _classify(delta: float | None, rules: dict) -> str:
    if delta is None or not np.isfinite(delta):
        return "insufficient_evidence"
    if delta >= rules["min_mean_inhibition_difference"]:
        return "selective"
    if delta < rules["max_nonselective_difference"]:
        return "not_selective"
    return "context_dependent"


def per_pair_table(data: pd.DataFrame, harmonised: pd.DataFrame, target: float,
                   rules: dict) -> pd.DataFrame:
    """One row per drug pair: efficacy, toxicity, synergy and the repository's own verdict."""
    cancer_line = CONDITIONS["sample"][0]
    normal_line = CONDITIONS["control"][0]
    rows = []
    for pair in sorted(data["pair"].unique()):
        ca, cb, m_sample = response_grid(data, pair, "sample")
        _, _, m_control = response_grid(data, pair, "control")
        # drug_a/drug_b are the CANONICAL (alphabetical) orientation, which is what
        # harmonize() imposes on the frame (ProcessingStep "pair_orientation"), so this is
        # the order build_dose_matrix must be called in.
        drug_a, drug_b = pair.split(" + ")
        # response_grid's axes, by contrast, follow the FILE's Drug1/Drug2 order, which is
        # not alphabetical for 9 of the 20 pairs. Reporting ca.max() as "drug_a's maximum
        # concentration" therefore printed drug A's name beside drug B's concentration —
        # visible in the file as omacetaxine at 1000 nM in three rows and 250 nM in a
        # fourth. Map the axes onto the canonical names instead of assuming they agree.
        grid = data[(data["pair"] == pair) & (data["condition"] == "sample")]
        orientations = set(zip(grid["drug_a"], grid["drug_b"], strict=True))
        if len(orientations) != 1:
            raise ValueError(
                f"Pair {pair!r} appears with more than one Drug1/Drug2 orientation "
                f"({sorted(orientations)}); the grid axes would be ambiguous.")
        grid_axis_is_canonical = str(grid["drug_a"].iloc[0]) == drug_a
        conc_a, conc_b = (ca, cb) if grid_axis_is_canonical else (cb, ca)

        efficacy = normalised_volume(ca, cb, m_sample)
        toxicity = normalised_volume(ca, cb, m_control)
        syn_sample = bliss_excess(m_sample)
        syn_control = bliss_excess(m_control)

        # The repository's own cancer-vs-normal comparison, on its own DoseMatrix objects.
        mc = build_dose_matrix(harmonised, drug_a, drug_b, cancer_line)
        mn = build_dose_matrix(harmonised, drug_a, drug_b, normal_line)
        comp = compare_combination(mc, mn, target)
        # Every pair here is a complete 7 x 7 combination grid measured in BOTH arms, so the
        # shared grid must be all of it. A smaller number means the two DoseMatrix objects
        # were built on axes that do not line up, which silently shrinks every selectivity
        # verdict instead of failing. Check it rather than trust it.
        expected_shared = (len(ca) - 1) * (len(cb) - 1)
        if comp["n_shared_cells"] != expected_shared:
            raise ValueError(
                f"Pair {pair!r}: {comp['n_shared_cells']} shared combination cells, expected "
                f"{expected_shared}. The cancer and normal dose matrices do not share their "
                "concentration axes; the selectivity verdict would rest on a fragment of the "
                "grid.")

        paper = PAPER_TABLE_1_BY_PAIR[pair]
        rows.append({
            "pair": pair, "drug_a": drug_a, "drug_b": drug_b,
            "conc_a_max_nm": float(conc_a.max()), "conc_b_max_nm": float(conc_b.max()),
            "efficacy_volume": efficacy,
            "toxicity_volume": toxicity,
            "selective_efficacy": efficacy - toxicity,
            "mean_inhibition_patient_pct": float(np.nanmean(m_sample[1:, 1:])),
            "mean_inhibition_healthy_pct": float(np.nanmean(m_control[1:, 1:])),
            "bliss_mean_patient_pp": float(np.nanmean(syn_sample)),
            "bliss_mean_healthy_pp": float(np.nanmean(syn_control)),
            "n_shared_cells": comp["n_shared_cells"],
            "n_cancer_effective_cells": comp["n_cancer_effective_cells"],
            "mean_delta_all": comp["mean_delta_all"],
            "mean_delta_effective": comp["mean_delta_effective"],
            "normal_inhibition_at_effective": (
                float(np.mean(comp["normal_inhibition_at_effective"]))
                if comp["normal_inhibition_at_effective"] else None),
            "combotrans_status": _classify(comp["mean_delta_effective"], rules),
            "enough_effective_cells": comp["n_cancer_effective_cells"] >= MIN_EFFECTIVE_CELLS,
            "paper_synergy_zip": paper[0],
            "paper_efficacy": paper[1],
            "paper_toxicity": paper[2],
            "paper_selective_efficacy": paper[1] - paper[2],
        })
    return pd.DataFrame(rows)


def endpoints(t: pd.DataFrame, seed: int, n_resamples: int) -> dict:
    """E1-E4 as a JSON-serialisable summary."""
    rng = np.random.default_rng(seed)
    idx = np.arange(len(t))
    boot = np.array([
        spearmanr(t["efficacy_volume"].to_numpy()[s],
                  t["toxicity_volume"].to_numpy()[s]).statistic
        for s in (rng.choice(idx, len(idx), replace=True) for _ in range(n_resamples))])
    boot = boot[np.isfinite(boot)]

    rho = spearmanr(t["efficacy_volume"], t["toxicity_volume"])
    r = pearsonr(t["efficacy_volume"], t["toxicity_volume"])
    w = wilcoxon(t["efficacy_volume"], t["toxicity_volume"])
    enough = t[t["enough_effective_cells"]]
    syn_sel = spearmanr(t["bliss_mean_patient_pp"], t["selective_efficacy"])

    return {
        "e1_efficacy_vs_toxicity": {
            "n_pairs": int(len(t)),
            "spearman_rho": float(rho.statistic), "spearman_p": float(rho.pvalue),
            "pearson_r": float(r.statistic), "pearson_p": float(r.pvalue),
            "bootstrap_ci95_over_pairs": [float(x) for x in np.percentile(boot, [2.5, 97.5])],
            "n_bootstrap_resamples": int(boot.size),
            "efficacy_median": float(t["efficacy_volume"].median()),
            "toxicity_median": float(t["toxicity_volume"].median()),
            "wilcoxon_statistic": float(w.statistic), "wilcoxon_p": float(w.pvalue),
            "n_pairs_toxicity_at_least_efficacy": int(
                (t["toxicity_volume"] >= t["efficacy_volume"]).sum()),
            "median_toxicity_over_efficacy_ratio": float(
                (t["toxicity_volume"] / t["efficacy_volume"]).median()),
        },
        "e2_combotrans_selectivity": {
            "status_counts": t["combotrans_status"].value_counts().to_dict(),
            "status_counts_with_at_least_5_effective_cells":
                enough["combotrans_status"].value_counts().to_dict(),
            "n_pairs_with_fewer_than_5_effective_cells": int((~t["enough_effective_cells"]).sum()),
            "median_mean_delta_effective": float(t["mean_delta_effective"].median()),
            "median_normal_inhibition_at_effective_doses": float(
                enough["normal_inhibition_at_effective"].median()),
            "normal_inhibition_at_effective_doses_range": [
                float(enough["normal_inhibition_at_effective"].min()),
                float(enough["normal_inhibition_at_effective"].max())],
            "comparator_in_permitted_compartment": is_permitted_comparator(
                CONDITIONS["control"][2]),
        },
        "e3_synergy": {
            "median_bliss_patient_pp": float(t["bliss_mean_patient_pp"].median()),
            "median_bliss_healthy_pp": float(t["bliss_mean_healthy_pp"].median()),
            "n_pairs_more_synergy_in_healthy": int(
                (t["bliss_mean_healthy_pp"] > t["bliss_mean_patient_pp"]).sum()),
            "n_pairs_synergistic_in_both": int(
                ((t["bliss_mean_patient_pp"] > 0) & (t["bliss_mean_healthy_pp"] > 0)).sum()),
            "spearman_synergy_vs_selective_efficacy": float(syn_sel.statistic),
            "spearman_synergy_vs_selective_efficacy_p": float(syn_sel.pvalue),
        },
        "e4_correspondence_with_paper_table_1": {
            "spearman_efficacy": float(
                spearmanr(t["efficacy_volume"], t["paper_efficacy"]).statistic),
            "spearman_toxicity": float(
                spearmanr(t["toxicity_volume"], t["paper_toxicity"]).statistic),
            "spearman_selective_efficacy": float(
                spearmanr(t["selective_efficacy"], t["paper_selective_efficacy"]).statistic),
            "max_absolute_efficacy_difference": float(
                (t["efficacy_volume"] - t["paper_efficacy"]).abs().max()),
            "reproduces_published_values": False,
            "note": (
                "Ranks agree strongly but the values do not match: the paper's Table 1 is "
                "computed over the most synergistic 3x3 window under ZIP, and the quadrature "
                "rule behind Eq 1 is not stated. The correspondence between this file and the "
                "paper's analyses must be confirmed with the authors before anything is "
                "published on it (implementation plan section 9.1, item 4)."),
        },
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--annotation", required=True,
                   help="AnnotExample.xlsx from the SynToxProfiler repository")
    p.add_argument("--out", default="validation/results/syntoxprofiler")
    p.add_argument("--curated-conditions", action="store_true", default=True,
                   help="record the assay and 72 h duration curated from the publication")
    p.add_argument("--no-curated-conditions", dest="curated_conditions", action="store_false",
                   help="leave assay and duration unknown, as the deposit does")
    p.add_argument("--n-resamples", type=int, default=5000)
    args = p.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    seed = analysis_defaults()["bootstrap"]["random_seed"]
    rules = evidence_rules()["selectivity"]
    target = analysis_defaults()["exposure"]["target_inhibition"]

    data = read_annotated_example(args.annotation)
    template = to_template(
        data,
        duration_h=DURATION_H_FROM_PUBLICATION if args.curated_conditions else None,
        assay=ASSAY_FROM_PUBLICATION if args.curated_conditions else "")
    result = harmonize(template, DATASET_ID, ColumnMapping.identity())
    if result.n_rejected:
        result.rejected.to_csv(out / "rejected_rows.csv", index=False)

    design = design_summary(data)
    design.to_csv(out / "design_verification.csv", index=False)

    t = per_pair_table(data, result.data, target, rules)
    t.to_csv(out / "pairs.csv", index=False)

    summary = {
        "generated_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "combotrans_version": __version__,
        "rule_set_version": evidence_rules()["rule_set_version"],
        "dataset_id": DATASET_ID,
        "publication": PUBLICATION,
        "source_file": Path(args.annotation).name,
        "source_sha256": sha256_file(args.annotation),
        "conditions_curated_from_publication": bool(args.curated_conditions),
        "assay": ASSAY_FROM_PUBLICATION if args.curated_conditions else None,
        "duration_h": DURATION_H_FROM_PUBLICATION if args.curated_conditions else None,
        "design": {
            "n_rows": int(len(data)),
            "n_pairs": int(data["pair"].nunique()),
            "n_drugs": int(pd.unique(data[["drug_a", "drug_b"]].values.ravel()).size),
            "n_rows_rejected_in_harmonisation": int(result.n_rejected),
            "wells_per_pair_per_condition": sorted(design["n_wells"].unique().tolist()),
            "combination_wells_per_pair_per_condition": sorted(
                design["n_combination_wells"].unique().tolist()),
            "monotherapy_wells_per_pair_per_condition": sorted(
                design["n_monotherapy_wells"].unique().tolist()),
            "replicates_per_concentration_point": sorted(
                design["n_replicates_per_point"].unique().tolist()),
            "n_donors_per_arm": 1,
            "donors_are_paired": False,
        },
        **endpoints(t, seed, args.n_resamples),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
