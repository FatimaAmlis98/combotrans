"""SynToxProfiler T-PLL matched combination screen (Ianevski A, Timonen S et al.) adapter.

Source: ``AnnotExample.xlsx`` in `github.com/IanevskiAleksandr/SynToxProfiler
<https://github.com/IanevskiAleksandr/SynToxProfiler>`_, the example dataset distributed
with the SynToxProfiler web tool. Publication: Ianevski A, Timonen S, Kononov A,
Aittokallio T, Giri AK. *SynToxProfiler: an interactive analysis of drug combination
synergy, toxicity and efficacy.* *PLoS Comput Biol* 2020;16(2):e1007604,
doi:10.1371/journal.pcbi.1007604, PMID 32012154.

Why this dataset is registered
------------------------------
It is the only public dataset found in this project in which **efficacy and toxicity are
measured in the same assay, on the same plates, for the same drug pairs**: 20 pairs, each a
full 8 x 8 dose matrix, run on peripheral blood mononuclear cells from a T-cell
prolymphocytic leukaemia patient (``Type = sample``) and from a healthy volunteer
(``Type = control``). Every other combination dataset in ``configs/datasets.yaml`` measures
cancer models only, and the ChEMBL non-malignant proxy
(``chembl_normal_cell_toxicity_proxy``) is monotherapy from unrelated publications. The
healthy comparator here is haematopoietic, so it is the first dataset whose comparator is
**in-compartment** under ``selectivity.permitted_comparator_tissues``
(``configs/evidence_rules.yaml``, Phase B).

What the file does and does not contain (verified against the file itself, 2026-12-23)
--------------------------------------------------------------------------------------
* 2,560 rows, columns ``Drug1, Drug2, Conc1, Conc2, Response, ConcUnit, Type``; 20 distinct
  unordered drug pairs over 21 drugs; 1,280 rows ``sample`` and 1,280 ``control``.
* Each pair x condition is 64 wells: an 8 x 8 grid whose first level of each drug is 0, i.e.
  **7 x 7 = 49 combination wells, 14 monotherapy wells and 1 untreated well**. Both
  monotherapy arms are therefore present and a null model is computable. Concentrations are
  nanomolar throughout (``ConcUnit`` is ``nM`` in all 2,560 rows).
* **Exactly one well per concentration pair per condition**: no replicates of any kind. A
  bootstrap over biological units is not possible and ComboTrans will report no interval.
* **``Response`` is percent inhibition on a 0 to 100 scale, not a 0 to 1 scale.** Verified
  three ways: untreated wells sit at a median of 0.20 (max 6.40); the highest-dose well of
  every pair reaches a median of 100.0 (minimum 76.4); response rises with dose in 39 of 40
  pair-conditions (median Spearman 0.66). The tool's own code agrees — ``server.R`` calls
  ``transformInputData(sample_, "inhibition")`` and caps ``Response`` at 100 — and the
  paper's Methods describe "benzethonium chloride and 0.1% dimethyl sulfoxide ... for
  calculating the relative efficacy (% inhibition)". The project report and implementation
  plan say "0 to 1 scale"; that is wrong, and importing on that assumption would have
  divided every response by 100.
* **There is no donor identifier, and there is only one donor per arm**: the paper's Methods
  state "Peripheral blood mononuclear cells (PBMCs) of a patient with T-cell prolymphocytic
  leukemia (T-PLL) and a healthy volunteer were used". The patient and the healthy volunteer
  are different individuals, so the comparison is **unpaired**, with n = 1 per arm. It is
  one reproducibility unit and carries no estimate of donor-to-donor variability.
* **Assay and exposure duration are not in the file.** The paper gives CellTiter-Glo after
  72 h at 37 degrees C (see :data:`ASSAY_FROM_PUBLICATION`, :data:`DURATION_H_FROM_PUBLICATION`),
  but those values are *curation from the publication*, not data in the deposit. They are
  never filled in silently: :func:`to_template` leaves both blank unless the caller passes
  them, which makes ComboTrans' own comparability check return *not comparable* — the
  correct answer for a file that does not say how long the cells were exposed.

Licence
-------
The repository carries a **GPL-3.0** ``LICENSE`` file, and its README scopes the grant to
code: "Code copyright 2019 SynToxProfiler". Whether that grant is intended to cover the
example data file is not stated anywhere in the repository. The terms for the *data* are
therefore **unclear, not permissive**: the file is downloaded from its source, never
redistributed here, and the implementation plan's instruction to confirm redistribution
terms with the authors stands.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from combotrans.core.enums import ModelType, ResponseType

DATASET_ID = "syntoxprofiler_tpll"
PUBLICATION = "doi:10.1371/journal.pcbi.1007604"
STUDY_ID = "ianevski_2020_tpll"
LABORATORY = "Institute for Molecular Medicine Finland (FIMM)"

#: The response column is percent inhibition on a 0-100 scale. Verified against the file and
#: against the tool's own ``server.R``; see the module docstring.
RESPONSE_TYPE = ResponseType.INHIBITION_PERCENT

#: ``Type`` value -> (cell-line label, model type, tissue). The tissue label is what
#: ``selectivity.permitted_comparator_tissues`` matches on.
CONDITIONS: dict[str, tuple[str, str, str]] = {
    "sample": ("T-PLL patient PBMC (SynToxProfiler)", ModelType.CANCER.value, "haematopoietic"),
    "control": ("Healthy donor PBMC (SynToxProfiler)", ModelType.NORMAL.value, "haematopoietic"),
}

#: Assay and exposure duration from the publication's Methods, NOT from the deposit. Pass
#: them to :func:`to_template` explicitly to record that the values were curated; the
#: default is to leave them unknown.
ASSAY_FROM_PUBLICATION = "CellTiter-Glo"
DURATION_H_FROM_PUBLICATION = 72.0

REQUIRED_COLUMNS = ("Drug1", "Drug2", "Conc1", "Conc2", "Response", "ConcUnit", "Type")


def read_annotated_example(path: str | Path) -> pd.DataFrame:
    """Read ``AnnotExample.xlsx`` (or the same table as CSV/TSV) into a long frame.

    Returns one row per well per drug pair with columns ``drug_a, drug_b, conc_a, conc_b,
    conc_unit, response, condition, cell_line, model_type, tissue, arm, pair``. ``arm`` is
    ``untreated``, ``monotherapy`` or ``combination``, derived from which concentrations are
    zero. Values are returned as measured: nothing is rescaled.

    Raises ``ValueError`` if a required column is missing, if a concentration unit other
    than nanomolar appears, if ``Type`` holds a value other than ``sample``/``control``, or
    if the responses do not look like percentages (which would mean the file changed).
    """
    path = Path(path)
    df = (pd.read_excel(path) if path.suffix.lower() in {".xlsx", ".xls"}
          else pd.read_csv(path, sep=None, engine="python"))
    df.columns = [str(c).strip() for c in df.columns]
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"SynToxProfiler annotation file missing columns: {missing}")

    out = pd.DataFrame({
        "drug_a": df["Drug1"].astype(str).str.strip(),
        "drug_b": df["Drug2"].astype(str).str.strip(),
        "conc_a": pd.to_numeric(df["Conc1"], errors="coerce"),
        "conc_b": pd.to_numeric(df["Conc2"], errors="coerce"),
        "conc_unit": df["ConcUnit"].astype(str).str.strip(),
        "response": pd.to_numeric(df["Response"], errors="coerce"),
        "condition": df["Type"].astype(str).str.strip().str.lower(),
    })

    units = set(out["conc_unit"].unique())
    if units != {"nM"}:
        raise ValueError(f"Expected nanomolar concentrations throughout, found units {units}")
    unknown = sorted(set(out["condition"]) - set(CONDITIONS))
    if unknown:
        raise ValueError(f"Unknown Type values {unknown}; expected 'sample' and 'control'")
    if out["response"].isna().any() or out["conc_a"].isna().any() or out["conc_b"].isna().any():
        raise ValueError("Non-numeric concentration or response in the annotation file")
    _check_percent_scale(out["response"])

    out["cell_line"] = out["condition"].map(lambda c: CONDITIONS[c][0])
    out["model_type"] = out["condition"].map(lambda c: CONDITIONS[c][1])
    out["tissue"] = out["condition"].map(lambda c: CONDITIONS[c][2])
    n_drugs = (out["conc_a"] > 0).astype(int) + (out["conc_b"] > 0).astype(int)
    out["arm"] = np.select([n_drugs == 0, n_drugs == 1], ["untreated", "monotherapy"],
                           default="combination")
    out["pair"] = [" + ".join(sorted([a, b])) for a, b in zip(out["drug_a"], out["drug_b"],
                                                              strict=True)]
    out["dataset_id"] = DATASET_ID
    out["publication"] = PUBLICATION
    return out


def _check_percent_scale(response: pd.Series) -> None:
    """Refuse a file whose responses are not percentages.

    The project report and implementation plan record this column as a 0-1 scale. It is not;
    importing it as one would silently divide every value by 100, which is exactly the class
    of error the repository's response-type handling exists to prevent. Rather than coerce,
    this raises: a file that no longer looks like percent inhibition needs a human to look at
    it.
    """
    lo, hi = float(response.min()), float(response.max())
    if hi <= 1.5:
        raise ValueError(
            f"Responses span {lo:g} to {hi:g}: this looks like a 0-1 scale, but this adapter "
            "and the registry entry record percent inhibition (0-100). Re-determine the "
            "response type from the source before importing.")
    if lo < -100 or hi > 150:
        raise ValueError(f"Responses span {lo:g} to {hi:g}, outside the expected percent range")


def to_template(data: pd.DataFrame, duration_h: float | None = None,
                assay: str = "") -> pd.DataFrame:
    """Convert :func:`read_annotated_example` output to the ComboTrans input template.

    The result is ready for :func:`combotrans.harmonization.pipeline.harmonize` with
    ``ColumnMapping.identity()``: it carries ``response_type`` per row, so the response
    meaning is never guessed.

    ``duration_h`` and ``assay`` are **not in the deposit**. Left at their defaults the
    template records them as unknown, and ComboTrans' comparability check will then report
    the cancer and normal arms as not comparable — the honest answer. Pass
    :data:`DURATION_H_FROM_PUBLICATION` and :data:`ASSAY_FROM_PUBLICATION` to record the
    values curated from the publication's Methods; both arms were run under the same
    protocol, so the same values apply to both.
    """
    return pd.DataFrame({
        "study_id": STUDY_ID,
        "publication": PUBLICATION,
        "laboratory": LABORATORY,
        "cell_line": data["cell_line"],
        "model_type": data["model_type"],
        "tissue": data["tissue"],
        "cancer_type": np.where(data["model_type"] == ModelType.CANCER.value,
                                "T-cell prolymphocytic leukaemia", ""),
        "drug_a": data["drug_a"],
        "drug_b": data["drug_b"],
        "conc_a": data["conc_a"],
        "conc_b": data["conc_b"],
        "conc_unit": data["conc_unit"],
        "response": data["response"],
        "response_type": str(RESPONSE_TYPE),
        "schedule": "simultaneous",
        "duration_h": duration_h if duration_h is not None else np.nan,
        "assay": assay,
        # One well per concentration pair per condition: no replicate structure at all.
        "bio_replicate": "",
        "tech_replicate": "",
    })


def design_summary(data: pd.DataFrame) -> pd.DataFrame:
    """Per pair and condition: grid shape, well counts and the concentrations tested.

    Written for verification rather than analysis — it is what shows that both monotherapy
    arms are present and that every pair is a complete 8 x 8 grid in both conditions.
    """
    rows = []
    for (pair, cond), g in data.groupby(["pair", "condition"], sort=True):
        a, b = g["drug_a"].iloc[0], g["drug_b"].iloc[0]
        rows.append({
            "pair": pair, "condition": cond, "drug_a": a, "drug_b": b,
            "n_wells": int(len(g)),
            "n_levels_a": int(g["conc_a"].nunique()), "n_levels_b": int(g["conc_b"].nunique()),
            "n_combination_wells": int((g["arm"] == "combination").sum()),
            "n_monotherapy_wells": int((g["arm"] == "monotherapy").sum()),
            "n_untreated_wells": int((g["arm"] == "untreated").sum()),
            "conc_a_min_nm": float(g.loc[g["conc_a"] > 0, "conc_a"].min()),
            "conc_a_max_nm": float(g["conc_a"].max()),
            "conc_b_min_nm": float(g.loc[g["conc_b"] > 0, "conc_b"].min()),
            "conc_b_max_nm": float(g["conc_b"].max()),
            "n_replicates_per_point": int(
                g.groupby(["conc_a", "conc_b"]).size().max()),
        })
    return pd.DataFrame(rows)


def response_grid(data: pd.DataFrame, pair: str, condition: str
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(conc_a, conc_b, responses)`` for one pair and condition, both axes ascending.

    Index 0 of each axis is the zero concentration, so ``M[1:, 0]`` and ``M[0, 1:]`` are the
    observed monotherapy arms and ``M[1:, 1:]`` the combination wells — the same layout as
    :class:`combotrans.efficacy.matrix.DoseMatrix`. Responses are returned as the percent
    inhibition stored in the file.
    """
    g = data[(data["pair"] == pair) & (data["condition"] == condition)]
    if g.empty:
        raise ValueError(f"No wells for pair {pair!r} in condition {condition!r}")
    ca = np.sort(g["conc_a"].unique())
    cb = np.sort(g["conc_b"].unique())
    ia = {v: i for i, v in enumerate(ca)}
    ib = {v: j for j, v in enumerate(cb)}
    m = np.full((len(ca), len(cb)), np.nan)
    for a, b, r in zip(g["conc_a"], g["conc_b"], g["response"], strict=True):
        m[ia[a], ib[b]] = r
    return ca, cb, m


def normalised_volume(conc_a: np.ndarray, conc_b: np.ndarray, responses: np.ndarray) -> float:
    """Normalised volume under the combination dose-response surface (paper's Eq 1).

    Summed over the combination wells only (zero concentrations excluded, as in the paper's
    limits ``C_min`` to ``C_max``), weighted by the logarithmic concentration step and
    divided by ``ln(C_max^A / C_min^A) * ln(C_max^B / C_min^B)``. Applied to the patient arm
    this is the paper's efficacy score ``E_AB``; applied to the healthy arm it is the
    toxicity score ``T_AB``; their difference is the selective efficacy ``sE_AB``.

    The paper states the limits and the normalisation but not the quadrature rule, so this is
    a rectangle rule over the log-concentration grid. See ``docs/syntoxprofiler.md`` for how
    far the values reproduce the paper's Table 1 — they rank together but do not match.
    """
    x, y, r = conc_a[1:], conc_b[1:], responses[1:, 1:]
    if x.size < 2 or y.size < 2:
        raise ValueError("Need at least two non-zero concentrations of each drug")
    dx = np.diff(np.log(x))
    dy = np.diff(np.log(y))
    weights = np.outer(np.r_[dx, dx[-1]], np.r_[dy, dy[-1]])
    return float(np.nansum(r * weights) / (np.log(x[-1] / x[0]) * np.log(y[-1] / y[0])))


def bliss_excess(responses: np.ndarray) -> np.ndarray:
    """Bliss excess (percentage points) over the combination wells of one grid.

    Uses the observed monotherapy arms of the same grid, with no curve fitting, so it is the
    same null model as :func:`combotrans.efficacy.bliss.bliss_matrix`. Monotherapy fractions
    are clipped to [0, 1] for the expectation, as there.
    """
    f = responses / 100.0
    a = np.clip(f[1:, 0], 0.0, 1.0)[:, None]
    b = np.clip(f[0, 1:], 0.0, 1.0)[None, :]
    return 100.0 * (f[1:, 1:] - (a + b - a * b))
