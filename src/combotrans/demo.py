"""Deterministic synthetic demonstration dataset.

SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL EVIDENCE.

All drug names (DEMO-xx), cell lines (DEMO-...), genes (DEMOGENE-x), pathways (R-DEMO-x),
PK values and citations are fictitious and flagged ``is_synthetic=true``. The dataset exists
to exercise every branch of the analytical workflow. Six scenarios:

1. DEMO-01 + DEMO-02 — promising combination with strong supporting evidence
2. DEMO-03 + DEMO-04 — high synergy but only at concentrations far above human exposure
3. DEMO-05 + DEMO-06 — strong efficacy but no normal-cell evidence
4. DEMO-07 + DEMO-08 — contradictory independent studies
5. DEMO-09 + DEMO-10 — insufficient dose coverage (single concentration, no replicates)
6. DEMO-11 + DEMO-12 — missing PK information for one drug
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans.core.models import MEASUREMENT_COLUMNS, SYNTHETIC_LABEL

CITE = "SYNTHETIC — fictitious source for demonstration (no real publication)"
GRID = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
HIGH_GRID = (0.0, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)


def _hill(x, ec50, h, top=1.0):
    x = np.asarray(x, float)
    return np.where(x > 0, top / (1 + (ec50 / np.where(x > 0, x, 1.0)) ** h), 0.0)


def _surface(ec_a, h_a, ec_b, h_b, shift=0.0, top_a=1.0, top_b=1.0, antagonism=0.0):
    """Bliss-null surface with an optional potency shift of A by B (shift > 0: synergy) and
    an optional antagonism term (observed = Bliss − antagonism · y_A · y_B)."""
    def f(a, b):
        yb = float(_hill(b, ec_b, h_b, top_b))
        ya0 = float(_hill(a, ec_a, h_a, top_a))
        factor = max(1e-3, 1 + shift * yb)
        ya = float(_hill(a * factor, ec_a, h_a, top_a))
        return ya + yb - ya * yb - antagonism * ya0 * yb
    return f


def _block(rows, k0, *, surface, grid_a, grid_b, drug_a, drug_b, cell_line, model_type,
           tissue, cancer_type, dataset, study, publication, lab, n_bio, noise, seed,
           schedule="simultaneous", duration=72.0, assay="CellTiter-Glo", parent=""):
    rng = np.random.default_rng(seed)
    k = k0
    for r in range(n_bio):
        plate = f"{study}-P{r + 1}"
        for a in grid_a:
            for b in grid_b:
                is_ctrl = a == 0 and b == 0
                y = 0.0 if is_ctrl else surface(a, b)
                y = float(np.clip(y + rng.normal(0, noise), -0.2, 1.1))
                rows.append(dict(
                    measurement_id=f"{dataset}:{k}", dataset_id=dataset, study_id=study,
                    experiment_id=(f"{dataset}::{study}::controls" if is_ctrl else
                                   f"{dataset}::{study}::{cell_line}::{drug_a}+{drug_b}::"
                                   f"{schedule}"),
                    publication=publication, laboratory=lab, parent_dataset=parent,
                    bio_replicate=str(r + 1), tech_replicate="1", plate=plate,
                    batch=f"{study}-B{r + 1}", assay=assay, cell_line=cell_line,
                    cell_line_original=cell_line, model_type=model_type, tissue=tissue,
                    cancer_type=cancer_type, drug_a="" if is_ctrl else drug_a,
                    drug_a_original="" if is_ctrl else drug_a, drug_b="" if is_ctrl else drug_b,
                    drug_b_original="" if is_ctrl else drug_b, conc_a_um=float(a),
                    conc_b_um=float(b), conc_a_original=f"{a} uM", conc_b_original=f"{b} uM",
                    schedule=schedule, duration_h=duration, response_type="inhibition_fraction",
                    response_original=y, inhibition=y,
                    control_type="vehicle" if is_ctrl else "none", is_synthetic=True))
                k += 1
    return k


def build_measurements() -> pd.DataFrame:
    rows: list[dict] = []
    k = 0
    base = dict(tissue="breast", cancer_type="breast carcinoma (synthetic)", noise=0.025)
    # The non-malignant comparator is HAEMATOPOIETIC, not tissue-matched to the breast cancer
    # models. A tissue-matched normal model measures the wrong compartment: dose-limiting
    # toxicities of cancer medicines are frequently in tissues other than the tumour's origin.
    # See configs/evidence_rules.yaml -> selectivity.permitted_comparator_tissues.
    normal = dict(model_type="normal", tissue="haematopoietic", cancer_type="", noise=0.025)
    ds = "demo_synthetic"

    def add(**kw):
        nonlocal k
        k = _block(rows, k, **kw)

    # 1. promising: strong potency shift, active at low conc, selective, replicated
    s1 = _surface(0.3, 1.2, 0.5, 1.0, shift=50.0)
    for i, (study, pub, lab, cl) in enumerate([
            ("DEMO-S1", "SYNTH-PUB-1", "Lab Alpha", "DEMO-BRCA-1"),
            ("DEMO-S2", "SYNTH-PUB-2", "Lab Beta", "DEMO-BRCA-1"),
            ("DEMO-S3", "SYNTH-PUB-3", "Lab Gamma", "DEMO-BRCA-2")]):
        add(surface=s1, grid_a=GRID, grid_b=GRID, drug_a="DEMO-01", drug_b="DEMO-02",
            cell_line=cl, model_type="cancer", dataset=ds, study=study, publication=pub,
            lab=lab, n_bio=3, seed=100 + i, **base)
    # normal comparator: weak effect
    add(surface=_surface(5.0, 1.0, 8.0, 1.0, shift=0.5), grid_a=GRID, grid_b=GRID,
        drug_a="DEMO-01", drug_b="DEMO-02", cell_line="DEMO-NORM-HAEM", dataset=ds,
        study="DEMO-S1", publication="SYNTH-PUB-1", lab="Lab Alpha", n_bio=3, seed=110,
        **normal)
    # aggregator copy of study S1 (not independent)
    add(surface=s1, grid_a=GRID, grid_b=GRID, drug_a="DEMO-01", drug_b="DEMO-02",
        cell_line="DEMO-BRCA-1", model_type="cancer", dataset="demo_aggregator",
        study="AGG-001", publication="", lab="", n_bio=3, seed=100, parent=ds, **base)
    # sequential schedule experiment (stratified separately)
    add(surface=_surface(0.3, 1.2, 0.5, 1.0, shift=0.0), grid_a=GRID, grid_b=GRID,
        drug_a="DEMO-01", drug_b="DEMO-02", cell_line="DEMO-BRCA-1", model_type="cancer",
        dataset=ds, study="DEMO-S4", publication="SYNTH-PUB-4", lab="Lab Alpha", n_bio=3,
        seed=111, schedule="a_then_b", **base)

    # 2. high synergy but at high concentrations
    s2 = _surface(20.0, 1.5, 30.0, 1.2, shift=50.0)
    for i, (study, pub, lab) in enumerate([("DEMO-S5", "SYNTH-PUB-5", "Lab Delta"),
                                           ("DEMO-S6", "SYNTH-PUB-6", "Lab Epsilon")]):
        add(surface=s2, grid_a=HIGH_GRID, grid_b=HIGH_GRID, drug_a="DEMO-03", drug_b="DEMO-04",
            cell_line="DEMO-BRCA-1", model_type="cancer", dataset=ds, study=study,
            publication=pub, lab=lab, n_bio=3, seed=200 + i, **base)
    add(surface=_surface(80.0, 1.0, 90.0, 1.0), grid_a=HIGH_GRID, grid_b=HIGH_GRID,
        drug_a="DEMO-03", drug_b="DEMO-04", cell_line="DEMO-NORM-HAEM", dataset=ds,
        study="DEMO-S5", publication="SYNTH-PUB-5", lab="Lab Delta", n_bio=3, seed=210,
        **normal)

    # 3. strong efficacy, no normal-cell data
    s3 = _surface(0.2, 1.0, 0.4, 1.1, shift=50.0)
    for i, (study, pub, lab) in enumerate([("DEMO-S7", "SYNTH-PUB-7", "Lab Zeta"),
                                           ("DEMO-S8", "SYNTH-PUB-8", "Lab Eta")]):
        add(surface=s3, grid_a=GRID, grid_b=GRID, drug_a="DEMO-05", drug_b="DEMO-06",
            cell_line="DEMO-BRCA-2", model_type="cancer", dataset=ds, study=study,
            publication=pub, lab=lab, n_bio=3, seed=300 + i, **base)

    # 4. contradictory studies
    add(surface=_surface(0.3, 1.0, 0.3, 1.0, shift=50.0), grid_a=GRID, grid_b=GRID,
        drug_a="DEMO-07", drug_b="DEMO-08", cell_line="DEMO-BRCA-1", model_type="cancer",
        dataset=ds, study="DEMO-S9", publication="SYNTH-PUB-9", lab="Lab Theta", n_bio=3,
        seed=400, **base)
    add(surface=_surface(0.3, 1.0, 0.3, 1.0, antagonism=0.6), grid_a=GRID, grid_b=GRID,
        drug_a="DEMO-07", drug_b="DEMO-08", cell_line="DEMO-BRCA-1", model_type="cancer",
        dataset=ds, study="DEMO-S10", publication="SYNTH-PUB-10", lab="Lab Iota", n_bio=3,
        seed=401, **base)
    add(surface=_surface(4.0, 1.0, 4.0, 1.0), grid_a=GRID, grid_b=GRID, drug_a="DEMO-07",
        drug_b="DEMO-08", cell_line="DEMO-NORM-HAEM", dataset=ds, study="DEMO-S9",
        publication="SYNTH-PUB-9", lab="Lab Theta", n_bio=3, seed=410, **normal)

    # 5. insufficient dose coverage: one concentration each, no replicates, schedule unknown
    add(surface=_surface(0.5, 1.0, 0.5, 1.0, shift=50.0), grid_a=(0.0, 1.0), grid_b=(0.0, 1.0),
        drug_a="DEMO-09", drug_b="DEMO-10", cell_line="DEMO-CRC-1", model_type="cancer",
        dataset=ds, study="DEMO-S11", publication="SYNTH-PUB-11", lab="Lab Kappa", n_bio=1,
        seed=500, schedule="unknown", tissue="colon",
        cancer_type="colorectal carcinoma (synthetic)", noise=0.02)

    # 6. missing PK for DEMO-12
    s6 = _surface(0.2, 1.1, 0.3, 1.0, shift=50.0)
    for i, (study, pub, lab) in enumerate([("DEMO-S12", "SYNTH-PUB-12", "Lab Lambda"),
                                           ("DEMO-S13", "SYNTH-PUB-13", "Lab Mu")]):
        add(surface=s6, grid_a=GRID, grid_b=GRID, drug_a="DEMO-11", drug_b="DEMO-12",
            cell_line="DEMO-BRCA-2", model_type="cancer", dataset=ds, study=study,
            publication=pub, lab=lab, n_bio=3, seed=600 + i, **base)
    add(surface=_surface(5.0, 1.0, 6.0, 1.0), grid_a=GRID, grid_b=GRID, drug_a="DEMO-11",
        drug_b="DEMO-12", cell_line="DEMO-NORM-HAEM", dataset=ds, study="DEMO-S12",
        publication="SYNTH-PUB-12", lab="Lab Lambda", n_bio=3, seed=610, **normal)

    df = pd.DataFrame(rows)[MEASUREMENT_COLUMNS]
    df["is_duplicate"] = False
    return df


def _drugs() -> pd.DataFrame:
    rows = []
    for i in range(1, 13):
        rows.append(dict(canonical_name=f"DEMO-{i:02d}", synonyms=f"demo{i:02d}|DEMO{i:02d}",
                         chembl_id="", pubchem_cid="", drugbank_id="", nsc_id="",
                         salt_form="", parent_canonical_name="", inchikey="",
                         molecular_weight=300 + 25 * i,
                         molecular_weight_source="SYNTHETIC", is_synthetic="true"))
    return pd.DataFrame(rows)


def _cell_lines() -> pd.DataFrame:
    rows = [("DEMO-BRCA-1", "breast", "breast carcinoma (synthetic)", "cancer"),
            ("DEMO-BRCA-2", "breast", "breast carcinoma (synthetic)", "cancer"),
            ("DEMO-CRC-1", "colon", "colorectal carcinoma (synthetic)", "cancer"),
            ("DEMO-NORM-HAEM", "haematopoietic", "", "normal")]
    return pd.DataFrame([dict(canonical_name=n, synonyms="", depmap_id="",
                              cellosaurus_accession="", tissue=t, cancer_type=c, model_type=m,
                              is_synthetic="true") for n, t, c, m in rows])


def _pk() -> pd.DataFrame:
    """Synthetic PK. Units deliberately mixed (ng/mL, µM, %) to exercise conversion."""
    rows = []

    def rec(drug, param, value, unit, **kw):
        rows.append(dict(record_id=f"PK-{drug}-{param}", drug=drug, parameter=param, value=value,
                         unit=unit, dose=kw.get("dose", "synthetic dose"), route="oral",
                         regimen=kw.get("regimen", "once daily, steady state (synthetic)"),
                         dosing_interval_h=kw.get("tau", 24), steady_state="true",
                         population="synthetic patients", n_subjects=20,
                         variability_cv_percent=kw.get("cv", 35), matrix="plasma",
                         active_metabolite="", source_type="synthetic", source_citation=CITE,
                         source_url="", accessed="2026-11-03", is_synthetic="true", notes=""))
    mw = {f"DEMO-{i:02d}": 300 + 25 * i for i in range(1, 13)}
    # scenario 1: unbound Cmax well above effective conc (~0.1-0.3 uM)
    rec("DEMO-01", "cmax_total", 5.0 * mw["DEMO-01"], "ng/mL")   # 5 uM
    rec("DEMO-01", "fraction_unbound", 0.2, "fraction")            # Cu = 1 uM
    rec("DEMO-01", "half_life", 30, "h")
    rec("DEMO-02", "cmax_unbound", 2.0, "uM")
    rec("DEMO-02", "half_life", 40, "h")
    # scenario 2: Cmax far below effective concentrations (10-100 uM)
    rec("DEMO-03", "cmax_total", 0.5, "uM")
    rec("DEMO-03", "protein_binding_percent", 90, "%")
    rec("DEMO-03", "half_life", 8, "h")
    rec("DEMO-04", "cmax_total", 0.8, "uM")
    rec("DEMO-04", "fraction_unbound", 0.1, "fraction")
    rec("DEMO-04", "half_life", 12, "h")
    # scenario 3
    rec("DEMO-05", "cmax_unbound", 1.5, "uM")
    rec("DEMO-05", "half_life", 24, "h")
    rec("DEMO-06", "cmax_unbound", 2.0, "uM")
    rec("DEMO-06", "half_life", 36, "h")
    # scenario 4
    rec("DEMO-07", "cmax_unbound", 1.0, "uM")
    rec("DEMO-08", "cmax_unbound", 1.0, "uM")
    # scenario 5: total only
    rec("DEMO-09", "cmax_total", 3.0, "uM")
    rec("DEMO-10", "cmax_total", 2.0, "uM")
    # scenario 6: DEMO-12 has no PK at all
    rec("DEMO-11", "cmax_unbound", 1.2, "uM")
    rec("DEMO-11", "half_life", 20, "h")
    return pd.DataFrame(rows)


def _targets() -> pd.DataFrame:
    rows = []
    for i in range(1, 12):  # DEMO-12 deliberately without annotation
        rows.append(dict(drug=f"DEMO-{i:02d}", gene_symbol=f"DEMOGENE-{i}",
                         uniprot=f"DEMOP{i:05d}", action_type="INHIBITOR",
                         source="SYNTHETIC annotation", source_id=f"DEMO-T{i}",
                         is_synthetic="true"))
    return pd.DataFrame(rows)


def _pathways() -> pd.DataFrame:
    rows = []
    for i in range(1, 12):
        rows.append(dict(uniprot=f"DEMOP{i:05d}", stId=f"R-DEMO-{(i + 1) // 2}",
                         name=f"Synthetic pathway {(i + 1) // 2}"))
        rows.append(dict(uniprot=f"DEMOP{i:05d}", stId="R-DEMO-100",
                         name="Synthetic shared signalling pathway"))
    return pd.DataFrame(rows)


def _gene_effects() -> pd.DataFrame:
    rng = np.random.default_rng(7)
    rows = []
    for cl in ("DEMO-BRCA-1", "DEMO-BRCA-2", "DEMO-CRC-1"):
        for i in range(1, 12):
            v = float(np.round(rng.normal(-0.4, 0.4), 3))
            rows.append(dict(cell_line=cl, depmap_id="", gene=f"DEMOGENE-{i}", gene_effect=v,
                             is_dependency=v < -0.5))
    return pd.DataFrame(rows)


def _external() -> pd.DataFrame:
    return pd.DataFrame([
        dict(evidence_id="EXT-1", drug_a="DEMO-01", drug_b="DEMO-02", level="animal_model",
             description="Synthetic xenograft study (fictitious)", finding="supports",
             citation=CITE, is_synthetic="true"),
        dict(evidence_id="EXT-2", drug_a="DEMO-03", drug_b="DEMO-04",
             level="computational_prediction", description="Synthetic ML prediction",
             finding="supports", citation=CITE, is_synthetic="true"),
    ])


def generate_demo(outdir: str | Path) -> dict[str, int]:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    m = build_measurements()
    m.to_csv(out / "measurements.csv", index=False)
    _drugs().to_csv(out / "drugs.csv", index=False)
    _cell_lines().to_csv(out / "cell_lines.csv", index=False)
    _pk().to_csv(out / "pk_curated.csv", index=False)
    _targets().to_csv(out / "drug_targets.csv", index=False)
    _pathways().to_csv(out / "pathways.csv", index=False)
    _gene_effects().to_csv(out / "gene_effects.csv", index=False)
    _external().to_csv(out / "external_evidence.csv", index=False)
    trials = {"DEMO-01|DEMO-02": [dict(
        nct_id="NCT-DEMO-0001", title="Synthetic trial registration (fictitious)",
        phases=["PHASE1"], overall_status="RECRUITING", conditions=["synthetic"],
        interventions=["DEMO-01", "DEMO-02"], has_results=False,
        source_url="https://example.invalid/synthetic", accessed="2026-11-03")]}
    (out / "clinical_trials.json").write_text(json.dumps(trials, indent=2))
    (out / "README.md").write_text(
        f"# {SYNTHETIC_LABEL}\n\nGenerated by `combotrans demo generate` "
        "(src/combotrans/demo.py). All names, values and citations are fictitious.\n")
    return {"measurements": len(m), "drugs": 12}
