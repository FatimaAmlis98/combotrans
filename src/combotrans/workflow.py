"""End-to-end workflow used by the CLI, API, dashboard and reports.

``Workspace`` gathers the harmonised measurements and reference data; ``assess_combination``
runs QC-aware efficacy, exposure, selectivity, reproducibility, biological context, evidence
grading, integration, gap detection and recommendations, and builds the provenance graph.

Synthetic demonstration data live in ``data/demo`` and are loaded only with
``Workspace.load_demo()``; they are never mixed with ``data/processed`` (real data) unless
explicitly requested, and every output carries ``contains_synthetic_data``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pandas as pd

from combotrans import DISCLAIMER, __version__
from combotrans.biology.molecular_context import BiologicalContext, build_context
from combotrans.biology.targets import load_targets
from combotrans.config import data_dir, evidence_rules, project_root
from combotrans.core.models import ClinicalTrialRecord, PKRecord
from combotrans.efficacy.engine import EfficacyResult, run_efficacy
from combotrans.efficacy.matrix import list_blocks
from combotrans.evidence.dimensions import (
    efficacy_dimension,
    exposure_dimension,
    reproducibility_dimension,
    selectivity_dimension,
)
from combotrans.evidence.evidence_grading import grade_evidence
from combotrans.evidence.evidence_graph import build_evidence_graph, graph_to_json
from combotrans.evidence.gap_detection import detect_gaps
from combotrans.evidence.integration import classify, interpretation_text
from combotrans.evidence.models import ExternalEvidence, TranslationalAssessment
from combotrans.evidence.recommendations import attach_recommendations
from combotrans.evidence.uncertainty import overall_completeness
from combotrans.harmonization.cell_line_normalization import CellLineRegistry
from combotrans.harmonization.deduplication import combination_id, orient_pairs
from combotrans.harmonization.drug_normalization import DrugRegistry, map_drug_column
from combotrans.ingestion.generic_upload import read_processed_csv
from combotrans.ingestion.pharmacokinetics import load_pk_file, load_pk_profiles
from combotrans.pharmacokinetics.compatibility import ExposureAssessment, assess_exposure
from combotrans.reproducibility.engine import ReproducibilityAssessment, assess_reproducibility
from combotrans.selectivity.engine import SelectivityAssessment, assess_selectivity


def demo_dir() -> Path:
    return project_root() / "data" / "demo"


def canonicalize_drugs(df: pd.DataFrame, registry: DrugRegistry | None
                       ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rename ``drug_a``/``drug_b`` to registry canonical names and re-orient the pairs.

    Processed files keep source identifiers (e.g. NCI-ALMANAC ``NSC125973``), while PK
    records, targets and molecular weights are keyed by canonical name, so without this
    step a registered drug never meets its PK. Unmapped and ambiguous identifiers are left
    unchanged (and listed in the returned report); ``*_original`` columns are untouched.
    """
    empty = pd.DataFrame(columns=["original", "canonical", "status", "candidates"])
    if registry is None or df.empty or "drug_a" not in df or "drug_b" not in df:
        return df, empty
    df = df.copy()
    reports = []
    for col in ("drug_a", "drug_b"):
        src = df[col].fillna("").astype(str)
        mapped, rep = map_drug_column(src, registry)
        df[col] = mapped.fillna(src).astype(str)
        reports.append(rep)
    report = pd.concat(reports).drop_duplicates("original").reset_index(drop=True)
    return orient_pairs(df), report


@dataclass
class Workspace:
    data: pd.DataFrame
    drugs: DrugRegistry | None = None
    cell_lines: CellLineRegistry | None = None
    pk_records: list[PKRecord] = field(default_factory=list)
    pk_profiles: pd.DataFrame | None = None
    targets: pd.DataFrame = field(default_factory=pd.DataFrame)
    pathways: pd.DataFrame | None = None
    gene_effects: pd.DataFrame | None = None
    cell_line_identity: pd.DataFrame | None = None
    external_evidence: list[ExternalEvidence] = field(default_factory=list)
    trials: dict[str, list[ClinicalTrialRecord]] = field(default_factory=dict)
    source: str = "processed"
    drug_mapping: pd.DataFrame = field(default_factory=pd.DataFrame)

    @property
    def is_synthetic(self) -> bool:
        return bool(len(self.data)) and bool(self.data["is_synthetic"].astype(bool).any())

    # ---------------------------------------------------------------- loading
    @classmethod
    def from_directory(cls, measurements: list[Path], reference: Path, source: str
                       ) -> Workspace:
        frames = [read_processed_csv(p) for p in measurements if p.exists()]
        df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        if "is_duplicate" not in df and len(df):
            df["is_duplicate"] = False

        def opt(name: str) -> Path | None:
            p = reference / name
            return p if p.exists() else None

        drugs = DrugRegistry.from_csv(opt("drugs.csv")) if opt("drugs.csv") else None
        df, drug_mapping = canonicalize_drugs(df, drugs)
        cls_ = CellLineRegistry.from_csv(opt("cell_lines.csv")) if opt("cell_lines.csv") else None
        pk = load_pk_file(opt("pk_curated.csv"))[0] if opt("pk_curated.csv") else []
        prof = load_pk_profiles(opt("pk_profiles.csv")) if opt("pk_profiles.csv") else None
        targets = load_targets(reference / "drug_targets.csv")
        pw = pd.read_csv(opt("pathways.csv"), dtype=str) if opt("pathways.csv") else None
        ge = pd.read_csv(opt("gene_effects.csv")) if opt("gene_effects.csv") else None
        ident = (pd.read_csv(opt("cell_line_identity.csv"), dtype=str, keep_default_na=False)
                 if opt("cell_line_identity.csv") else None)
        ext = []
        if opt("external_evidence.csv"):
            for r in pd.read_csv(opt("external_evidence.csv"), dtype=str,
                                 keep_default_na=False).to_dict("records"):
                r["is_synthetic"] = str(r.get("is_synthetic", "")).lower() == "true"
                ext.append(ExternalEvidence(**r))
        trials: dict[str, list[ClinicalTrialRecord]] = {}
        if opt("clinical_trials.json"):
            raw = json.loads(opt("clinical_trials.json").read_text())
            trials = {k: [ClinicalTrialRecord(**t) for t in v] for k, v in raw.items()}
        return cls(data=df, drugs=drugs, cell_lines=cls_, pk_records=pk, pk_profiles=prof,
                   targets=targets, pathways=pw, gene_effects=ge, cell_line_identity=ident,
                   external_evidence=ext, trials=trials, source=source,
                   drug_mapping=drug_mapping)

    @classmethod
    def load(cls, datasets: list[str] | None = None) -> Workspace:
        """Real (non-demo) data from data/processed and data/reference."""
        proc = data_dir() / "processed"
        files = [proc / f"{d}.csv" for d in datasets] if datasets else sorted(proc.glob("*.csv"))
        return cls.from_directory(files, data_dir() / "reference", "processed")

    @classmethod
    def load_demo(cls) -> Workspace:
        d = demo_dir()
        return cls.from_directory([d / "measurements.csv"], d, "demo")

    # ---------------------------------------------------------------- queries
    def combinations(self) -> pd.DataFrame:
        b = list_blocks(self.data)
        if b.empty:
            return b
        b = b[b["model_type"] == "cancer"].copy()
        b.insert(0, "combination_id", [combination_id(x, y) for x, y in
                                       zip(b["drug_a"], b["drug_b"], strict=True)])
        return b.reset_index(drop=True)

    def resolve_combination(self, combo_id: str) -> tuple[str, str]:
        c = self.combinations()
        hit = c[c["combination_id"] == combo_id]
        if hit.empty:
            raise KeyError(f"Unknown combination id {combo_id!r}")
        return str(hit.iloc[0]["drug_a"]), str(hit.iloc[0]["drug_b"])

    def default_cell_line(self, drug_a: str, drug_b: str) -> str:
        c = self.combinations()
        c = c[(c["drug_a"] == drug_a) & (c["drug_b"] == drug_b)]
        if c.empty:
            raise KeyError(f"No cancer-model data for {drug_a} + {drug_b}")
        return str(c.sort_values("n_measurements", ascending=False).iloc[0]["cell_line"])

    def drug_identity(self, drugs: list[str]) -> dict[str, str]:
        if self.drugs is None:
            return {d: "no_registry" for d in drugs}
        return {d: ("mapped" if d in self.drugs else self.drugs.map(d).status) for d in drugs}


@dataclass
class CombinationAnalysis:
    efficacy: EfficacyResult
    exposure: ExposureAssessment
    selectivity: SelectivityAssessment
    reproducibility: ReproducibilityAssessment
    biology: BiologicalContext
    assessment: TranslationalAssessment
    graph: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "assessment": self.assessment.model_dump(mode="json"),
            "efficacy": self.efficacy.to_dict(),
            "exposure": self.exposure.to_dict(),
            "selectivity": self.selectivity.to_dict(),
            "reproducibility": self.reproducibility.to_dict(),
            "biology": self.biology.to_dict(),
            "provenance_graph": self.graph,
        }


def assess_combination(ws: Workspace, drug_a: str, drug_b: str, cell_line: str | None = None,
                       schedule: str | None = None, duration_h: float | None = None,
                       n_resamples: int | None = None, bootstrap: bool = True
                       ) -> CombinationAnalysis:
    a, b = sorted([drug_a, drug_b])
    cell_line = cell_line or ws.default_cell_line(a, b)
    if schedule is None:
        blocks = ws.combinations()
        blk = blocks[(blocks["drug_a"] == a) & (blocks["drug_b"] == b) &
                     (blocks["cell_line"] == cell_line)]
        if len(blk) > 1:
            schedule = str(blk.sort_values("n_measurements", ascending=False).iloc[0]["schedule"])
    eff = run_efficacy(ws.data, a, b, cell_line, schedule, duration_h, bootstrap=bootstrap,
                       n_resamples=n_resamples)
    exp = assess_exposure(eff, ws.pk_records, ws.drugs, ws.pk_profiles)
    sel = assess_selectivity(ws.data, eff)
    rep = assess_reproducibility(ws.data, a, b, n_resamples=min(n_resamples or 300, 300))
    bio = build_context(a, b, cell_line, ws.targets, ws.gene_effects,
                        pathway_table=ws.pathways, cell_line_identity=ws.cell_line_identity)
    key = f"{a}|{b}"
    trials = ws.trials.get(key, [])
    ext = [e for e in ws.external_evidence if {e.drug_a, e.drug_b} == {a, b}]
    levels = grade_evidence(len(rep.experiments), rep.status, rep.reproduced_direction, ext,
                            trials)
    dims = {
        "efficacy": efficacy_dimension(eff),
        "exposure": exposure_dimension(exp, eff.matrix.duration_h is not None),
        "selectivity": selectivity_dimension(sel),
        "reproducibility": reproducibility_dimension(rep, eff.status),
    }
    category, rationale = classify(dims)
    if levels["contradicting_evidence"]:
        rationale.append(f"{len(levels['contradicting_evidence'])} curated external evidence "
                         "item(s) contradict the combination (see evidence levels).")
    synthetic = bool(eff.matrix.is_synthetic or exp.contains_synthetic_pk or ws.is_synthetic)
    ctx = {"efficacy": eff, "exposure": exp, "selectivity": sel, "reproducibility": rep,
           "biology": bio, "drug_identity": ws.drug_identity([a, b])}
    gaps = attach_recommendations(detect_gaps(ctx, dims), a, b, cell_line)
    cid = combination_id(a, b)
    bliss = eff.synergy_summary.get("bliss", {})
    assessment = TranslationalAssessment(
        combination_id=cid, drug_a=a, drug_b=b, cell_line=cell_line, category=category,
        category_rationale=rationale, dimensions=dims,
        evidence_completeness=overall_completeness({k: v.completeness for k, v in dims.items()}),
        evidence_levels=levels, gaps=gaps,
        interpretation=interpretation_text(category, dims, a, b, cell_line, synthetic),
        rule_set_version=evidence_rules()["rule_set_version"],
        contains_synthetic_data=synthetic, disclaimer=DISCLAIMER, software_version=__version__,
        analysis_timestamp=datetime.now(UTC).isoformat(),
        synergy_only_rank_basis={"bliss_mean": bliss.get("mean"),
                                 "zip_mean": (eff.synergy_summary.get("zip") or {}).get("mean")})
    graph = build_evidence_graph(
        cid, a, b, rep.experiments, eff.synergy_summary, eff.matrix.experiment_ids,
        exp.pk, [t.model_dump(mode="json") for t in trials],
        assessment.model_dump(mode="json"), sel.combination_comparisons)
    return CombinationAnalysis(eff, exp, sel, rep, bio, assessment, graph_to_json(graph))
