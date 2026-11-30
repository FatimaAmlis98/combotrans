"""ComboTrans command-line interface (Typer).

Every command calls the scientific engine; nothing here prints placeholder output.
Use ``--demo`` to run on the synthetic demonstration dataset (clearly labelled).
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import typer
import yaml

from combotrans import DISCLAIMER, __version__
from combotrans.config import data_dir, load_config
from combotrans.core.models import SYNTHETIC_LABEL

app = typer.Typer(help="ComboTrans: translational evidence assessment for cancer drug "
                       "combinations.", no_args_is_help=True)
datasets_app = typer.Typer(help="Registered data sources.", no_args_is_help=True)
data_app = typer.Typer(help="Import experimental data.", no_args_is_help=True)
quality_app = typer.Typer(help="Experimental quality control.", no_args_is_help=True)
efficacy_app = typer.Typer(help="Combination efficacy and synergy.", no_args_is_help=True)
exposure_app = typer.Typer(help="PK exposure compatibility.", no_args_is_help=True)
selectivity_app = typer.Typer(help="Cancer selectivity.", no_args_is_help=True)
repro_app = typer.Typer(help="Cross-study reproducibility.", no_args_is_help=True)
trans_app = typer.Typer(help="Translational evidence assessment.", no_args_is_help=True)
report_app = typer.Typer(help="Research reports.", no_args_is_help=True)
demo_app = typer.Typer(help="Synthetic demonstration data.", no_args_is_help=True)
pk_app = typer.Typer(help="Pharmacokinetic evidence curation aids.", no_args_is_help=True)
db_app = typer.Typer(help="Database schema migrations (SQLite or PostgreSQL).",
                     no_args_is_help=True)
biology_app = typer.Typer(help="Biological context sources (DepMap, Cellosaurus).",
                          no_args_is_help=True)
for name, sub in (("datasets", datasets_app), ("data", data_app), ("quality", quality_app),
                  ("efficacy", efficacy_app), ("exposure", exposure_app),
                  ("selectivity", selectivity_app), ("reproducibility", repro_app),
                  ("translational", trans_app), ("report", report_app), ("demo", demo_app),
                  ("pk", pk_app), ("db", db_app), ("biology", biology_app)):
    app.add_typer(sub, name=name)

DemoOpt = typer.Option(False, "--demo", help="Use the synthetic demonstration dataset.")
CombOpt = typer.Option(..., "--combination", "-c",
                       help="Combination id (COMB-xxxxxxxx) or 'DRUG_A+DRUG_B'.")
CellOpt = typer.Option(None, "--cell-line", help="Cancer cell line (default: most data).")


def _ws(demo: bool):
    from combotrans.workflow import Workspace
    ws = Workspace.load_demo() if demo else Workspace.load()
    if ws.data.empty:
        typer.echo("No data found. Import data (combotrans data import) or use --demo.", err=True)
        raise typer.Exit(1)
    if ws.is_synthetic:
        typer.secho(SYNTHETIC_LABEL, fg=typer.colors.YELLOW, err=True)
    return ws


def _pair(ws, combination: str) -> tuple[str, str]:
    if "+" in combination:
        a, b = combination.split("+", 1)
        return tuple(sorted([a.strip(), b.strip()]))  # type: ignore[return-value]
    return ws.resolve_combination(combination)


def _echo(obj) -> None:
    from combotrans.reporting.json import to_jsonable
    typer.echo(json.dumps(to_jsonable(obj), indent=2))


@app.command()
def version() -> None:
    """Print the software version."""
    typer.echo(f"ComboTrans {__version__}")


@app.command()
def init() -> None:
    """Create data directories and initialise the database."""
    from combotrans.database.connection import init_db
    for sub in ("raw", "interim", "processed", "reference", "external", "manifests", "reports"):
        (data_dir() / sub).mkdir(parents=True, exist_ok=True)
    init_db()
    typer.echo(f"Initialised data directory {data_dir()} and database.")


# ------------------------------------------------------------------ datasets
@datasets_app.command("list")
def datasets_list() -> None:
    """List registered data sources and how they are accessed."""
    from combotrans.ingestion.manifest import list_manifests
    reg = load_config("datasets")["datasets"]
    imported = {m.dataset_id: m for m in list_manifests()}
    for key, info in reg.items():
        m = imported.get(key)
        status = f"imported ({m.records_imported} records)" if m else "not imported"
        typer.echo(f"{key:24s} {info['access']:9s} {status:28s} {info['name']}")


@datasets_app.command("download")
def datasets_download(dataset: str, force: bool = False) -> None:
    """Download an automatically accessible dataset (verifies SHA-256)."""
    from combotrans.core.exceptions import DataSourceUnavailableError
    from combotrans.ingestion.download import download_dataset
    try:
        p = download_dataset(dataset, force=force)
    except DataSourceUnavailableError as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(2) from exc
    typer.echo(f"Downloaded and verified: {p}")


@datasets_app.command("validate")
def datasets_validate() -> None:
    """Re-verify checksums of raw files recorded in manifests."""
    from combotrans.core.provenance import sha256_file
    from combotrans.ingestion.manifest import list_manifests
    bad = 0
    for m in list_manifests():
        for fname, digest in m.raw_files.items():
            p = data_dir() / "raw" / m.dataset_id / fname
            ok = p.exists() and sha256_file(p) == digest
            bad += not ok
            typer.echo(f"{m.dataset_id:20s} {fname:40s} {'OK' if ok else 'MISSING/CHANGED'}")
    raise typer.Exit(1 if bad else 0)


# ------------------------------------------------------------------ data import
@data_app.command("import")
def data_import(
    file: Path = typer.Option(..., "--file", exists=True, readable=True),
    dataset_id: str = typer.Option(None, "--dataset-id"),
    source: str = typer.Option("generic", help="generic | drugcomb | drugcombdb | nci_almanac"),
    mapping: Path = typer.Option(None, help="YAML with 'columns' and 'constants'."),
    response_type: str = typer.Option(None, help="If not given in the file/mapping."),
    synthetic: bool = typer.Option(False, help="Flag the data as synthetic."),
    scored: Path = typer.Option(None, help="DrugCombDB drugcombs_scored.csv (block -> cell line); "
                                "required with --source drugcombdb."),
    store_db: bool = typer.Option(True, help="Also store measurements in the database."),
) -> None:
    """Import, validate and harmonise an experimental dataset."""
    from combotrans.harmonization.drug_normalization import DrugRegistry
    from combotrans.harmonization.pipeline import ColumnMapping
    ref = data_dir() / "reference"
    reg = DrugRegistry.from_csv(ref / "drugs.csv") if (ref / "drugs.csv").exists() else None
    cm = None
    if mapping:
        y = yaml.safe_load(mapping.read_text())
        cm = ColumnMapping(columns=y.get("columns", {}), constants=y.get("constants", {}))
    ds = dataset_id or file.stem
    if source == "nci_almanac":
        from combotrans.ingestion.nci_almanac import import_almanac
        data, _ = import_almanac(file, ds)
        typer.echo(f"Imported {len(data)} NCI-ALMANAC records as {ds}")
        return
    if source == "drugcomb":
        from combotrans.ingestion.drugcomb import import_drugcomb
        res = import_drugcomb(file, ds, cm, drug_registry=reg)
    elif source == "drugcombdb":
        from combotrans.ingestion.drugcombdb import import_drugcombdb
        if scored is None:
            typer.echo("--scored is required for DrugCombDB (cell lines are in the scored file)",
                       err=True)
            raise typer.Exit(1)
        res = import_drugcombdb(file, scored, ds)
        typer.echo(res.source_checks.to_string(index=False))
    else:
        from combotrans.ingestion.generic_upload import import_file
        res = import_file(file, ds, cm, drug_registry=reg, is_synthetic=synthetic,
                          default_response_type=response_type)
    if store_db:
        from combotrans.database.repositories import save_dataset
        save_dataset(res.manifest, res.harmonization.data)
    h = res.harmonization
    typer.echo(f"Dataset {ds}: {h.n_imported} records imported, {h.n_rejected} rejected "
               f"(see data/interim/{ds}/rejected_rows.csv). Processed: {res.processed_path}")


# ------------------------------------------------------------------ analyses
@quality_app.command("run")
def quality_run(dataset: str = typer.Option(None, "--dataset"), demo: bool = DemoOpt,
                output: Path = typer.Option(None, help="Write the full JSON report here.")
                ) -> None:
    """Run the experimental QC engine on a dataset."""
    from combotrans.quality.data_quality import run_quality
    ws = _ws(demo)
    df = ws.data if not dataset else ws.data[ws.data["dataset_id"] == dataset]
    rep = run_quality(df)
    typer.echo(f"Overall suitability: {rep.overall_status.value}; warnings: {rep.counts()}")
    for w in rep.warnings:
        typer.echo(f"[{w.severity.value.upper()}] {w.code}: {w.detected}")
    typer.echo(f"Dose matrices assessed: {len(rep.matrices)}")
    if output:
        output.write_text(rep.model_dump_json(indent=2))


@efficacy_app.command("run")
def efficacy_run(combination: str = CombOpt, cell_line: str = CellOpt, demo: bool = DemoOpt,
                 n_resamples: int = typer.Option(200, help="Bootstrap resamples.")) -> None:
    """Fit monotherapies and compute Bliss, HSA, Loewe and ZIP with uncertainty."""
    from combotrans.efficacy.engine import run_efficacy
    ws = _ws(demo)
    a, b = _pair(ws, combination)
    res = run_efficacy(ws.data, a, b, cell_line or ws.default_cell_line(a, b),
                       n_resamples=n_resamples)
    d = res.to_dict()
    _echo({k: d[k] for k in ("drug_a", "drug_b", "cell_line", "status", "status_reasons",
                             "synergy_summary", "efficacy_summary", "metric_comparison",
                             "fit_errors")})


@exposure_app.command("assess")
def exposure_assess(combination: str = CombOpt, cell_line: str = CellOpt,
                    demo: bool = DemoOpt) -> None:
    """Compare effective experimental concentrations with human exposure."""
    from combotrans.efficacy.engine import run_efficacy
    from combotrans.pharmacokinetics.compatibility import assess_exposure
    ws = _ws(demo)
    a, b = _pair(ws, combination)
    eff = run_efficacy(ws.data, a, b, cell_line or ws.default_cell_line(a, b), bootstrap=False)
    out = assess_exposure(eff, ws.pk_records, ws.drugs, ws.pk_profiles)
    d = out.to_dict()
    d.pop("provenance")
    _echo(d)


@selectivity_app.command("assess")
def selectivity_assess(combination: str = CombOpt, cell_line: str = CellOpt,
                       demo: bool = DemoOpt) -> None:
    """Compare combination activity in cancer vs non-malignant models."""
    from combotrans.efficacy.engine import run_efficacy
    from combotrans.selectivity.engine import assess_selectivity
    ws = _ws(demo)
    a, b = _pair(ws, combination)
    eff = run_efficacy(ws.data, a, b, cell_line or ws.default_cell_line(a, b), bootstrap=False)
    d = assess_selectivity(ws.data, eff).to_dict()
    d.pop("provenance")
    _echo(d)


@repro_app.command("assess")
def reproducibility_assess(combination: str = CombOpt, demo: bool = DemoOpt) -> None:
    """Assess reproducibility across independent studies."""
    from combotrans.reproducibility.engine import assess_reproducibility
    ws = _ws(demo)
    a, b = _pair(ws, combination)
    d = assess_reproducibility(ws.data, a, b).to_dict()
    _echo({k: d[k] for k in ("status", "reproduced_direction", "reasons", "units",
                             "meta_analysis", "contradictions", "independence_edges")})


@trans_app.command("assess")
def translational_assess(combination: str = typer.Option(None, "--combination", "-c"),
                         cell_line: str = CellOpt, demo: bool = DemoOpt,
                         all_: bool = typer.Option(False, "--all",
                                                   help="Assess every combination."),
                         n_resamples: int = 200, store: bool = True) -> None:
    """Run the full translational evidence assessment."""
    from combotrans.harmonization.deduplication import combination_id
    from combotrans.workflow import assess_combination
    ws = _ws(demo)
    if all_:
        pairs = ws.combinations()[["drug_a", "drug_b"]].drop_duplicates().itertuples(index=False)
        targets = [(p.drug_a, p.drug_b) for p in pairs]
    elif combination:
        targets = [_pair(ws, combination)]
    else:
        typer.echo("Give --combination or --all", err=True)
        raise typer.Exit(1)
    rows = []
    for a, b in targets:
        r = assess_combination(ws, a, b, None if all_ else cell_line, n_resamples=n_resamples)
        A = r.assessment
        if store:
            from combotrans.database.repositories import save_analysis
            save_analysis("translational", combination_id(a, b), a, b, A.cell_line,
                          A.model_dump(mode="json"), A.category.value, A.contains_synthetic_data)
        rows.append({"combination_id": A.combination_id, "drug_a": a, "drug_b": b,
                     "cell_line": A.cell_line, "category": A.category.value,
                     **{k: v.status for k, v in A.dimensions.items()},
                     "n_gaps": len(A.gaps)})
        if not all_:
            _echo({"category": A.category.value, "rationale": A.category_rationale,
                   "dimensions": {k: {"status": v.status, "direction": v.direction,
                                      "rationale": v.rationale}
                                  for k, v in A.dimensions.items()},
                   "gaps": [{"category": g.category.value, "description": g.description,
                             "recommendation": g.recommendation} for g in A.gaps],
                   "interpretation": A.interpretation})
    if all_:
        typer.echo(pd.DataFrame(rows).to_string(index=False))
    typer.echo(DISCLAIMER, err=True)


@report_app.command("generate")
def report_generate(combination: str = CombOpt, cell_line: str = CellOpt, demo: bool = DemoOpt,
                    formats: str = typer.Option("json,csv,pdf"),
                    n_resamples: int = 200) -> None:
    """Generate PDF/CSV/JSON research reports."""
    from combotrans.reporting.report_generator import generate_report
    from combotrans.workflow import assess_combination
    ws = _ws(demo)
    a, b = _pair(ws, combination)
    r = assess_combination(ws, a, b, cell_line, n_resamples=n_resamples)
    out = generate_report(r, tuple(f.strip() for f in formats.split(",")))
    typer.echo(f"Report {out['report_id']}:")
    for k, v in out["paths"].items():
        typer.echo(f"  {k}: {v}")


@demo_app.command("generate")
def demo_generate(outdir: Path = typer.Option(None)) -> None:
    """(Re)generate the deterministic synthetic demonstration dataset."""
    from combotrans.demo import generate_demo
    from combotrans.workflow import demo_dir
    res = generate_demo(outdir or demo_dir())
    typer.echo(f"{SYNTHETIC_LABEL}\nGenerated {res}")


@pk_app.command("label-candidates")
def pk_label_candidates(drug: str = typer.Option(..., "--drug", help="Generic drug name."),
                        out: Path = typer.Option(None, help="CSV path (default: "
                                                 "data/reference/pk_label_candidates/<drug>.csv)."),
                        max_labels: int = typer.Option(5)) -> None:
    """List candidate PK values from FDA labels (openFDA) for curator review.

    Nothing is written to pk_curated.csv: a curator must confirm each value, its population
    and regimen, and copy it there with the label citation.
    """
    from combotrans.pharmacokinetics.label_curation import label_candidates
    df, notes = label_candidates(drug, max_labels=max_labels)
    path = out or data_dir() / "reference" / "pk_label_candidates" / f"{drug.lower()}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    for n in notes:
        typer.echo(n)
    if len(df):
        typer.echo(df[["parameter_guess", "value", "unit", "qualifier", "context_flag",
                       "dose_hint"]].to_string(index=False))
    typer.echo(f"Wrote {path} (status: needs_review).")


@pk_app.command("review-package")
def pk_review_package(drugs: str = typer.Option(..., "--drugs", help="Comma-separated generic names."),
                      out: Path = typer.Option(None, help="Output folder (default: "
                                               "data/reference/pk_review).")) -> None:
    """Draft PK rows (FDA labels) and molecular weights (PubChem) for curator review.

    Writes pk_curated_DRAFT.csv, drugs_DRAFT.csv and REVIEW.md. ComboTrans never reads the
    draft files; a curator checks each row and copies it to pk_curated.csv / drugs.csv.
    """
    from combotrans.pharmacokinetics.review_package import build_review_package
    names = [d.strip() for d in drugs.split(",") if d.strip()]
    res = build_review_package(names, out or data_dir() / "reference" / "pk_review")
    typer.echo(f"{res['n_draft_rows']} draft rows for {res['n_drugs']} drug(s) in {res['outdir']}"
               " (status: draft_unreviewed; see REVIEW.md).")


# ------------------------------------------------------------------ biology
@biology_app.command("depmap-import")
def biology_depmap_import(
    gene_effect: Path = typer.Option(..., "--gene-effect", exists=True,
                                     help="DepMap CRISPRGeneEffect.csv"),
    model: Path = typer.Option(..., "--model", exists=True, help="DepMap Model.csv"),
    release: str = typer.Option(..., "--release", help="Release name, e.g. 'DepMap 24Q4 Public'"),
    genes: str = typer.Option("", "--genes",
                              help="Comma-separated gene symbols (default: genes in "
                                   "data/reference/drug_targets.csv)"),
    cell_lines: str = typer.Option("", "--cell-lines",
                                   help="Comma-separated names (default: cell lines in "
                                        "data/processed)"),
    cellosaurus: bool = typer.Option(True, "--cellosaurus/--no-cellosaurus",
                                     help="Resolve cell lines to RRIDs via Cellosaurus"),
) -> None:
    """Write data/reference/gene_effects.csv for the analysed cell lines, with a coverage
    report, Cellosaurus identities and the release provenance."""
    import json as _json
    from datetime import UTC, datetime

    import pandas as pd

    from combotrans.biology.cellosaurus import resolve_cell_lines
    from combotrans.biology.depmap import depmap_coverage, load_gene_effects
    from combotrans.biology.targets import load_targets
    from combotrans.core.provenance import sha256_file

    ref = data_dir() / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    gene_list = [g.strip() for g in genes.split(",") if g.strip()]
    if not gene_list:
        t = load_targets(ref / "drug_targets.csv")
        gene_list = sorted({g for x in t.get("gene_symbol", []) for g in str(x).split("|") if g})
    if not gene_list:
        raise typer.BadParameter("No genes: pass --genes or curate data/reference/drug_targets.csv")
    names = [c.strip() for c in cell_lines.split(",") if c.strip()]
    if not names:
        frames = [pd.read_csv(f, usecols=["cell_line"])
                  for f in sorted((data_dir() / "processed").glob("*.csv"))]
        names = sorted(set(pd.concat(frames)["cell_line"].dropna())) if frames else []
    if not names:
        raise typer.BadParameter("No cell lines: pass --cell-lines or import a dataset first")
    ids = resolve_cell_lines(names) if cellosaurus else None
    ge = load_gene_effects(gene_effect, model, gene_list, names, ids)
    cov = depmap_coverage(names, gene_effect, model, ids)
    ge.to_csv(ref / "gene_effects.csv", index=False)
    cov.to_csv(ref / "depmap_coverage.csv", index=False)
    if ids is not None:
        ids.to_csv(ref / "cell_line_identity.csv", index=False)
    prov = {"release": release, "imported_at": datetime.now(UTC).isoformat(),
            "files": {gene_effect.name: sha256_file(gene_effect), model.name: sha256_file(model)},
            "genes_requested": gene_list, "genes_found": sorted(set(ge["gene"])),
            "cell_lines": len(names), "coverage": cov["status"].value_counts().to_dict(),
            "cellosaurus": None if ids is None else ids["status"].value_counts().to_dict()}
    (ref / "gene_effects_provenance.json").write_text(_json.dumps(prov, indent=2))
    typer.echo(f"{release}: {len(ge)} gene-effect values for {len(prov['genes_found'])} of "
               f"{len(gene_list)} genes; coverage {prov['coverage']}. "
               f"Written to {ref}/gene_effects.csv (see depmap_coverage.csv).")
    if ids is not None and ids["problematic"].any():
        typer.echo("Cellosaurus flags problematic lines: "
                   + ", ".join(ids.loc[ids["problematic"], "name"]))


# ------------------------------------------------------------------ database
def _db_label(url: str) -> str:
    from sqlalchemy.engine import make_url
    return make_url(url).render_as_string(hide_password=True)


@db_app.command("current")
def db_current() -> None:
    """Show the database's schema revision and the latest one this version provides."""
    from combotrans.config import database_url
    from combotrans.database.connection import get_engine
    from combotrans.database.migrate import current_revision, head_revision
    url = database_url()
    cur = current_revision(get_engine(url))
    head = head_revision()
    state = "up to date" if cur == head else "needs `combotrans db upgrade`"
    typer.echo(f"{_db_label(url)}: revision {cur or 'none'} (latest {head}) - {state}")


@db_app.command("upgrade")
def db_upgrade(revision: str = typer.Argument("head", help="Target revision.")) -> None:
    """Create or migrate the schema (stamps pre-migration 1.0 databases first)."""
    from combotrans.config import database_url
    from combotrans.database.connection import get_engine
    from combotrans.database.migrate import current_revision, upgrade
    url = database_url()
    engine = get_engine(url)
    before = current_revision(engine)
    upgrade(engine, revision)
    typer.echo(f"{_db_label(url)}: {before or 'none'} -> {current_revision(engine)}")


@db_app.command("history")
def db_history() -> None:
    """List the schema revisions, oldest first."""
    from combotrans.database.migrate import history
    for rev, doc in history():
        typer.echo(f"{rev}  {doc}")


@app.command("combinations")
def combinations(demo: bool = DemoOpt) -> None:
    """List combinations (pair × cancer cell line × schedule) available for analysis."""
    ws = _ws(demo)
    typer.echo(ws.combinations().to_string(index=False))


if __name__ == "__main__":  # pragma: no cover
    app()
