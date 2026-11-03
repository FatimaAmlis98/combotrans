"""PDF research report (ReportLab)."""

from __future__ import annotations

from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    KeepTogether,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from combotrans.core.models import SYNTHETIC_LABEL


def _p(text: object, style) -> Paragraph:
    return Paragraph(escape(str(text)), style)


def _fmt(v, nd=2) -> str:
    if v is None:
        return "—"
    if isinstance(v, float):
        return f"{v:.{nd}g}" if abs(v) < 1e-2 or abs(v) >= 1e4 else f"{v:.{nd}f}"
    return str(v)


def write_pdf(bundle: dict, path: str | Path, meta: dict) -> Path:
    styles = getSampleStyleSheet()
    body = ParagraphStyle("body", parent=styles["BodyText"], fontSize=8.5, leading=11)
    small = ParagraphStyle("small", parent=body, fontSize=7.5, leading=9.5,
                           textColor=colors.HexColor("#444444"))
    h1 = ParagraphStyle("h1", parent=styles["Heading1"], fontSize=15, spaceAfter=4)
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=11, spaceBefore=8,
                        spaceAfter=3)
    banner = ParagraphStyle("banner", parent=body, textColor=colors.white,
                            backColor=colors.HexColor("#9a3412"), borderPadding=4,
                            fontSize=9, leading=12)
    a = bundle["assessment"]
    eff = bundle["efficacy"]
    story: list = []
    story.append(_p(f"ComboTrans research report — {a['drug_a']} + {a['drug_b']}", h1))
    if a["contains_synthetic_data"]:
        story += [_p(SYNTHETIC_LABEL, banner), Spacer(1, 4)]
    tbl = [["Report ID", meta["report_id"]], ["Combination ID", a["combination_id"]],
           ["Cancer model", f"{a['cell_line']} (schedule {eff['schedule']}, "
                            f"{_fmt(eff['duration_h'])} h, assay {eff['assay'] or '—'})"],
           ["Analysis date", a["analysis_timestamp"]],
           ["Software / rule set", f"ComboTrans {a['software_version']} / rules "
                                   f"{a['rule_set_version']}"],
           ["Datasets", ", ".join(meta.get("datasets", [])) or "—"],
           ["Input fingerprint", eff["provenance"].get("input_fingerprint") or "—"]]
    story.append(_table(tbl, body, [38 * mm, 132 * mm]))

    story.append(_p("Translational assessment", h2))
    story.append(_p(f"Category: {a['category'].replace('_', ' ')}", body))
    for r in a["category_rationale"]:
        story.append(_p(f"• {r}", body))
    rows = [["Dimension", "Status", "Direction", "Completeness", "Quality"]]
    for k, d in a["dimensions"].items():
        rows.append([k, d["status"].replace("_", " "), d["direction"].replace("_", " "),
                     f"{d['completeness']:.0%}", d["study_quality"]])
    story.append(_table(rows, small, [28 * mm, 40 * mm, 28 * mm, 22 * mm, 52 * mm], header=True))
    story.append(_p(a["interpretation"], small))

    story.append(_p("Methods and parameters", h2))
    story.append(_p(
        "Monotherapies fitted with a 4-parameter log-logistic model (bottom fixed at 0). "
        "Synergy references: Bliss independence, HSA, Loewe additivity (Brent root finding on "
        "inverted monotherapy fits; undefined above the lower Emax) and ZIP (Yadav et al. 2015 "
        "directional fits). Scores are 100 × (observed − expected) inhibition in percentage "
        "points, averaged over combination cells; metrics are not averaged together. "
        "Uncertainty: percentile bootstrap over biological replicates. Exposure: experimental "
        "effective concentrations vs human Cmax (unbound preferred). Selectivity: mean "
        "cancer−normal inhibition difference over cancer-effective shared cells. "
        "Reproducibility: Bliss study effects, DerSimonian–Laird τ² with HKSJ CI. Full "
        "definitions: docs/statistical_methods.md.", body))
    params = eff["provenance"]["parameters"]
    story.append(_p(f"Parameters: efficacy thresholds {params.get('efficacy')}; bootstrap "
                    f"{params.get('bootstrap')}", small))

    story.append(_p("Efficacy and synergy", h2))
    rows = [["Metric", "Mean", "95% CI", "Max", "Cells", "Note"]]
    for k, s in eff["synergy_summary"].items():
        b = s.get("bootstrap") or {}
        ci = f"{_fmt(b.get('ci_low'))} to {_fmt(b.get('ci_high'))}" if b.get("estimable") \
            else "not estimable"
        rows.append([k.upper(), _fmt(s.get("mean")), ci, _fmt(s.get("max")),
                     str(s.get("n_cells_scored", "—")),
                     "" if s.get("available") else str(s.get("reason", ""))[:80]])
    story.append(_table(rows, small, [16 * mm, 18 * mm, 32 * mm, 16 * mm, 14 * mm, 74 * mm],
                        header=True))
    es = eff["efficacy_summary"]
    story.append(_p(f"Absolute efficacy: max combination inhibition "
                    f"{_fmt(es['max_combination_inhibition'])}, mean "
                    f"{_fmt(es['mean_combination_inhibition'])}, best monotherapy "
                    f"{_fmt(es['max_monotherapy_inhibition'])}. Status: "
                    f"{eff['status'].replace('_', ' ')}.", body))
    for e in a["dimensions"]["efficacy"]["conflicts"]:
        story.append(_p(f"Metric disagreement: {e}", small))

    for dim in ("exposure", "selectivity", "reproducibility"):
        d = a["dimensions"][dim]
        block = [_p(dim.capitalize(), h2)]
        block += [_p(f"• {r}", body) for r in d["rationale"]]
        if d["uncertainty"]:
            block.append(_p("Uncertainty: " + " | ".join(d["uncertainty"]), small))
        block.append(_p("Limitations: " + " | ".join(d["limitations"][:6]), small))
        story.append(KeepTogether(block))

    story.append(_p("Evidence gaps and recommended experiments", h2))
    if not a["gaps"]:
        story.append(_p("No evidence gaps detected by the current rules.", body))
    for i, g in enumerate(a["gaps"], 1):
        story.append(_p(f"{i}. [{g['category'].replace('_', ' ')}; importance {g['importance']}"
                        f"; could change conclusion: {'yes' if g['could_change_conclusion'] else 'no'}] "
                        f"{g['description']}", body))
        story.append(_p(f"Recommendation: {g['recommendation']}", small))

    story.append(_p("Evidence references", h2))
    lv = a["evidence_levels"]
    story.append(_p(f"Highest preclinical level: {lv.get('highest_preclinical_level')}; "
                    f"registered trials: {lv['clinical_registration']['n_registered_trials']} "
                    "(registration is not evidence of efficacy).", body))
    refs = set()
    for s in bundle["exposure"]["pk"].values():
        refs.update(s.get("sources", []))
    for e in bundle["reproducibility"]["experiments"]:
        if e.get("publication"):
            refs.add(f"{e['publication']} ({e['dataset_id']}/{e['study_id']})")
    for r in sorted(refs):
        story.append(_p(f"• {r}", small))
    story.append(_p("Disclaimer", h2))
    story.append(_p(a["disclaimer"], small))
    doc = SimpleDocTemplate(str(path), pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm,
                            topMargin=15 * mm, bottomMargin=15 * mm,
                            title=f"ComboTrans report {meta['report_id']}",
                            author="ComboTrans")
    doc.build(story)
    return Path(path)


def _table(rows, style, widths, header: bool = False) -> Table:
    data = [[Paragraph(escape(str(c)), style) for c in r] for r in rows]
    t = Table(data, colWidths=widths, hAlign="LEFT")
    st = [("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#c8c8c8")),
          ("VALIGN", (0, 0), (-1, -1), "TOP")]
    if header:
        st.append(("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eef2f5")))
    t.setStyle(TableStyle(st))
    return t
