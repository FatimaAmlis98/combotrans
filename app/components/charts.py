"""Plotly figures built from engine outputs (no calculations beyond plotting fitted models)."""

from __future__ import annotations

import numpy as np
import plotly.graph_objects as go

from app.components.theme import AXIS, DIVERGING, GRID, INK_2, MUTED, SEQUENTIAL, SERIES, SURFACE
from combotrans.efficacy.dose_response import hill4


def _base(fig: go.Figure, title: str = "", height: int = 340) -> go.Figure:
    fig.update_layout(
        title=dict(text=title, font=dict(size=14, color="#0b0b0b"), x=0, xanchor="left",
                   y=0.98, yanchor="top", yref="container"),
        height=height + 40,
        margin=dict(l=56, r=16, t=44 if title else 16, b=96),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor=SURFACE,
        font=dict(family="Inter, system-ui, sans-serif", size=12, color=INK_2),
        legend=dict(orientation="h", y=-0.22, yanchor="top", x=0, font=dict(size=11)),
        hoverlabel=dict(bgcolor="white", font_size=12),
    )
    fig.update_xaxes(gridcolor=GRID, linecolor=AXIS, zeroline=False, ticks="outside",
                     tickcolor=AXIS)
    fig.update_yaxes(gridcolor=GRID, linecolor=AXIS, zeroline=False, ticks="outside",
                     tickcolor=AXIS, automargin=True)
    return fig


def _labels(c: np.ndarray) -> list[str]:
    return [f"{v:.3g}" for v in c]


def dose_response(conc: np.ndarray, resp: np.ndarray, fit: dict | None, name: str,
                  color_slot: int = 0, title: str = "", fig: go.Figure | None = None
                  ) -> go.Figure:
    fig = fig or go.Figure()
    color = SERIES[color_slot]
    m = (conc > 0) & np.isfinite(resp)
    fig.add_trace(go.Scatter(x=conc[m], y=resp[m], mode="markers", name=f"{name} (observed)",
                             marker=dict(size=9, color=color, line=dict(color="white", width=2)),
                             hovertemplate=f"{name}<br>%{{x:.3g}} µM<br>inhibition %{{y:.2f}}"
                                           "<extra></extra>"))
    if fit:
        xs = np.logspace(np.log10(conc[m].min()), np.log10(conc[m].max()), 120)
        ys = hill4(xs, fit["bottom"], fit["top"], fit["ec50"], fit["hill"])
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", name=f"{name} 4PL fit "
                                 f"(R²={fit['r2']:.2f})", line=dict(color=color, width=2),
                                 hoverinfo="skip"))
    fig.update_xaxes(type="log", title="Concentration (µM)")
    fig.update_yaxes(title="Fractional inhibition", range=[-0.1, 1.15])
    return _base(fig, title)


def heatmap(mat, conc_a, conc_b, drug_a, drug_b, title: str, diverging: bool,
            value_label: str, zmax: float | None = None) -> go.Figure:
    z = np.array(mat, dtype=float)
    if diverging:
        lim = zmax or max(10.0, float(np.nanmax(np.abs(z[1:, 1:]))) if np.isfinite(
            z[1:, 1:]).any() else 10.0)
        kw = dict(colorscale=DIVERGING, zmin=-lim, zmax=lim, zmid=0)
    else:
        kw = dict(colorscale=SEQUENTIAL, zmin=0, zmax=1)
    text = np.where(np.isfinite(z), np.vectorize(lambda v: f"{v:.2g}")(np.nan_to_num(z)), "—")
    fig = go.Figure(go.Heatmap(
        z=z, x=_labels(np.asarray(conc_b)), y=_labels(np.asarray(conc_a)), xgap=2, ygap=2,
        text=text, texttemplate="%{text}", textfont=dict(size=10),
        colorbar=dict(title=dict(text=value_label, side="right"), thickness=10, outlinewidth=0),
        hovertemplate=f"{drug_a} %{{y}} µM<br>{drug_b} %{{x}} µM<br>{value_label}: %{{z:.2f}}"
                      "<extra></extra>", **kw))
    fig.update_xaxes(title=f"{drug_b} (µM)", type="category", showgrid=False)
    fig.update_yaxes(title=f"{drug_a} (µM)", type="category", showgrid=False)
    return _base(fig, title, height=360)


def exposure_comparison(rows: list[dict], title: str) -> go.Figure:
    """Horizontal dot plot: experimental effective concentration vs human Cmax (log)."""
    fig = go.Figure()
    drugs = [r["drug"] for r in rows]
    for key, name, slot, symbol in (("effective_um", "Effective concentration (in vitro)", 0,
                                     "circle"),
                                    ("cmax_total_um", "Human Cmax, total", 1, "diamond"),
                                    ("cmax_unbound_um", "Human Cmax, unbound", 2, "square")):
        xs = [r.get(key) for r in rows]
        fig.add_trace(go.Scatter(
            x=[x if x is not None else np.nan for x in xs], y=drugs, mode="markers", name=name,
            marker=dict(size=12, color=SERIES[slot], symbol=symbol,
                        line=dict(color="white", width=2)),
            hovertemplate="%{y}<br>" + name + ": %{x:.3g} µM<extra></extra>"))
    fig.update_xaxes(type="log", title="Concentration (µM, log scale)")
    fig.update_yaxes(title="", autorange="reversed")
    return _base(fig, title, height=120 + 70 * len(rows))


def forest(rows: list[dict], pooled: dict | None, title: str) -> go.Figure:
    """Study-level Bliss effects with 95% CIs and pooled estimate."""
    fig = go.Figure()
    labels = [r["label"] for r in rows]
    eff = [r["effect"] for r in rows]
    lo = [r["effect"] - r["ci"][0] if r.get("ci") else 0 for r in rows]
    hi = [r["ci"][1] - r["effect"] if r.get("ci") else 0 for r in rows]
    fig.add_trace(go.Scatter(x=eff, y=labels, mode="markers", name="Independent unit",
                             marker=dict(size=10, color=SERIES[0], symbol="square"),
                             error_x=dict(type="data", symmetric=False, array=hi, arrayminus=lo,
                                          color=SERIES[0], thickness=2, width=0),
                             hovertemplate="%{y}<br>Bliss %{x:.1f}<extra></extra>"))
    if pooled:
        fig.add_trace(go.Scatter(
            x=[pooled["mu_random"]], y=[f"Pooled ({pooled['ci_method']})"], mode="markers",
            name="Random-effects pooled", marker=dict(size=14, color=SERIES[1], symbol="diamond"),
            error_x=dict(type="data", symmetric=False,
                         array=[pooled["ci_high"] - pooled["mu_random"]],
                         arrayminus=[pooled["mu_random"] - pooled["ci_low"]],
                         color=SERIES[1], thickness=2, width=0),
            hovertemplate="Pooled %{x:.1f}<extra></extra>"))
    fig.add_vline(x=0, line=dict(color=MUTED, width=1, dash="dot"))
    fig.update_xaxes(title="Mean Bliss synergy (percentage points)")
    fig.update_yaxes(autorange="reversed")
    return _base(fig, title, height=140 + 48 * (len(rows) + bool(pooled)))
