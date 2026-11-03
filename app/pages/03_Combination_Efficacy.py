import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.charts import dose_response, heatmap  # noqa: E402
from app.components.layout import no_data, page, status_badge  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.efficacy.comparison import METRIC_ASSUMPTIONS  # noqa: E402

page("Combination Efficacy", kicker="Absolute activity and synergy are reported separately")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
r = analysis(a, b, cl, st.session_state.get("nboot", 100))
eff = r.efficacy
d = eff.to_dict()
m = eff.matrix

direction = {"supported": "favourable", "not_supported": "unfavourable",
             "insufficient_evidence": "insufficient"}.get(d["status"], "context_dependent")
st.markdown(status_badge(direction, d["status"].replace("_", " ")) +
            f" &nbsp; <span class='ct-note'>{a} + {b} in {cl} · schedule {m.schedule} · "
            f"{m.duration_h or '—'} h · {m.assay or 'assay not reported'} · "
            f"{len(m.bio_units)} biological replicate(s)</span>", unsafe_allow_html=True)
for reason in d["status_reasons"]:
    st.markdown(f"- {reason}")

es = d["efficacy_summary"]
c = st.columns(4)
c[0].metric("Max combination inhibition", f"{es['max_combination_inhibition']:.2f}")
c[1].metric("Mean combination inhibition", f"{es['mean_combination_inhibition']:.2f}")
c[2].metric("Best single agent (max)", f"{es['max_monotherapy_inhibition']:.2f}"
            if es["max_monotherapy_inhibition"] is not None else "—")
c[3].metric("Benefit over best single agent",
            f"{es['benefit_over_best_monotherapy']:+.2f}"
            if es["benefit_over_best_monotherapy"] is not None else "—")
st.caption(es["interpretation"])

st.subheader("Monotherapy dose-response")
fits = d["monotherapy_fits"]
g1, g2 = st.columns(2)
g1.plotly_chart(dose_response(m.conc_a, m.mono_a, fits["a"], a, 0, f"{a} alone"),
                width="stretch", theme=None)
g2.plotly_chart(dose_response(m.conc_b, m.mono_b, fits["b"], b, 1, f"{b} alone"),
                width="stretch", theme=None)
for k, v in d["fit_errors"].items():
    st.warning(f"Monotherapy fit for {a if k == 'a' else b}: {v}")
ic = pd.DataFrame([{"drug": a, **{k: fits["a"][k] for k in ("ec50", "hill", "top", "r2",
                                                             "absolute_ic50",
                                                             "absolute_ic50_qualifier")}}
                   if fits["a"] else {"drug": a},
                   {"drug": b, **{k: fits["b"][k] for k in ("ec50", "hill", "top", "r2",
                                                             "absolute_ic50",
                                                             "absolute_ic50_qualifier")}}
                   if fits["b"] else {"drug": b}])
st.dataframe(ic, hide_index=True, width="stretch")

st.subheader("Combination response surface")
st.plotly_chart(heatmap(m.mean, m.conc_a, m.conc_b, a, b, "Mean fractional inhibition", False,
                        "inhibition"), width="stretch", theme=None)

st.subheader("Synergy by reference model")
rows = []
for k, s in d["synergy_summary"].items():
    bt = s.get("bootstrap") or {}
    rows.append({"model": k.upper(), "available": s.get("available"),
                 "mean (pp)": s.get("mean"), "95% CI": f"{bt['ci_low']:+.1f} to "
                 f"{bt['ci_high']:+.1f}" if bt.get("estimable") else "not estimable",
                 "max (pp)": s.get("max"), "cells scored": s.get("n_cells_scored"),
                 "note": s.get("reason", "") or "; ".join(bt.get("warnings", []))})
st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
st.caption("Scores are 100 × (observed − expected) inhibition in percentage points over "
           "combination cells. Metrics are never averaged into a single score.")
tabs = st.tabs([k.upper() for k in eff.synergy])
lim = max([10.0] + [float(np.nanmax(np.abs(v[1:, 1:]))) for v in eff.synergy.values()
                    if v is not None and np.isfinite(v[1:, 1:]).any()])
for tab, (k, mat) in zip(tabs, eff.synergy.items(), strict=True):
    with tab:
        st.caption(METRIC_ASSUMPTIONS[k])
        if mat is None:
            st.info(f"{k.upper()} not available: {d['synergy_summary'][k].get('reason')}")
        else:
            st.plotly_chart(heatmap(mat, m.conc_a, m.conc_b, a, b, f"{k.upper()} synergy",
                                    True, "pp", lim), width="stretch", theme=None)

st.subheader("Metric disagreement")
comp = d["metric_comparison"]
if comp.get("comparable"):
    c = st.columns(3)
    c[0].metric("Cells with opposite directions", f"{comp['n_conflicting_cells']} / "
                f"{comp['n_combination_cells']}")
    c[1].metric("Summary directions", ", ".join(f"{k}: {v}" for k, v in
                                                comp["summary_direction"].items()))
    for e in comp["explanation"]:
        st.markdown(f"- {e}")
    st.dataframe(pd.DataFrame([comp["spearman_correlations"]]), hide_index=True)
else:
    st.caption(comp.get("explanation"))
