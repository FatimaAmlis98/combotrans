import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.charts import dose_response, heatmap  # noqa: E402
from app.components.layout import no_data, page, status_badge  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.core.exceptions import InsufficientDataError  # noqa: E402
from combotrans.efficacy.matrix import build_dose_matrix  # noqa: E402
from combotrans.evidence.integration import SELECTIVITY_DIRECTION  # noqa: E402

page("Therapeutic Selectivity", kicker="Cancer vs non-malignant models")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
r = analysis(a, b, cl, st.session_state.get("nboot", 100))
s = r.selectivity
st.markdown(status_badge(SELECTIVITY_DIRECTION[s.status], s.status.value.replace("_", " ")),
            unsafe_allow_html=True)
for x in s.reasons:
    st.markdown(f"- {x}")
for x in s.missing_evidence:
    st.warning(x)

if s.normal_models:
    st.subheader("Non-malignant models with relevant data")
    st.dataframe(pd.DataFrame(s.normal_models), hide_index=True, width="stretch")

mc = r.efficacy.matrix
for comp in s.combination_comparisons:
    st.subheader(f"{cl} vs {comp['normal_cell_line']}")
    try:
        mn = build_dose_matrix(ws.data, a, b, comp["normal_cell_line"])
    except InsufficientDataError:
        continue
    c = st.columns(4)
    c[0].metric("Shared combination cells", comp["n_shared_cells"])
    c[1].metric("Cancer-effective shared cells", comp["n_cancer_effective_cells"])
    c[2].metric("Mean Δ inhibition (effective)",
                f"{comp['mean_delta_effective']:+.2f}"
                if comp["mean_delta_effective"] is not None else "—")
    ci = comp.get("mean_delta_effective_ci95")
    c[3].metric("95% CI", f"{ci[0]:+.2f} to {ci[1]:+.2f}" if ci else "not estimable")
    if comp.get("comparability_issues"):
        st.error("Not comparable: " + " ".join(comp["comparability_issues"]))
    h1, h2 = st.columns(2)
    h1.plotly_chart(heatmap(mc.mean, mc.conc_a, mc.conc_b, a, b, f"{cl} (cancer)", False,
                            "inhibition"), width="stretch", theme=None)
    h2.plotly_chart(heatmap(mn.mean, mn.conc_a, mn.conc_b, a, b,
                            f"{comp['normal_cell_line']} (normal)", False, "inhibition"),
                    width="stretch", theme=None)
    g1, g2 = st.columns(2)
    for col, conc_c, resp_c, conc_n, resp_n, drug in (
            (g1, mc.conc_a, mc.mono_a, mn.conc_a, mn.mono_a, a),
            (g2, mc.conc_b, mc.mono_b, mn.conc_b, mn.mono_b, b)):
        fig = dose_response(conc_c, resp_c, None, f"{drug} · {cl}", 0, f"{drug} alone")
        fig = dose_response(conc_n, resp_n, None, f"{drug} · {comp['normal_cell_line']}", 1,
                            f"{drug} alone", fig=fig)
        col.plotly_chart(fig, width="stretch", theme=None)

if s.monotherapy_si:
    st.subheader("Monotherapy selectivity index (context only)")
    st.caption("SI = IC50(normal) / IC50(cancer). Refused when assays, durations or fits are "
               "not comparable; bounds are shown when an IC50 is not reached. A monotherapy SI "
               "does not describe combination selectivity.")
    st.dataframe(pd.DataFrame([{k: (v if not isinstance(v, list) else "; ".join(map(str, v)))
                                for k, v in x.items()} for x in s.monotherapy_si]),
                 hide_index=True, width="stretch")
st.subheader("Limitations")
for x in s.limitations:
    st.markdown(f"- {x}")
