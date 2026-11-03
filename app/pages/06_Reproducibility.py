import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.charts import forest  # noqa: E402
from app.components.layout import no_data, page, status_badge  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.evidence.integration import reproducibility_direction  # noqa: E402

page("Reproducibility", kicker="Independent studies, heterogeneity and schedules")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
r = analysis(a, b, cl, st.session_state.get("nboot", 100))
rep = r.reproducibility
st.markdown(status_badge(reproducibility_direction(rep.status, rep.reproduced_direction,
                                                   r.efficacy.status),
                         rep.status.value.replace("_", " ")), unsafe_allow_html=True)
for x in rep.reasons:
    st.markdown(f"- {x}")
for x in rep.contradictions:
    st.error(f"Contradictory evidence: {x}")

units = pd.DataFrame(rep.units)
if not units.empty:
    for sched, g in units.groupby("schedule"):
        meta = rep.by_schedule.get(str(sched), {}).get("meta")
        rows = [{"label": f"{u['unit_id']} · {u['studies']} · {u['cell_lines']}",
                 "effect": u["effect"], "ci": u["ci"]} for u in g.to_dict("records")]
        st.plotly_chart(forest(rows, meta, f"Schedule: {sched}"), width="stretch", theme=None)
        if meta:
            c = st.columns(4)
            c[0].metric("Pooled Bliss (pp)", f"{meta['mu_random']:+.1f}")
            c[1].metric(f"{meta['ci_method']} 95% CI", f"{meta['ci_low']:+.1f} to "
                        f"{meta['ci_high']:+.1f}")
            c[2].metric("I²", f"{meta['i2']:.0%}")
            c[3].metric("τ²", f"{meta['tau2']:.2f}")
    st.caption("Different treatment schedules are analysed separately and never pooled.")

st.subheader("Experiments")
ex = pd.DataFrame(rep.experiments)
if not ex.empty:
    st.dataframe(ex[["experiment_id", "unit_id", "dataset_id", "study_id", "publication",
                     "parent_dataset", "cell_line", "schedule", "duration_h", "assay", "effect",
                     "se", "direction", "n_bio"]], hide_index=True, width="stretch")
st.subheader("Evidence independence")
st.caption("Links mean the experiments are NOT independent (same study, derived dataset, "
           "identical measurements or same publication).")
if rep.independence_edges:
    st.dataframe(pd.DataFrame([{**e, "reasons": ", ".join(e["reasons"])}
                               for e in rep.independence_edges]), hide_index=True,
                 width="stretch")
else:
    st.caption("No dependence links between experiments.")
st.subheader("Study matching")
if rep.matches:
    st.dataframe(pd.DataFrame(rep.matches), hide_index=True, width="stretch")
if rep.sensitivity:
    st.subheader("Sensitivity analyses")
    st.json(rep.sensitivity, expanded=False)
if rep.related_context:
    st.subheader("Related context only (shares one drug)")
    st.dataframe(pd.DataFrame(rep.related_context), hide_index=True, width="stretch")
