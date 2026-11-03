import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.charts import exposure_comparison  # noqa: E402
from app.components.layout import no_data, page, status_badge  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.evidence.integration import EXPOSURE_DIRECTION  # noqa: E402

page("Exposure Compatibility",
     kicker="Experimental effective concentrations vs human pharmacokinetics (not a dose calculator)")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
r = analysis(a, b, cl, st.session_state.get("nboot", 100))
ex = r.exposure
st.markdown(status_badge(EXPOSURE_DIRECTION[ex.status], ex.status.value.replace("_", " ")),
            unsafe_allow_html=True)
for x in ex.reasons:
    st.markdown(f"- {x}")

comp = ex.comparison or {}
best = comp.get("best_cell") or {}
rows = []
for drug, key in ((a, "conc_a_um"), (b, "conc_b_um")):
    pk = ex.pk[drug]
    rows.append({"drug": drug, "effective_um": best.get(key), "cmax_total_um": pk["cmax_total_um"],
                 "cmax_unbound_um": pk["cmax_unbound_um"]})
if any(r_["cmax_total_um"] or r_["cmax_unbound_um"] for r_ in rows) and best:
    st.plotly_chart(exposure_comparison(rows, "Most favourable effective cell vs human Cmax"),
                    width="stretch", theme=None)
st.caption("Total and unbound concentrations are shown separately. Unbound ≤ total, so an "
           "effective concentration far above total Cmax implies incompatibility, but one "
           "below total Cmax does not establish compatibility.")

st.subheader("Human PK evidence")
for drug in (a, b):
    pk = ex.pk[drug]
    with st.container(border=True):
        st.markdown(f"**{drug}**")
        if not pk["n_records"]:
            st.warning(f"No human PK records for {drug}. Missing PK is reported as "
                       "insufficient evidence, never as compatible.")
            continue
        c = st.columns(6)
        c[0].metric("Cmax total (µM)", f"{pk['cmax_total_um']:.3g}" if pk["cmax_total_um"] else "—")
        c[1].metric("Cmax unbound (µM)",
                    f"{pk['cmax_unbound_um']:.3g}" if pk["cmax_unbound_um"] else "—")
        c[2].metric("fu", f"{pk['fu']:.2g}" if pk["fu"] else "—")
        c[3].metric("AUC total (µM·h)",
                    f"{pk['auc_total_um_h']:.3g}" if pk["auc_total_um_h"] else "—")
        c[4].metric("t½ (h)", f"{pk['half_life_h']:.3g}" if pk["half_life_h"] else "—")
        c[5].metric("Dosing interval (h)",
                    f"{pk['dosing_interval_h']:.3g}" if pk["dosing_interval_h"] else "—")
        st.caption(f"Unbound basis: {pk['cmax_unbound_method'] or 'not available'}. Regimen: "
                   f"{pk['regimen'] or '—'}; route {pk['route'] or '—'}; population "
                   f"{pk['population'] or '—'}.")
        st.dataframe(pd.DataFrame(pk["records"]), hide_index=True, width="stretch")

if ex.duration:
    st.subheader("Exposure duration context")
    st.dataframe(pd.DataFrame([{"drug": k, **{kk: vv for kk, vv in v.items()
                                              if not isinstance(vv, list)}}
                               for k, v in ex.duration.items()]), hide_index=True,
                 width="stretch")
    for k, v in ex.duration.items():
        for note in v.get("assumptions", []) + v.get("limitations", []):
            st.caption(f"{k}: {note}")

if comp.get("cells"):
    st.subheader("All effective combination cells")
    st.dataframe(pd.DataFrame(comp["cells"]), hide_index=True, width="stretch")

st.subheader("Uncertainty, assumptions and limitations")
for x in ex.uncertainty + ex.assumptions + ex.limitations:
    st.markdown(f"- {x}")
