import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.layout import no_data, page  # noqa: E402
from app.utils.state import workspace  # noqa: E402
from combotrans.quality.data_quality import run_quality  # noqa: E402

page("Data Quality", kicker="Experimental QC — runs before any efficacy analysis")
ws = workspace()
if ws is None:
    no_data()
ds = st.selectbox("Dataset", ["(all)"] + sorted(ws.data["dataset_id"].unique()))
df = ws.data if ds == "(all)" else ws.data[ws.data["dataset_id"] == ds]


@st.cache_data(show_spinner="Running quality control…")
def _qc(key: str, _df: pd.DataFrame):
    return run_quality(_df).model_dump(mode="json")


rep = _qc(f"{st.session_state.get('source')}:{ds}:{len(df)}", df)
c = st.columns(5)
c[0].metric("Records", f"{rep['n_records']:,}")
c[1].metric("Overall suitability", rep["overall_status"].replace("_", " "))
sev = pd.Series([w["severity"] for w in rep["warnings"]]).value_counts()
c[2].metric("Critical", int(sev.get("critical", 0)))
c[3].metric("Warnings", int(sev.get("warning", 0)))
c[4].metric("Dose matrices", len(rep["matrices"]))

st.subheader("Findings")
st.caption("Each finding states what was detected, why it matters, which analyses are "
           "affected and how it could be corrected.")
for w in sorted(rep["warnings"], key=lambda w: ["critical", "warning", "info"].index(w["severity"])):
    with st.expander(f"{w['severity'].upper()} · {w['code']} — {w['detected']}"):
        st.markdown(f"**Why it matters.** {w['why_it_matters']}\n\n"
                    f"**Affected analyses.** {', '.join(w['affected_analyses'])}\n\n"
                    f"**Correction.** {w['correction']}")
        if w.get("details"):
            st.json(w["details"], expanded=False)

t1, t2, t3, t4, t5 = st.tabs(["Missingness", "Dose matrices", "Replicates", "Controls",
                              "Duplicates & batch"])
with t1:
    st.dataframe(pd.DataFrame(rep["missingness"]), hide_index=True, width="stretch")
with t2:
    rows = []
    for m in rep["matrices"]:
        suit = {s["analysis"]: s["status"] for s in m["suitability"]}
        rows.append({"block": m["block"], "design": m["design"],
                     "grid": f"{m['n_conc_a']}×{m['n_conc_b']}",
                     "completeness": round(m["grid_completeness"], 2),
                     "mono A/B points": f"{m['mono_a_points']}/{m['mono_b_points']}",
                     "bio replicates": m["n_bio_replicates"], **suit})
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.caption("A sparse matrix is not declared unusable: each analysis is marked supported, "
               "limited or not supported with reasons (hover a block's warnings above).")
with t3:
    r = rep["replicate_summary"]
    st.json({k: v for k, v in r.items() if k != "replicate_correlations"})
    if r.get("replicate_correlations"):
        st.dataframe(pd.DataFrame(r["replicate_correlations"]), hide_index=True,
                     width="stretch")
with t4:
    st.json(rep["control_summary"])
with t5:
    st.json({"duplicates": rep["duplicate_summary"], "batch": rep["batch_summary"]})
