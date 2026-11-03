import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.layout import no_data, page  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402

page("Biological Context", kicker="Interpretive context — not mechanistic proof")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
bio = analysis(a, b, cl, st.session_state.get("nboot", 100)).biology
for c in bio.caveats:
    st.caption(f"• {c}")

st.subheader("Statements")
direct = [s["text"] for s in bio.statements if s["type"] == "direct"]
inferred = [s["text"] for s in bio.statements if s["type"] == "inferred"]
c1, c2 = st.columns(2)
with c1:
    st.markdown("**Direct evidence** (curated annotation or measured value)")
    for t in direct or ["None available."]:
        st.markdown(f"- {t}")
with c2:
    st.markdown("**Inferred associations** (interpretation only)")
    for t in inferred or ["None."]:
        st.markdown(f"- {t}")
for n in bio.notes:
    st.info(n)

st.subheader("Drug targets")
st.dataframe(pd.DataFrame(bio.targets), hide_index=True, width="stretch")
st.subheader(f"Gene dependency in {cl}")
if bio.dependencies:
    st.dataframe(pd.DataFrame(bio.dependencies), hide_index=True, width="stretch")
    st.caption("DepMap Chronos gene effect; < −0.5 is commonly called a dependency.")
else:
    st.caption("No dependency data loaded for these targets.")
st.subheader("Pathways")
if bio.pathways:
    st.markdown(f"Pathways — {a}: {bio.pathways['n_pathways_a']}, {b}: "
                f"{bio.pathways['n_pathways_b']}, shared: {len(bio.pathways['shared'])} "
                f"(Jaccard {bio.pathways['jaccard']:.2f}).")
    st.dataframe(pd.DataFrame(bio.pathways["shared"]), hide_index=True, width="stretch")
    st.caption(bio.pathways["interpretation"])
