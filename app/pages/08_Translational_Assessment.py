import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import html  # noqa: E402

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.layout import card, category_label, no_data, page, status_badge  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.database.repositories import save_analysis  # noqa: E402

page("Translational Assessment", kicker="Four evidence dimensions · explicit rules · no universal score")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
r = analysis(a, b, cl, st.session_state.get("nboot", 100))
A = r.assessment

st.subheader(category_label(A.category.value))
for x in A.category_rationale:
    st.markdown(f"**Why:** {html.escape(x)}")
st.caption(f"Rule set {A.rule_set_version} · evidence completeness {A.evidence_completeness:.0%} "
           "(completeness measures how much expected evidence exists, not its quality).")

cols = st.columns(4)
for col, (k, d) in zip(cols, A.dimensions.items(), strict=True):
    col.markdown(card(k.capitalize(), status_badge(d.direction, d.status.replace("_", " ")),
                      f"Completeness {d.completeness:.0%}<br>{html.escape(d.study_quality)}"),
                 unsafe_allow_html=True)

st.subheader("Dimension details")
for k, d in A.dimensions.items():
    with st.expander(f"{k.capitalize()} — {d.status.replace('_', ' ')}"):
        st.markdown("**Rationale**\n" + "\n".join(f"- {x}" for x in d.rationale))
        if d.uncertainty:
            st.markdown("**Uncertainty**\n" + "\n".join(f"- {x}" for x in d.uncertainty))
        if d.conflicts:
            st.markdown("**Conflicting findings**\n" + "\n".join(f"- {x}" for x in d.conflicts))
        st.markdown("**Completeness checklist**")
        st.dataframe(pd.DataFrame([d.completeness_items]), hide_index=True)
        st.markdown("**Supporting records**: " + (", ".join(d.supporting_records) or "none"))
        st.markdown("**Limitations**\n" + "\n".join(f"- {x}" for x in d.limitations[:10]))

st.subheader("Evidence gaps and recommended experiments")
st.caption("Ranked by: could resolving it change the conclusion → scientific importance → "
           "effect on the current assessment → feasibility.")
if not A.gaps:
    st.success("No evidence gaps detected under the current rules.")
for i, g in enumerate(A.gaps, 1):
    with st.container(border=True):
        st.markdown(f"**{i}. {g.category.value.replace('_', ' ').capitalize()}** "
                    f"({g.dimension}) — importance {g.importance}/3, feasibility "
                    f"{g.feasibility}/3, could change conclusion: "
                    f"{'yes' if g.could_change_conclusion else 'no'}")
        st.markdown(g.description)
        st.markdown(f"→ *{g.recommendation}*")

st.subheader("Evidence hierarchy")
lv = A.evidence_levels
c = st.columns(3)
c[0].metric("Highest preclinical level", (lv["highest_preclinical_level"] or "—").replace("_", " "))
c[1].metric("Registered trials", lv["clinical_registration"]["n_registered_trials"])
c[2].metric("Clinical outcome level", (lv["highest_clinical_outcome_level"] or "none").replace("_", " "))
st.caption(lv["clinical_registration"]["note"] + " Computational predictions are listed but "
           "never counted as experimental validation.")
if lv["items"]:
    st.dataframe(pd.DataFrame(lv["items"]), hide_index=True, width="stretch")

st.subheader("Overall research interpretation")
st.markdown(A.interpretation)
st.caption(A.disclaimer)

with st.expander("Evidence provenance graph (node-link JSON)"):
    st.json(r.graph, expanded=False)
if st.button("Save assessment to database"):
    save_analysis("translational", A.combination_id, a, b, A.cell_line,
                  A.model_dump(mode="json"), A.category.value, A.contains_synthetic_data)
    st.success("Saved.")
