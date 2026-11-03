"""Cached access to the scientific engine. The dashboard never re-implements calculations."""

from __future__ import annotations

import streamlit as st

from combotrans.workflow import CombinationAnalysis, Workspace, assess_combination


def current_source() -> str:
    return st.session_state.get("source", "demo")


@st.cache_resource(show_spinner="Loading data…")
def _load(source: str, token: int) -> Workspace:
    return Workspace.load_demo() if source == "demo" else Workspace.load()


def workspace(source: str | None = None) -> Workspace | None:
    ws = _load(source or current_source(), st.session_state.get("data_token", 0))
    return None if ws.data.empty else ws


def reload_data() -> None:
    st.session_state["data_token"] = st.session_state.get("data_token", 0) + 1


@st.cache_resource(show_spinner="Running analysis (QC, fits, synergy, bootstrap)…",
                   max_entries=64)
def _analysis(source: str, token: int, a: str, b: str, cell_line: str | None,
              n_resamples: int) -> CombinationAnalysis:
    ws = _load(source, token)
    return assess_combination(ws, a, b, cell_line, n_resamples=n_resamples or None,
                              bootstrap=n_resamples > 0)


def analysis(a: str, b: str, cell_line: str | None, n_resamples: int = 100
             ) -> CombinationAnalysis:
    return _analysis(current_source(), st.session_state.get("data_token", 0), a, b, cell_line,
                     n_resamples)


def select_combination(ws: Workspace, key: str = "combo", allow_cell_line: bool = True
                       ) -> tuple[str, str, str | None]:
    """Shared combination selector (remembers the choice across pages)."""
    combos = ws.combinations()
    pairs = sorted({f"{a} + {b}" for a, b in zip(combos["drug_a"], combos["drug_b"],
                                                  strict=True)})
    prev = st.session_state.get("pair")
    c1, c2, c3 = st.columns([2, 2, 1])
    pair = c1.selectbox("Drug combination", pairs,
                        index=pairs.index(prev) if prev in pairs else 0, key=f"{key}_pair")
    st.session_state["pair"] = pair
    a, b = (x.strip() for x in pair.split("+"))
    lines = sorted(combos[(combos["drug_a"] == a) & (combos["drug_b"] == b)]["cell_line"]
                   .unique())
    cl = None
    if allow_cell_line:
        prev_cl = st.session_state.get("cell_line")
        cl = c2.selectbox("Cancer model", lines,
                          index=lines.index(prev_cl) if prev_cl in lines else 0,
                          key=f"{key}_cl")
        st.session_state["cell_line"] = cl
    n = c3.selectbox("Bootstrap resamples", [0, 50, 100, 200, 500],
                     index=[0, 50, 100, 200, 500].index(st.session_state.get("nboot", 100)),
                     key=f"{key}_nb", help="0 disables bootstrap confidence intervals.")
    st.session_state["nboot"] = n
    return a, b, cl
