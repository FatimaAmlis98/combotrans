"""Page scaffolding shared by all dashboard pages."""

from __future__ import annotations

import html

import streamlit as st

from app.components.theme import CATEGORY_LABEL, CSS, STATUS, STATUS_LABEL
from app.utils.state import current_source, workspace
from combotrans import DISCLAIMER
from combotrans.core.models import SYNTHETIC_LABEL


def page(title: str, kicker: str = "ComboTrans") -> None:
    st.set_page_config(page_title=f"{title} · ComboTrans", layout="wide",
                       initial_sidebar_state="expanded")
    st.markdown(CSS, unsafe_allow_html=True)
    sidebar()
    st.title(title)
    st.markdown(f'<div class="ct-kicker">{html.escape(kicker)}</div>', unsafe_allow_html=True)
    ws = workspace(current_source())
    if ws is not None and ws.is_synthetic:
        synthetic_banner()


def synthetic_banner() -> None:
    st.markdown(f'<div class="ct-banner"><b>{SYNTHETIC_LABEL}.</b> Drug, cell-line, PK and '
                "citation values are fictitious and exist only to demonstrate the workflow."
                "</div>", unsafe_allow_html=True)


def sidebar() -> None:
    with st.sidebar:
        st.markdown("**Data source**")
        options = {"demo": "Synthetic demonstration data", "processed": "Imported research data"}
        cur = st.session_state.get("source", "demo")
        choice = st.radio("Data source", list(options), format_func=options.get,
                          index=list(options).index(cur), label_visibility="collapsed")
        st.session_state["source"] = choice
        st.caption(DISCLAIMER)


def status_badge(direction: str, text: str | None = None) -> str:
    color = STATUS.get(direction, "#898781")
    label = html.escape(text or STATUS_LABEL.get(direction, direction))
    return (f'<span class="ct-badge"><span class="ct-dot" style="background:{color}"></span>'
            f"{label}</span>")


def category_label(cat: str) -> str:
    return CATEGORY_LABEL.get(cat, cat.replace("_", " "))


def card(title: str, value: str, extra: str = "") -> str:
    return (f'<div class="ct-card"><h4>{html.escape(title)}</h4><div class="v">{value}</div>'
            f'<div class="ct-note">{extra}</div></div>')


def no_data() -> None:
    st.info("No data available for this source. Import a dataset (Data Explorer → upload, "
            "or `combotrans data import`) or switch to the synthetic demonstration data.")
    st.stop()
