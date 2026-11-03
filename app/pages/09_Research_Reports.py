import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import streamlit as st  # noqa: E402

from app.components.layout import no_data, page  # noqa: E402
from app.utils.state import analysis, select_combination, workspace  # noqa: E402
from combotrans.reporting.report_generator import generate_report  # noqa: E402

page("Research Reports", kicker="PDF · CSV · JSON with full provenance")
ws = workspace()
if ws is None:
    no_data()
a, b, cl = select_combination(ws)
fmts = st.multiselect("Formats", ["pdf", "csv", "json"], default=["pdf", "csv", "json"])
st.caption("Each report includes software and rule-set versions, analysis date, dataset "
           "manifests, drug identifiers, cancer model, methods, parameters, results, "
           "uncertainty, evidence references, limitations and the input fingerprint.")
if st.button("Generate report", type="primary", disabled=not fmts):
    r = analysis(a, b, cl, st.session_state.get("nboot", 100))
    out = generate_report(r, tuple(fmts))
    st.session_state["last_report"] = out
out = st.session_state.get("last_report")
if out:
    st.success(f"Report {out['report_id']} generated.")
    mime = {"pdf": "application/pdf", "csv": "application/zip", "json": "application/json"}
    cols = st.columns(len(out["paths"]))
    for col, (fmt, p) in zip(cols, out["paths"].items(), strict=True):
        col.download_button(f"Download {fmt.upper()}", Path(p).read_bytes(),
                            file_name=Path(p).name, mime=mime[fmt])
