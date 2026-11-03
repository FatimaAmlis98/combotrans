"""ComboTrans dashboard — home. Run: streamlit run app/Home.py"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from app.components.layout import category_label, no_data, page  # noqa: E402
from app.utils.state import current_source, workspace  # noqa: E402
from combotrans.config import load_config  # noqa: E402
from combotrans.ingestion.manifest import list_manifests  # noqa: E402

page("ComboTrans", kicker="Translational evidence for cancer drug combinations")
st.markdown(
    "**Research question.** Which preclinical cancer drug combinations have sufficient "
    "evidence of reproducible efficacy, clinically plausible drug exposure, cancer "
    "selectivity and experimental robustness to justify further translational "
    "investigation? Each combination is assessed on four separate evidence dimensions — "
    "no universal score is computed.")

ws = workspace()
if ws is None:
    no_data()
d = ws.data
combos = ws.combinations()
pairs = combos[["drug_a", "drug_b"]].drop_duplicates()
pk_drugs = {r.drug for r in ws.pk_records}
all_drugs = sorted({*d["drug_a"], *d["drug_b"]} - {""})
normal_lines = sorted(d.loc[d["model_type"] == "normal", "cell_line"].unique())

c = st.columns(6)
c[0].metric("Drug combinations", f"{len(pairs)}")
c[1].metric("Cancer models", f"{combos['cell_line'].nunique()}")
c[2].metric("Studies", f"{d['study_id'].nunique()}")
c[3].metric("Measurements", f"{len(d):,}")
c[4].metric("Drugs with PK records", f"{len(pk_drugs & set(all_drugs))} / {len(all_drugs)}")
c[5].metric("Normal-cell models", f"{len(normal_lines)}")

left, right = st.columns([3, 2])
with left:
    st.subheader("Datasets")
    if current_source() == "demo":
        st.dataframe(pd.DataFrame([{"dataset": ds, "records": int((d["dataset_id"] == ds).sum()),
                                    "synthetic": True} for ds in sorted(d["dataset_id"].unique())]),
                     hide_index=True, width="stretch")
    else:
        rows = [{"dataset": m.dataset_id, "provider": m.provider, "version": m.version,
                 "accessed": m.access_date, "imported": m.records_imported,
                 "rejected": m.records_rejected, "synthetic": m.is_synthetic}
                for m in list_manifests()]
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.subheader("Supported data sources")
    reg = load_config("datasets")["datasets"]
    st.dataframe(pd.DataFrame([{"source": v["name"], "access": v["access"],
                                "url": v.get("official_url", "")} for v in reg.values()]),
                 hide_index=True, width="stretch",
                 column_config={"url": st.column_config.LinkColumn("url")})
with right:
    st.subheader("Recent assessments")
    try:
        from combotrans.database.repositories import recent_analyses
        rec = recent_analyses(8)
    except Exception:  # noqa: BLE001 - database optional for browsing
        rec = []
    if rec:
        st.dataframe(pd.DataFrame([{"combination": f"{r['drug_a']} + {r['drug_b']}",
                                    "model": r["cell_line"],
                                    "category": category_label(r["summary"]),
                                    "synthetic": r["is_synthetic"]} for r in rec]),
                     hide_index=True, width="stretch")
    else:
        st.caption("No assessments stored yet. Open *Translational Assessment* to run one.")
    st.subheader("Data quality status")
    st.caption("Run the full QC report on the *Data Quality* page.")
    dup = int(d.get("is_duplicate", pd.Series(False)).sum())
    st.markdown(f"- Exact duplicate records flagged: **{dup}**\n"
                f"- Records with unknown schedule: **{int((d['schedule'] == 'unknown').sum())}**\n"
                f"- Records without exposure duration: **{int(d['duration_h'].isna().sum())}**")
