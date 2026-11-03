import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import tempfile  # noqa: E402

import streamlit as st  # noqa: E402

from app.components.layout import no_data, page  # noqa: E402
from app.utils.state import reload_data, workspace  # noqa: E402
from combotrans.core.enums import ResponseType  # noqa: E402
from combotrans.ingestion.generic_upload import import_file  # noqa: E402

page("Data Explorer", kicker="Browse harmonised measurements and provenance")

with st.expander("Upload an experimental dataset (CSV / TSV / XLSX)"):
    st.markdown("Use the ComboTrans input template (see `docs/data_dictionary.md`): "
                "`cell_line, drug_a, drug_b, conc_a, conc_b, conc_unit, response, "
                "response_type, schedule, duration_h, assay, bio_replicate, ...`. "
                "Raw files are stored unchanged; rejected rows are reported with reasons.")
    up = st.file_uploader("File", type=["csv", "tsv", "txt", "xlsx"])
    ds_id = st.text_input("Dataset id", max_chars=64)
    rt = st.selectbox("Response type (if not a column)", ["(in file)"] +
                      [r.value for r in ResponseType])
    if st.button("Import", disabled=not (up and ds_id)):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / Path(up.name).name
            p.write_bytes(up.getvalue())
            try:
                res = import_file(p, ds_id, default_response_type=None if rt == "(in file)"
                                  else rt)
            except Exception as exc:  # noqa: BLE001 - shown to the user
                st.error(f"Import failed: {exc}")
            else:
                h = res.harmonization
                st.success(f"{h.n_imported} records imported, {h.n_rejected} rejected.")
                if h.n_rejected:
                    st.dataframe(h.rejected.head(50), width="stretch")
                reload_data()

ws = workspace()
if ws is None:
    no_data()
d = ws.data
f1, f2, f3, f4 = st.columns(4)
drug = f1.text_input("Search drug")
cancer = f2.multiselect("Cancer type / tissue", sorted(d["tissue"].astype(str).unique()))
lines = f3.multiselect("Cell line", sorted(d["cell_line"].unique()))
studies = f4.multiselect("Study", sorted(d["study_id"].unique()))
sub = d
if drug:
    sub = sub[sub["drug_a"].str.contains(drug, case=False, regex=False) |
              sub["drug_b"].str.contains(drug, case=False, regex=False)]
if cancer:
    sub = sub[sub["tissue"].isin(cancer)]
if lines:
    sub = sub[sub["cell_line"].isin(lines)]
if studies:
    sub = sub[sub["study_id"].isin(studies)]

st.subheader("Combinations")
combos = ws.combinations()
if drug:
    combos = combos[combos["drug_a"].str.contains(drug, case=False, regex=False) |
                    combos["drug_b"].str.contains(drug, case=False, regex=False)]
if lines:
    combos = combos[combos["cell_line"].isin(lines)]
st.dataframe(combos, hide_index=True, width="stretch")

st.subheader(f"Measurements ({len(sub):,} records)")
cols = ["measurement_id", "dataset_id", "study_id", "experiment_id", "cell_line", "model_type",
        "drug_a", "drug_b", "conc_a_um", "conc_b_um", "conc_a_original", "conc_b_original",
        "inhibition", "response_original", "response_type", "schedule", "duration_h", "assay",
        "bio_replicate", "plate", "batch", "control_type", "publication", "parent_dataset",
        "is_synthetic"]
st.dataframe(sub[[c for c in cols if c in sub]].head(5000), hide_index=True,
             width="stretch")
if len(sub) > 5000:
    st.caption("Showing the first 5,000 rows; refine the filters to narrow down.")

st.subheader("Experimental conditions and provenance")
exp = (sub[sub["control_type"] == "none"].groupby("experiment_id")
       .agg(dataset=("dataset_id", "first"), study=("study_id", "first"),
            publication=("publication", "first"), parent_dataset=("parent_dataset", "first"),
            cell_line=("cell_line", "first"), schedule=("schedule", "first"),
            duration_h=("duration_h", "first"), assay=("assay", "first"),
            n=("inhibition", "size")).reset_index())
st.dataframe(exp, hide_index=True, width="stretch")
