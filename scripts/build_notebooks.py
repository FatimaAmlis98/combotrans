"""Generate and execute the example notebooks (outputs are from the synthetic demo data or
the committed validation results)."""

from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

HEAD = ("> **SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL EVIDENCE** unless stated "
        "otherwise. Run from the `combo-trans` directory.")

NB = {
    "01_data_exploration": [
        ("md", "# 01 · Data exploration\n" + HEAD),
        ("code", "from combotrans.workflow import Workspace\nws = Workspace.load_demo()\n"
                 "print(ws.data.shape)\nws.combinations()"),
        ("code", "from combotrans.quality.data_quality import run_quality\n"
                 "rep = run_quality(ws.data)\nprint(rep.overall_status, rep.counts())\n"
                 "[(w.code, w.detected) for w in rep.warnings]"),
    ],
    "02_efficacy_analysis": [
        ("md", "# 02 · Efficacy and synergy\n" + HEAD),
        ("code", "from combotrans.workflow import Workspace\n"
                 "from combotrans.efficacy.engine import run_efficacy\n"
                 "ws = Workspace.load_demo()\n"
                 "r = run_efficacy(ws.data, 'DEMO-01', 'DEMO-02', 'DEMO-BRCA-1', n_resamples=100)\n"
                 "{k: (v.get('mean'), (v.get('bootstrap') or {}).get('ci_low'), "
                 "(v.get('bootstrap') or {}).get('ci_high')) for k, v in r.synergy_summary.items()}"),
        ("code", "r.status, r.status_reasons, r.comparison['summary_direction']"),
    ],
    "03_pk_analysis": [
        ("md", "# 03 · Exposure compatibility\n" + HEAD),
        ("code", "from combotrans.workflow import Workspace\n"
                 "from combotrans.efficacy.engine import run_efficacy\n"
                 "from combotrans.pharmacokinetics.compatibility import assess_exposure, pk_coverage\n"
                 "ws = Workspace.load_demo()\n"
                 "for pair in [('DEMO-01','DEMO-02'), ('DEMO-03','DEMO-04'), ('DEMO-11','DEMO-12')]:\n"
                 "    eff = run_efficacy(ws.data, *pair, ws.default_cell_line(*pair), bootstrap=False)\n"
                 "    ex = assess_exposure(eff, ws.pk_records, ws.drugs)\n"
                 "    print(pair, ex.status.value, ex.reasons[0][:120])"),
        ("code", "pk_coverage(sorted(set(ws.data.drug_a) - {''}), ws.pk_records, ws.drugs)"),
    ],
    "04_validation": [
        ("md", "# 04 · Independent validation (NCI-ALMANAC — real data)\n"
               "Reads the committed results of `scripts/validate_almanac.py` "
               "(see docs/validation_protocol.md)."),
        ("code", "import json, pandas as pd\n"
                 "r = json.load(open('validation/results/almanac_validation.json'))\n"
                 "pd.DataFrame({k: r[k] for k in ('V1_well_level', 'V2_plate_level')})"),
        ("code", "w = pd.read_csv('validation/results/almanac_v1_sample_wells.csv')\n"
                 "(w.combotrans_expected_growth - w.nci_expected_growth).abs().describe()"),
        ("code", "r['V3_coverage'], r['V4_hypotheses']"),
    ],
}

if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    for name, cells in NB.items():
        nb = nbf.v4.new_notebook()
        nb.cells = [nbf.v4.new_markdown_cell(s) if t == "md" else nbf.v4.new_code_cell(s)
                    for t, s in cells]
        NotebookClient(nb, timeout=600, kernel_name="python3",
                       resources={"metadata": {"path": str(root)}}).execute()
        nbf.write(nb, root / "notebooks" / f"{name}.ipynb")
        print("wrote", name)
