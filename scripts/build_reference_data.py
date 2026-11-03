"""Build/refresh reference tables from public APIs (ChEMBL targets & molecular weights).

    python scripts/build_reference_data.py --drugs "lapatinib,trastuzumab"

Writes data/reference/drug_targets.csv and appends ChEMBL-derived molecular weights to a
review file (data/reference/drugs_chembl_review.csv). Values are NOT written into drugs.csv
automatically: a curator must confirm identity (salt forms, ambiguous names) first.
"""

import argparse

import pandas as pd

from combotrans.biology.chembl import ChEMBLClient
from combotrans.biology.targets import TARGET_COLUMNS, targets_from_chembl
from combotrans.config import data_dir

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", required=True)
    a = ap.parse_args()
    ref = data_dir() / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    client = ChEMBLClient()
    targets, review = [], []
    for d in [x.strip() for x in a.drugs.split(",") if x.strip()]:
        t, notes = targets_from_chembl(d, client)
        targets.append(t)
        mol = client.find_molecule(d)
        review.append({"query": d, "result": mol, "notes": "; ".join(notes)})
        print(d, notes or f"{len(t)} target rows")
    pd.concat(targets or [pd.DataFrame(columns=TARGET_COLUMNS)]).to_csv(
        ref / "drug_targets.csv", index=False)
    pd.DataFrame(review).to_csv(ref / "drugs_chembl_review.csv", index=False)
