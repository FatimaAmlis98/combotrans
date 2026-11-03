"""Drug-target annotations: curated reference table, optionally refreshed from ChEMBL.

Reference file ``data/reference/drug_targets.csv`` columns:
drug, gene_symbol, uniprot, action_type, source, source_id, is_synthetic
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from combotrans.biology.chembl import ChEMBLClient
from combotrans.core.exceptions import DataSourceUnavailableError

TARGET_COLUMNS = ["drug", "gene_symbol", "uniprot", "action_type", "source", "source_id",
                  "is_synthetic"]


def load_targets(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        return pd.DataFrame(columns=TARGET_COLUMNS)
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df["is_synthetic"] = df.get("is_synthetic", "false").str.lower() == "true"
    return df


def targets_from_chembl(drug: str, client: ChEMBLClient | None = None) -> tuple[pd.DataFrame,
                                                                                 list[str]]:
    """Query ChEMBL for mechanism-of-action targets. Returns (targets, notes)."""
    client = client or ChEMBLClient()
    notes = []
    try:
        mol = client.find_molecule(drug)
    except DataSourceUnavailableError as exc:
        return pd.DataFrame(columns=TARGET_COLUMNS), [f"ChEMBL unavailable: {exc}"]
    if mol is None:
        return pd.DataFrame(columns=TARGET_COLUMNS), [f"{drug}: not found in ChEMBL"]
    if mol.get("ambiguous"):
        return pd.DataFrame(columns=TARGET_COLUMNS), [
            f"{drug}: ambiguous ChEMBL match {mol['candidates']} — not resolved automatically"]
    rows = []
    for t in client.mechanisms(mol["chembl_id"]):
        rows.append(dict(drug=drug, gene_symbol="|".join(t.gene_symbols),
                         uniprot="|".join(t.uniprot_accessions), action_type=t.action_type or "",
                         source="ChEMBL mechanism", source_id=t.target_chembl_id,
                         is_synthetic=False))
    if not rows:
        notes.append(f"{drug}: no curated mechanism of action in ChEMBL ({mol['chembl_id']})")
    return pd.DataFrame(rows, columns=TARGET_COLUMNS), notes
