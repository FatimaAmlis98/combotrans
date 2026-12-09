"""Cleaning of free-text identifiers (cell-line and drug names) before matching.

Public files occasionally carry invisible characters in identifiers: NCI-ALMANAC's
``ComboDrugGrowth_Nov2017.csv`` has one row whose cell line is ``"SF-539\\x1a"`` (an
end-of-file control character), which otherwise becomes a separate one-row "cell line".
Control and zero-width/format characters are removed and surrounding whitespace stripped.
The raw text is kept in the ``*_original`` columns for provenance.
"""

from __future__ import annotations

import re

import pandas as pd

# C0/C1 control characters, soft hyphen, zero-width and bidirectional marks, word joiners, BOM
INVISIBLE = re.compile("[\x00-\x1f\x7f-\x9f­​-‏‪-‮⁠-⁤﻿]")


def clean_identifier(value: object) -> str:
    return INVISIBLE.sub("", str(value)).strip()


def clean_identifiers(s: pd.Series) -> tuple[pd.Series, int]:
    """Cleaned copy of a text column (missing values kept) and the number of values that
    contained invisible characters."""
    text = s.astype("string")
    had = text.str.contains(INVISIBLE, regex=True, na=False)
    cleaned = text.str.replace(INVISIBLE, "", regex=True).str.strip()
    return cleaned.where(s.notna(), s), int(had.sum())
