"""Addendum J §3: the pair intersection, computed before the toxicity curation.

A toxicity list whose pairs are not in the screens validates nothing, so the validation
protocol's Addendum J puts the intersection first, before a single row of the reference
standard is written, and makes it a reported output:

    1. Build the candidate pair list from the four sources' drug vocabularies.
    2. Resolve both members with ``normalize_name`` against the ALMANAC and O'Neil drug
       vocabularies already in the repository.
    3. Report the counts: candidates, resolvable, and **scoreable** - present as a pair in
       NCI-ALMANAC (for panel-level breadth) and in DrugCombDB's O'Neil blocks (for
       cell-line-level breadth), reported separately per screen.
    4. Curate only scoreable pairs. Non-scoreable candidates are listed with their source,
       never discarded silently.

This script does steps 2-4 on the candidate file of step 1
(``data/reference/toxicity_candidate_pairs.csv``) and reports, beside them, the full
scoreable universe of each screen with its per-pair unit coverage. The universe is the
ceiling on how many pairs could ever be labelled under the standard, which is what the
curation needs in order to know where to look - and what the Addendum J §6 not-estimable
rule (10 positive and 10 negative scoreable pairs per screen) is measured against.

**No synergy value, no breadth fraction and no breadth status is read or computed here.**
Only identifier and unit columns are loaded: ``NSC1``, ``NSC2``, ``PANEL``, ``CELLNAME`` from
the ALMANAC source file and ``ID``, ``Drug1``, ``Drug2``, ``Cell line`` from the scored
DrugCombDB file. The ordering rule of Addendum J §5 is thereby kept: nothing in this run
could have been informed by a score.

    python scripts/run_toxicity_intersection.py \
        --almanac data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv \
        --names data/raw/nci_almanac/ComboCompoundNames_small.txt \
        --scored drugcombs_scored.csv \
        --candidates data/reference/toxicity_candidate_pairs.csv \
        --name-map data/reference/screen_drug_name_map.csv \
        --out validation/results/toxicity_intersection
"""

from __future__ import annotations

import argparse
import json
import platform
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from combotrans import __version__
from combotrans.core.provenance import sha256_file
from combotrans.harmonization.drug_normalization import normalize_name

# DrugCombDB has no source column; sources are assigned by the contiguous ID ranges fixed in
# validation protocol Addendum F and checked there against the block counts of the
# checksummed dose-level run.
ONEIL_IDS = (1, 92_208)
ALMANAC_SLICE_IDS = (132_369, 443_972)
# the open-ended slice "IDs >= 132,369", which also sweeps in the >= 443,973 "OTHER" studies
ALMANAC_SLICE_OPEN = (132_369, 10**12)

# Addendum J §6, fixed in advance: an endpoint needs at least this many positive and this many
# negative scoreable pairs with a non-`insufficient` breadth status, per screen.
MIN_PER_SET = 10

# Addendum I's insufficiency rule, applied here to *coverage* only (tested units are not known
# until the breadth run; these are the units the screen offers at all).
MIN_UNITS = 4
MIN_TISSUES = 2


def read_name_map(path: str | Path) -> dict[str, str]:
    """source_name -> parent_name, both normalised. Rows mapping a name to itself are kept."""
    df = pd.read_csv(path, comment="#", dtype=str, keep_default_na=False)
    out: dict[str, str] = {}
    for row in df.to_dict("records"):
        src, parent = normalize_name(row["source_name"]), normalize_name(row["parent_name"])
        if src in out and out[src] != parent:
            raise ValueError(f"name map is ambiguous for {src!r}: {out[src]!r} vs {parent!r}")
        out[src] = parent
    return out


def parent_key(name: str, name_map: dict[str, str]) -> str:
    """Conservative key: normalize_name, then the explicit mapping. No fuzzy matching."""
    k = normalize_name(name)
    return name_map.get(k, k)


def pair_key(a: str, b: str) -> tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def almanac_universe(almanac_csv: str | Path, names_txt: str | Path,
                     name_map: dict[str, str]) -> pd.DataFrame:
    """One row per unordered NCI-ALMANAC drug pair, with its panel and cell-line coverage."""
    names = pd.read_csv(names_txt, sep="\t", header=None, names=["nsc", "name"],
                        dtype={"nsc": int, "name": str})
    nsc_to_name = dict(zip(names["nsc"], names["name"], strict=True))

    cols = ["NSC1", "NSC2", "PANEL", "CELLNAME"]
    seen = []
    for chunk in pd.read_csv(almanac_csv, usecols=cols, chunksize=2_000_000,
                             dtype={"NSC1": "Int64", "NSC2": "Int64",
                                    "PANEL": str, "CELLNAME": str}):
        # a row with no NSC2 is a monotherapy well and carries no pair
        seen.append(chunk[chunk["NSC2"].notna()].drop_duplicates())
    grid = pd.concat(seen).drop_duplicates()

    lo = grid[["NSC1", "NSC2"]].min(axis=1)
    hi = grid[["NSC1", "NSC2"]].max(axis=1)
    grid = grid.assign(nsc_a=lo, nsc_b=hi)
    out = (grid.groupby(["nsc_a", "nsc_b"])
                .agg(n_panels=("PANEL", "nunique"), n_cell_lines=("CELLNAME", "nunique"))
                .reset_index())
    missing = sorted((set(out["nsc_a"]) | set(out["nsc_b"])) - set(nsc_to_name))
    if missing:
        raise ValueError(f"NSC ids with no name in the compound-name file: {missing}")
    out["drug_a_source"] = out["nsc_a"].map(nsc_to_name)
    out["drug_b_source"] = out["nsc_b"].map(nsc_to_name)
    ka = out["drug_a_source"].map(lambda s: parent_key(s, name_map))
    kb = out["drug_b_source"].map(lambda s: parent_key(s, name_map))
    out["drug_a"] = [min(x, y) for x, y in zip(ka, kb, strict=True)]
    out["drug_b"] = [max(x, y) for x, y in zip(ka, kb, strict=True)]
    out["coverage_sufficient"] = out["n_panels"] >= MIN_UNITS
    return out.sort_values(["drug_a", "drug_b"]).reset_index(drop=True)


def drugcombdb_universe(scored_csv: str | Path, id_range: tuple[int, int],
                        name_map: dict[str, str]) -> pd.DataFrame:
    """One row per unordered drug pair in a DrugCombDB ID range, with cell-line coverage."""
    sc = pd.read_csv(scored_csv, usecols=["ID", "Drug1", "Drug2", "Cell line"], dtype=str)
    sc["ID"] = sc["ID"].astype(int)
    sc = sc[(sc["ID"] >= id_range[0]) & (sc["ID"] <= id_range[1])]
    ka = sc["Drug1"].map(lambda s: parent_key(s, name_map))
    kb = sc["Drug2"].map(lambda s: parent_key(s, name_map))
    sc = sc.assign(drug_a=[min(x, y) for x, y in zip(ka, kb, strict=True)],
                   drug_b=[max(x, y) for x, y in zip(ka, kb, strict=True)])
    out = (sc.groupby(["drug_a", "drug_b"])
             .agg(n_cell_lines=("Cell line", "nunique"), n_blocks=("ID", "size"))
             .reset_index())
    out["coverage_sufficient"] = out["n_cell_lines"] >= MIN_UNITS
    return out.sort_values(["drug_a", "drug_b"]).reset_index(drop=True)


def resolve(candidates: pd.DataFrame, name_map: dict[str, str],
            screens: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Addendum J §3 steps 2-3, per candidate row and per screen."""
    rows = []
    vocab = {s: set(d["drug_a"]) | set(d["drug_b"]) for s, d in screens.items()}
    pairs = {s: set(zip(d["drug_a"], d["drug_b"], strict=True)) for s, d in screens.items()}
    cover = {s: dict(zip(zip(d["drug_a"], d["drug_b"], strict=True),
                         d["coverage_sufficient"], strict=True)) for s, d in screens.items()}

    for row in candidates.to_dict("records"):
        rec = dict(row)
        named = bool(str(row.get("drug_a", "")).strip() and str(row.get("drug_b", "")).strip())
        rec["names_a_pair"] = named
        if named:
            ka = parent_key(row["drug_a"], name_map)
            kb = parent_key(row["drug_b"], name_map)
            key = pair_key(ka, kb)
            rec["key_a"], rec["key_b"] = key
        else:
            key = None
            rec["key_a"] = rec["key_b"] = ""
        for screen in screens:
            if not named:
                rec[f"{screen}_members_in_vocabulary"] = 0
                rec[f"{screen}_scoreable"] = False
                rec[f"{screen}_coverage_sufficient"] = False
                continue
            n_in = sum(k in vocab[screen] for k in key)
            rec[f"{screen}_members_in_vocabulary"] = n_in
            scoreable = key in pairs[screen]
            rec[f"{screen}_scoreable"] = scoreable
            rec[f"{screen}_coverage_sufficient"] = bool(cover[screen].get(key, False))
        rows.append(rec)
    return pd.DataFrame(rows)


def counts(resolved: pd.DataFrame, screen: str) -> dict:
    """§3 step 3's three counts, reported separately for each candidate set."""
    out = {}
    for label, sel in (("positive", resolved["candidate_set"] == "positive"),
                       ("negative_n1", resolved["candidate_set"] == "negative_n1"),
                       ("excluded", resolved["candidate_set"] == "excluded")):
        d = resolved[sel]
        out[label] = {
            "candidates": int(len(d)),
            "resolvable": int(d["names_a_pair"].sum()),
            "both_members_in_vocabulary": int((d[f"{screen}_members_in_vocabulary"] == 2).sum()),
            "scoreable": int(d[f"{screen}_scoreable"].sum()),
            "scoreable_with_sufficient_coverage":
                int((d[f"{screen}_scoreable"] & d[f"{screen}_coverage_sufficient"]).sum()),
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--almanac", required=True, help="ComboDrugGrowth_Nov2017.csv")
    ap.add_argument("--names", required=True, help="ComboCompoundNames_small.txt")
    ap.add_argument("--scored", required=True, help="drugcombs_scored.csv")
    ap.add_argument("--candidates", default="data/reference/toxicity_candidate_pairs.csv")
    ap.add_argument("--name-map", default="data/reference/screen_drug_name_map.csv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    name_map = read_name_map(a.name_map)

    almanac = almanac_universe(a.almanac, a.names, name_map)
    oneil = drugcombdb_universe(a.scored, ONEIL_IDS, name_map)
    # descriptive cross-check only: DrugCombDB's own ALMANAC slice, which carries no PANEL
    # column and is therefore not the screen the panel-level breadth quantity is computed on.
    alm_slice = drugcombdb_universe(a.scored, ALMANAC_SLICE_IDS, name_map)
    alm_open = drugcombdb_universe(a.scored, ALMANAC_SLICE_OPEN, name_map)

    # Drugs the screen names only by a development code with no INN in the sources: such a
    # drug has no FDA label, so no pair containing it can satisfy criterion B (tier T1).
    # A floor, not a count of unapprovable drugs: a drug WITH an INN may be unapproved too.
    nm = pd.read_csv(a.name_map, comment="#", dtype=str, keep_default_na=False)
    code_only = {normalize_name(r["parent_name"]) for r in nm.to_dict("records")
                 if r["mapping_type"] == "code_name"
                 and normalize_name(r["source_name"]) == normalize_name(r["parent_name"])}

    almanac.to_csv(out / "universe_almanac_pairs.csv", index=False)
    oneil.to_csv(out / "universe_oneil_pairs.csv", index=False)

    cand = pd.read_csv(a.candidates, comment="#", dtype=str, keep_default_na=False)
    screens = {"almanac": almanac, "oneil": oneil}
    resolved = resolve(cand, name_map, screens)
    resolved.to_csv(out / "candidate_resolution.csv", index=False)
    not_scoreable = resolved[~(resolved["almanac_scoreable"] | resolved["oneil_scoreable"])]
    not_scoreable.to_csv(out / "candidates_not_scoreable.csv", index=False)

    report = {
        "addendum": "J",
        "section": "3 (the intersection, computed before the curation)",
        "generated_utc": datetime.now(UTC).isoformat(),
        "combotrans_version": __version__,
        "python": platform.python_version(),
        "inputs": {Path(p).name: sha256_file(p)
                   for p in (a.almanac, a.names, a.scored, a.candidates, a.name_map)},
        "nothing_read_from_any_score_column": True,
        "screen_universe": {
            "almanac": {
                "source": "NCI-ALMANAC ComboDrugGrowth_Nov2017",
                "unordered_drug_pairs": int(len(almanac)),
                "distinct_drugs": int(len(set(almanac["drug_a"]) | set(almanac["drug_b"]))),
                "panels": 9,
                "pairs_in_all_9_panels": int((almanac["n_panels"] == 9).sum()),
                "pairs_with_fewer_than_4_panels":
                    int((almanac["n_panels"] < MIN_UNITS).sum()),
                "panel_coverage_distribution":
                    {str(k): int(v) for k, v in
                     almanac["n_panels"].value_counts().sort_index().items()},
            },
            "oneil": {
                "source": f"DrugCombDB scored, IDs {ONEIL_IDS[0]}-{ONEIL_IDS[1]}",
                "unordered_drug_pairs": int(len(oneil)),
                "distinct_drugs": int(len(set(oneil["drug_a"]) | set(oneil["drug_b"]))),
                "pairs_with_fewer_than_4_cell_lines":
                    int((oneil["n_cell_lines"] < MIN_UNITS).sum()),
                "cell_line_coverage_distribution":
                    {str(k): int(v) for k, v in
                     oneil["n_cell_lines"].value_counts().sort_index().items()},
            },
            "drugcombdb_almanac_slice_crosscheck": {
                "id_range": list(ALMANAC_SLICE_IDS),
                "unordered_drug_pairs": int(len(alm_slice)),
                "distinct_drug_names":
                    int(len(set(alm_slice["drug_a"]) | set(alm_slice["drug_b"]))),
                "blocks": int(alm_slice["n_blocks"].sum()),
            },
            "drugcombdb_open_ended_slice_crosscheck": {
                "id_range": ">= 132369 (no upper bound)",
                "unordered_drug_pairs": int(len(alm_open)),
                "distinct_drug_names":
                    int(len(set(alm_open["drug_a"]) | set(alm_open["drug_b"]))),
                "blocks": int(alm_open["n_blocks"].sum()),
                "note": ("Not an ALMANAC count: the open-ended slice also contains the "
                         ">= 443,973 'OTHER' DrugCombDB studies. Reported because Addendum I "
                         "describes the ALMANAC slice by this open-ended range."),
            },
        },
        "oneil_drugs_named_only_by_development_code": {
            "drugs": sorted(code_only & (set(oneil["drug_a"]) | set(oneil["drug_b"]))),
            "pairs_containing_at_least_one":
                int((oneil["drug_a"].isin(code_only) | oneil["drug_b"].isin(code_only)).sum()),
            "note": ("A drug with no INN has no FDA label, so no pair containing one can meet "
                     "criterion B (tier T1). A floor on T1-ineligible pairs, not a count of "
                     "unapproved drugs: a drug with an INN may be unapproved too."),
        },
        "candidate_counts": {s: counts(resolved, s) for s in screens},
        "not_estimable_rule": {
            "min_positive_pairs_per_screen": MIN_PER_SET,
            "min_negative_pairs_per_screen": MIN_PER_SET,
            "note": ("Addendum J §6. The counts above are of CANDIDATES, not of curated set "
                     "members, and only T3 and the §4 N1 candidates are enumerable before the "
                     "curation's record retrieval. They bound the T3 contribution to the "
                     "positive set from above; they do not settle the rule."),
        },
        "outputs": sorted(p.name for p in out.glob("*.csv")),
    }
    (out / "toxicity_intersection.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["screen_universe"], indent=2))
    print(json.dumps(report["candidate_counts"], indent=2))


if __name__ == "__main__":
    main()
