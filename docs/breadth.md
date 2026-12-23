# Breadth of synergy across tested units

**Result: broad synergy is rare, so the dimension demotes almost nothing.** On NCI-ALMANAC,
**51 of 5,142 drug pairs (1.0 %)** are `broad` at the pre-specified cut-offs; on O'Neil,
**3 of 583 (0.5 %)**. Everything else is `narrow` — 98.3 % and 96.7 % respectively. Breadth
was added as a modifier that can demote a combination by one category; on the data this
repository holds, it would demote one pair in a hundred.

This page is the result of **Phase D** of the implementation plan (decision D2), computed
exactly as pre-specified in [validation protocol Addendum I](validation_protocol.md) on
2026-12-23, before any breadth value existed, with the `breadth` block of
`configs/evidence_rules.yaml`. No threshold was derived, moved or fitted here.

Reproduce with:

```bash
combotrans datasets download nci_almanac          # for the PANEL column only
python scripts/build_breadth_reference.py \
  --scored drugcombs_scored.csv \
  --almanac data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv \
  --out data/reference/breadth_units.csv
python scripts/run_breadth.py \
  --scored drugcombs_scored.csv \
  --units data/reference/breadth_units.csv \
  --out validation/results/breadth
```

Outputs: `validation/results/breadth/breadth.json`,
`breadth_almanac_panel.csv`, `breadth_oneil_cell_line.csv`.

## What is computed

Two quantities, **reported separately and never collapsed into one**:

| | unit | screen | pairs | units per pair |
|---|---|---|---|---|
| panel-level breadth | one of the nine NCI-60 tissue panels | NCI-ALMANAC | 5,142 | 9 for 5,119 of them |
| cell-line-level breadth | one cell line | DrugCombDB's O'Neil blocks | 583 | 39 for all |

A unit is **tested** when it has at least one estimable per-matrix mean Bliss value, and
**synergistic** when the median of those values is strictly greater than 10 pp — the existing
`synergy_threshold`, inherited unchanged. The **breadth fraction** is synergistic tested
units over tested units, and the denominator travels with it in every output.

The direction is **inverted**: `broad` is unfavourable (synergy without disease specificity
suggests toxicity), `narrow` is favourable. Cut-offs: *f* ≤ 1/3 narrow, *f* ≥ 2/3 broad,
between is context-dependent, both bounds inclusive. `insufficient` is applied **first** and
overrides them: fewer than 4 tested units, or units spanning fewer than 2 distinct tissues.

Effects are **DrugCombDB's published block Bliss**, as in V8, V9 and H3. ComboTrans'
recomputed Bliss needs the dose-level file, which was not available; nothing on this page
speaks for it.

## The primary result

### Panel-level breadth on NCI-ALMANAC (5,142 pairs)

| status | pairs | share | Wilson 95 % CI | cluster-bootstrap 95 % CI |
|---|---|---|---|---|
| `narrow` (favourable) | 5,055 | 98.31 % | 0.979–0.986 | 0.979–0.986 |
| `context_dependent` | 34 | 0.66 % | 0.005–0.009 | 0.005–0.009 |
| `broad` (unfavourable) | 51 | 0.99 % | 0.008–0.013 | 0.007–0.013 |
| `insufficient` | 2 | 0.04 % | 0.000–0.001 | 0.000–0.001 |

Demotion set: **51 pairs**, covering 2,944 pair-by-cell-line classification units. Seven
pairs carry the mandatory low-denominator caveat (4 or 5 tested panels); the two
`insufficient` pairs are `emcyt (pharmacia) | plicamycin` (3 panels) and
`ixabepilone | procarbazine hydrochloride` (2 panels) — both below the four-unit gate, neither
below the tissue gate.

The `broad` set is dominated by old, highly toxic cytotoxics: 20 of the 51 contain
**actinomycin D** or **plicamycin**, and the top of the list (9 of 9 panels) includes
`bleomycin | mitotane`, `vinblastine sulfate | vismodegib` and
`mechlorethamine hydrochloride | zoledronic acid`. That is the qualitative pattern Meyer *et
al.* describe; it is an observation about which drugs appear, not evidence of anything, and
no toxicity reference standard has been consulted.

### Cell-line-level breadth on O'Neil (583 pairs)

| status | pairs | share | Wilson 95 % CI | cluster-bootstrap 95 % CI |
|---|---|---|---|---|
| `narrow` (favourable) | 564 | 96.74 % | 0.950–0.979 | 0.952–0.981 |
| `context_dependent` | 16 | 2.74 % | 0.017–0.044 | 0.015–0.041 |
| `broad` (unfavourable) | 3 | 0.51 % | 0.002–0.015 | 0.000–0.012 |
| `insufficient` | 0 | 0 % | 0.000–0.007 | — |

Every pair is tested in all 39 lines, so no pair is near either insufficiency gate. The three
`broad` pairs are `azd1775 | mk 8776` (31/39), `bez 235 | mk 8669` (29/39) and
`mk 4827 | temozolomide` (26/39).

**This is breadth across cell lines, not across tissues.** O'Neil's 39 lines resolve to 18
distinct NCIt disease terms, and four lines (ES2, MSTO, PA1, UWB1289+BRCA1) could not be
resolved in Cellosaurus at all, so 18 is a lower bound reported as such. The distinct-tissue
gate is satisfied many times over for every O'Neil pair and decides nothing here.

## Comparison with Meyer *et al.*'s published O'Neil result

Addendum I deferred this comparison to Addendum J, which also requires the clinical-toxicity
reference standard and both scorings. **Neither exists**, so what follows is the descriptive
part that needs neither: whether the paper's own numbers come back out of this repository's
data.

They do. The screen's shape agrees exactly — 583 combinations across 39 cell lines — and
ranking the 583 pairs by mean block Bliss reproduces the paper's two named exemplars in the
order it gives them:

| combination (Meyer's names) | pair key | published Bliss rank | rank here | breadth | status |
|---|---|---|---|---|---|
| adavosertib (WEE1i) + MK-8776 (Chk1i) | `azd1775 \| mk 8776` | 1st | **1st** (16.70) | 31/39 = 0.79 | `broad` |
| niraparib (PARPi) + temozolomide | `mk 4827 \| temozolomide` | 2nd | **2nd** (15.37) | 26/39 = 0.67 | `broad` |
| gemcitabine + MK-8776 (Chk1i) | `gemcitabine \| mk 8776` | highlighted | 4th (11.93) | 18/39 = 0.46 | `context_dependent` |

So two of only three `broad` pairs in the whole O'Neil screen are the two combinations Meyer
*et al.* single out as preclinically synergistic and clinically toxic (PARPi + TMZ required
an ≥ 80 % temozolomide dose reduction; WEE1i + Chk1i the paper predicts will fail on
toxicity). The third combination they highlight, gemcitabine + MK-8776, breadth does **not**
call broad: its median exceeds 10 pp in 18 of 39 lines. Breadth and mean synergy are not the
same ranking.

**But they are close.** The Spearman correlation between the breadth fraction and mean block
Bliss across the 583 pairs is **ρ = 0.835**. Most of what breadth measures is already in the
mean. That is the comparison a reader needs in order to judge whether the dimension earns its
place, and it is reported here rather than left out.

## Pre-specified sensitivity analysis

Fixed in Addendum I in advance, not fitted. The primary result stays the (1/3, 2/3) pair at
10 pp whatever this shows. Pairs demoted (= `broad`) at each cell:

**NCI-ALMANAC, panel level (5,142 pairs)**

| cut-offs | 7.5 pp | 10 pp | 12.5 pp |
|---|---|---|---|
| (1/3, 1/2) | 124 | 63 | 36 |
| (1/3, 2/3) | 96 | **51** | 26 |
| (1/4, 3/4) | 70 | 34 | 21 |

**O'Neil, cell-line level (583 pairs)**

| cut-offs | 7.5 pp | 10 pp | 12.5 pp |
|---|---|---|---|
| (1/3, 1/2) | 21 | 5 | 3 |
| (1/3, 2/3) | 4 | **3** | 1 |
| (1/4, 3/4) | 3 | 1 | 0 |

Two things follow, and the second contradicts Addendum I's own framing.

1. Across the whole pre-specified grid the demotion set never exceeds 2.4 % of ALMANAC pairs
   or 3.6 % of O'Neil pairs. Wherever the cut-offs are put, the modifier is close to inert.
2. **The inherited 10 pp synergy threshold moves the result more than the breadth cut-offs
   do.** At (1/3, 2/3) the ALMANAC demotion set runs 96 → 51 → 26 across 7.5/10/12.5 pp, a
   factor of 3.7; at 10 pp it runs 63 → 51 → 34 across the three cut-off pairs, a factor of
   1.9. Addendum I opens by calling the cut-offs "the one uncalibrated choice in the
   dimension that can move the whole result". On these data the larger uncalibrated choice is
   the threshold breadth inherits, which V9 examined and could not replace.

The 4-5-of-9 band Addendum I flagged — the pairs a later move of the broad cut to 4/9 would
demote — is **34 pairs** on ALMANAC and **16** on O'Neil.

## Limitations

1. **The cut-offs are calibrated against nothing.** They are documented heuristics with the
   same status as `min_selectivity_index: 3.0`. The grid above is the honest statement of how
   much they move the result; no empirical result supports 1/3 and 2/3 over 1/4 and 3/4.
2. **Nothing here is validated.** Addendum J's reference standard does not exist, so every
   figure on this page is *descriptive*. A `broad` status means synergy was seen in most of
   the units tested, and nothing more. Breadth as a toxicity signal rests on Meyer *et al.*
   and on clinical observation, not on any analysis in this repository.
3. **The interval, not the status, is what a reader should weigh**, as Addendum I requires.
   283 of 5,142 ALMANAC pairs and 76 of 583 O'Neil pairs have a Wilson interval spanning two
   statuses. **32 of the 51 broad ALMANAC pairs, and all 3 broad O'Neil pairs, have an
   interval reaching below the broad cut.** At n = 9 even 9/9 has a Wilson lower bound of
   0.70.
4. **Breadth adds little beyond mean synergy** (ρ = 0.835 on O'Neil). A reader entitled to ask
   what the dimension buys over ranking by mean Bliss should be given this number.
5. **The panel median rests on few lines.** ALMANAC's panels hold five to nine cell lines with
   one biological replicate each, all from one publication, so matrices within a panel are
   not independent repeats.
6. **Breadth inherits the 10 pp threshold**, which V9 could not replace — which is not the
   same as establishing it as optimal. See the sensitivity grid.
7. **Four O'Neil lines have no tissue annotation**, so the distinct-tissue count on that
   screen is a lower bound. It changes no status.
8. **Cell-line-level breadth is breadth across lines**, not across tissues, and is labelled so
   in every output.
9. **No category is actually demoted by this run.** Breadth outputs stay descriptive until a
   versioned rule-set release turns the modifier on, which is the user's decision. The 51 and
   3 pairs above are the sets that *would* be demoted.

## A correction to Addendum I's coverage counts

Addendum I describes the ALMANAC coverage grid as "41,973 unordered pairs over 92 cell-line
labels, of which 31,439 appear in a single cell line and 5,129 in 30 or more". Those counts
were computed over **IDs ≥ 132,369**, which also sweeps in the 54,893 blocks Addendum F
assigns to `OTHER`. On Addendum F's ALMANAC range (132,369–443,972) the slice is **5,142
pairs over the 60 NCI-60 labels, with every pair tested in at least two cell lines** — not
31,439 singletons. The 5,129 pairs tested in 30 or more cell lines are the same set under
both readings.

This run uses Addendum F's range. No cut-off depends on the discrepancy, and the addendum is
deliberately left as written, being a dated record of what was pre-specified; the check is
reported in `breadth.json` under `addendum_i_coverage_check` so the difference is visible
rather than silently resolved.

## Where the units come from

`data/reference/breadth_units.csv`, built by `scripts/build_breadth_reference.py`, maps each
screen's cell-line labels to its unit and tissue, one row per label with its source and
retrieval date. `drugcombs_scored.csv` carries no `PANEL` column, so the panels come from the
NCI-ALMANAC source file itself (`ComboDrugGrowth_Nov2017.csv`, SHA-256 verified against
`configs/datasets.yaml`); all 60 ALMANAC labels map to exactly one of the nine panels, joined
on the normalisation key with the same `/ATCC` stock-suffix rule the Cellosaurus resolver
uses. O'Neil tissues come from Cellosaurus (35 of 39 lines resolved; the four unresolved are
left empty, never guessed). The **NCIt disease term** is used rather than Cellosaurus'
derived-from site, because the site is where the sample was taken and not the tumour's
lineage: NCI-H460 is a lung cancer taken from a pleural effusion and SW-620 a colon cancer
taken from a lymph node. The site is kept in its own column for the reader.
