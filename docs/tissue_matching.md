# How much does tissue matching change a selectivity estimate?

**Result: not much, and not reliably.** Against the best tissue-matched normal comparator
public data offers, the median drug has a selectivity index of **1.13** — a 13 % window.
Forty-two of sixty drugs fall in the repository's own *non-selective* band (SI ≤ 1.5). Only
three drugs are called *selective* (SI ≥ 3) on uncensored numbers rather than on a censoring
bound, and **the two matched comparators disagree about all three of them**.

Phase B removed the assumption that a tissue-matched normal model is the preferable
comparator, on the argument that dose-limiting toxicities sit in bone marrow and gut
epithelium rather than in the tumour's tissue of origin. This page is the measurement behind
that argument, run on data that did not exist when the argument was made.

Reproduce with:

```bash
combotrans datasets download melanoma_ayuda_duran_activity      # and _combination, _auc
python scripts/run_tissue_matching.py \
  --activity "data/raw/melanoma_ayuda_duran_activity/Suppl Data 09.zip" \
  --wells    "data/raw/melanoma_ayuda_duran_combination/Suppl Data 12.zip" \
  --auc      "data/raw/melanoma_ayuda_duran_auc/Suppl Data 11.zip" \
  --out validation/results/tissue_matching
```

Outputs: `validation/results/tissue_matching/{tissue_matching.json,
selectivity_by_drug.csv, panel_position.csv}`.

## The dataset

Ayuda-Durán P, Hanes R, Rønneberg L, Alver TN, Øy GF, Hauge S, *et al.* *Systematic
interrogation of drug sensitivities in melanoma reveals potent synergistic and antagonistic
drug combinations with translational potential.* *Commun Med* 2026;6(1).
[doi:10.1038/s43856-026-01583-w](https://doi.org/10.1038/s43856-026-01583-w), PMID 42062484.
Raw data: [Zenodo 18962045](https://zenodo.org/records/18962045).

61 drugs across 23 melanoma cell lines and 2 immortalised non-malignant melanocyte lines
(Hermes 3C, `CVCL_VS12`; Hermes 4C, `CVCL_VS21`), one laboratory, one assay, the same plates.
Melanoma against melanocytes is as tissue-matched as public data gets.

What the deposit actually holds, verified file by file on 2026-12-23:

| File | Content | Usable for |
|---|---|---|
| `Suppl Data 09.zip` | ED10/ED50/ED90, µM, **all 25 lines × 61 drugs** | the selectivity measurement |
| `Suppl Data 11.zip` | AUCs, 23 lines × 60 drugs, includes negatives | rank-level check only |
| `Suppl Data 12.zip` | 1,299,594 well rows, **22 lines**, 30,746 combination IDs | tested concentration ranges |
| `Suppl Data 01.xlsx` | cell-line annotation, Cellosaurus IDs | model-type assignment |

Two things differ from what the project report (§9.5) expected, both recorded here rather
than worked around:

1. **The selectivity measurement is monotherapy, not combination.** The ED table is the
   single-agent screen. That is the right substrate for a selectivity index — which is a
   monotherapy quantity in this repository too — but it is not combination selectivity, and
   nothing on this page is.
2. **Only one of the two melanocyte lines was run in combination.** Hermes 4 is in the
   combination screen; Hermes 3 is not. Monotherapy arms *are* present (31,638 single-drug
   wells), so a null model would be computable for Hermes 4 — but with one matched normal
   line and no replicate, a combination-selectivity claim would rest on a single comparator,
   and §9.5's own caveat about comparator choice is exactly what the measurement below shows
   cannot be waved away.

### The ED values must be censored before use

The deposit's ED values are curve **extrapolations**. Reported ED50s run as high as 1e59 µM
— a number that means "50 % effect was never reached", not a measurement. Every ED50 is
therefore clipped to the concentration range actually placed on a plate for that drug, taken
from the deposit's **combination**-screen well-level file (the deposit publishes no
well-level file for the monotherapy screen — see limitation 7), and carries the repository's
censoring qualifier (`=`, `<`, `>`). **10.4 %** of ED50 values are censored, and a further
1.6 % (sapatinib, the one drug with no recorded tested range) carry `?` and are excluded
from every endpoint rather than censored. Uncensored use of this file would produce
selectivity indices in the tens of orders of magnitude.

## What it shows

![Selectivity against a tissue-matched comparator](img/tissue_matching.png)

**(a)** Selectivity index for each of 60 drugs against the matched melanocyte comparator.
Filled points are ED50s inside the tested range; open points are censored, so their index is
a bound. **(b)** The same index computed against Hermes 3 and against Hermes 4. Both
comparators are perfectly tissue-matched; five drugs cross the SI = 3 line in opposite
directions depending on which one is used.

### E1 — the window a matched comparator gives is small

| | |
|---|---|
| Median SI | **1.13** (IQR 0.81–1.77) |
| Non-selective (SI ≤ 1.5) | **42 of 60** |
| Selective (SI ≥ 3) | 8 of 60 — of which **5 rest on a censoring bound** |
| Selective on uncensored numbers | **3**: cytarabine, lenalidomide, trametinib |

A matched melanocyte is about as sensitive to the median drug as a melanoma line is.

### E2 — the estimate moves for reasons that have nothing to do with tissue

Swapping one matched melanocyte line for the other changes the selectivity index by a median
factor of **1.43**, by 4.7× at the 90th percentile and by up to 493×. It flips the
selective / non-selective verdict for **5 of 60 drugs** — including **all three** of the
drugs that E1 calls selective on uncensored numbers.

For scale, the melanoma panel's own ED50 spread is a median of 1.43 log10 units (27-fold)
across its 23 lines. The comparator-choice effect is not negligible beside it.

### E3 — a matched comparator is positionally indistinguishable from a tumour line

The median melanocyte ED50 sits at the **59th** (Hermes 3) and **70th** (Hermes 4) percentile
of the 23 melanoma ED50s for the same drug. It is **inside** the panel's central 95 % — the
two-sided test, strictly between the 2.5th and 97.5th percentile — for **90 %** of drugs
against each comparator. A comparator that sits inside the tumour panel
is not measuring a different compartment; it is behaving like one more line in the panel.

### E4 — the deposit's independent AUC table agrees

Spearman ρ = **0.33** (p = 0.011, n = 59) between log10 SI and the AUC sparing gap, with a
median sparing gap of **0.086** AUC units: the same small, positive, noisy signal. The AUC
scale's direction was measured rather than assumed (median within-drug ρ between log10 ED50
and AUC = −0.60, so higher AUC means a more sensitive line) and is re-checked on every run.

## What this does and does not settle

**Settled.** Tissue matching is not, on its own, what makes a selectivity estimate
informative. On the most favourable dataset available, a tissue-matched comparator yields
almost no window for most drugs and an unstable one for the rest. Phase B's decision not to
prefer a tissue-matched comparator is supported by measurement, not only by argument.

**Not settled, and the reason is a gap in the data, not in the method.** This does not show
that a *haematopoietic or gut-epithelial* comparator would do better. That is the comparison
the repository's `permitted_comparator_tissues` rule implies, and it needs a second
non-malignant readout in a different compartment measured in the same assay. This deposit has
none, and the repository's ChEMBL non-malignant proxy covers four drugs on heterogeneous
published assays, of which only bortezomib overlaps this screen — too thin to compare, and
cross-assay even if it were not. **The next dataset this project needs is a non-malignant
haematopoietic or gut-epithelial panel run through the same assay as a tumour panel.**

## Limitations

1. Two comparator lines, both immortalised (hTERT/CDK4<sup>R24C</sup>). "Non-malignant" is a
   weaker claim than it looks, the same objection the repository records against HaCaT. With
   n = 2 the comparator-choice effect in E2 is measured, not estimated with any precision.
2. Monotherapy only. Nothing here is a combination-selectivity result.
3. One tissue, one laboratory. A tissue-matching check, not a reproducibility unit.
4. ED50s are the deposit's curve fits, not refits from well-level data; this repository did
   not re-fit them and cannot report an R² for them. Censoring is applied, poor fits are not
   detectable.
5. 60 of 61 drugs are analysed; sapatinib has no tested concentration range in the deposit's
   well-level file and is excluded rather than assigned a guessed range.
6. Licence: the Zenodo deposit records **no licence statement** (checked 2026-12-23). The
   terms are unknown, not permissive. No deposit data are redistributed in this repository.
7. **The censoring bounds come from a different screen from the ED values.** The ED table is
   the monotherapy screen (`Suppl Data 09`), but the deposit publishes no well-level file
   for it, so the tested concentration range per drug is taken from the **combination**
   screen (`Suppl Data 12`: 22 cell lines and 63 drug names, against the ED table's 25 lines
   and 61 drugs). Where the combination screen's top concentration for a drug is lower than
   the monotherapy screen's, that drug's ED50s are over-censored and its `>` count inflated;
   where it is higher, they are under-censored. This assumption drives the "5 of 8 selective
   drugs rest on a censoring bound" result and cannot be checked against the deposit as
   published.
