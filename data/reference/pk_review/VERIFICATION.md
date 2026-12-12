# PK draft verification — 2026-12-12

Each row of `pk_curated_DRAFT.csv` (generated 2026-11-09) was checked against the
pharmacokinetics section of its DailyMed label, read on 2026-12-12. The result is in
`pk_curated_VERIFIED.csv`: the same columns as `pk_curated.csv` plus `verification` and
`verification_note`. **ComboTrans does not read this file either.** Rows marked `accept`,
`accept_with_fix` or `add` are ready to copy into `data/reference/pk_curated.csv` (dropping the
two verification columns) once the curator signs off.

All 24 usable rows parse with `parse_pk_table` (0 rejected) and convert to µM / µM·h / h with
the molecular weights in `drugs_DRAFT.csv` (all nine checked against the parent compound: free
base / anhydrous forms).

## Summary

| Status | Rows | Meaning |
|---|---|---|
| accept | 10 | value, unit and context match the label |
| accept_with_fix | 9 | value correct; dose, route, regimen, matrix or steady-state field corrected |
| add | 5 | value in the label that the draft missed, or replacement from the correct label |
| exclude | 1 | correct value, but its AUC interval does not match how ComboTrans uses AUC |
| reject | 2 | value does not describe the parent drug or formulation |

## Rows that change a conclusion

* **Cisplatin protein binding 90 % — reject.** The 90 % is *platinum* bound irreversibly to
  albumin; the label states cisplatin itself does not undergo reversible protein binding.
  Using fu = 0.10 would understate free cisplatin about tenfold.
* **Paclitaxel protein binding 94 % — reject (wrong formulation).** The source label is
  albumin-bound (nab-)paclitaxel. Replaced by the conventional Paclitaxel Injection label
  (Hospira, set ID ea28753a-…): Cmax 3650 ng/mL, AUC0–∞ 15007 ng·h/mL, t½ 20.2 h at
  175 mg/m² over 3 h (n = 5). That label gives binding as 89–98 %, so no point estimate is
  entered; paclitaxel has no unbound Cmax.
* **Axitinib AUC 265 ng·h/mL — exclude.** It is AUC0–24 under twice-daily dosing; ComboTrans
  treats `auc_total` as AUC over one dosing interval (divides by `dosing_interval_h`), which
  would double human exposure. H1 is Cmax-based, so nothing is lost.
* **Bortezomib protein binding 83 % — added** (missed by the extractor).
* **Nilotinib and vorinostat matrix → serum** (labels report serum concentrations; ComboTrans
  accepts serum for unbound derivation).

## Smaller fixes and caveats

* Bortezomib Cmax 112 ng/mL is the day-1 value after 1.3 mg/m² IV (dose field was
  "1 mg; 1.3 mg"). Repeat-dose values in the label range 89–120 ng/mL, and 223 ng/mL in the
  SC-vs-IV study.
* Axitinib protein binding is ">99 %"; 99 makes the derived unbound Cmax an upper bound
  (conservative for H1).
* Temozolomide dose fixed to 150 mg/m² (was "150 mg"); its 15 % binding is of total
  radioactivity, not parent alone.
* Docetaxel t½ 116 h is a terminal phase of a three-compartment model; one-compartment
  duration estimates built on it overstate time above a concentration.
* Crizotinib t½ 42 h is after single doses; CL/F falls at steady state.
* Cisplatin t½ 0.5 h added ("about 0.5 hour", parent drug).

## Resulting coverage (after sign-off)

| Drug | Cmax total (µM) | Cmax unbound (µM) | AUC (µM·h) | t½ (h) |
|---|---|---|---|---|
| axitinib | 0.072 | 0.0007 | – | – |
| bortezomib | 0.29 | 0.050 | – | – |
| cisplatin | – | – | – | 0.5 |
| crizotinib | – | – | – | 42 |
| docetaxel | – | – | – | 116 |
| nilotinib | 4.27 | 0.085 | 34.0 | 17 |
| paclitaxel | 4.27 | – | 17.6 | 20.2 |
| temozolomide | 38.6 | 32.8 | 121 | 1.8 |
| vorinostat | 1.2 | 0.35 | 6.0 | 2.0 |

Six of nine drugs would have a total Cmax and five an unbound Cmax. Cisplatin, crizotinib and
docetaxel still need a Cmax source outside these labels (e.g. the docetaxel and crizotinib
clinical pharmacology reviews, or published PK studies).
