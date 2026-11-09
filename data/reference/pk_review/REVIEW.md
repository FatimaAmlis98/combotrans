# PK review package — DRAFT, UNREVIEWED

Generated 2026-11-09 by `combotrans pk review-package`. **ComboTrans does not read these files.**

For each row in `pk_curated_DRAFT.csv`:

1. Open the `source_url` and find the sentence quoted in `notes`.
2. Check the value is the point estimate (not a CI bound, fold change or fed-state value).
3. Fill `population`, `route`, `dosing_interval_h` and `regimen` from the label.
4. Confirm the parameter refers to the parent drug, not a metabolite or salt, and to the
   formulation relevant to the experiments (e.g. albumin-bound vs conventional paclitaxel).
5. Delete `curation_status` and the "DRAFT" note, then copy the row to
   `data/reference/pk_curated.csv`.

For `drugs_DRAFT.csv`: confirm the PubChem compound is the parent drug the label values refer
to (rows flagged `review_flag` match several compounds), then copy into
`data/reference/drugs.csv`.

| Drug | Draft rows | Parameters missing | Notes |
|---|---|---|---|
| axitinib | 3 | half_life | - |
| bortezomib | 1 | auc_total, half_life, protein_binding_percent | - |
| cisplatin | 1 | cmax_total, auc_total, half_life | - |
| crizotinib | 2 | cmax_total, auc_total | No openFDA label for 'crizotinib'; used DailyMed SPL documents.; Label 893c7747-7aa3-4660-a863-d89ded906ad7 has no pharmacokinetics section. |
| docetaxel | 2 | cmax_total, auc_total | - |
| nilotinib | 4 | - | - |
| paclitaxel | 1 | cmax_total, auc_total, half_life | - |
| temozolomide | 4 | - | - |
| vorinostat | 4 | - | - |
