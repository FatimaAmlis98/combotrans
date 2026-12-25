# The pair intersection, computed before the toxicity curation

Validation protocol Addendum J §3 puts one step ahead of the clinical-toxicity curation: the
intersection of the candidate pair list with the two screens, reported as an output. The
reason is stated there — *a toxicity list whose pairs are not in the screens validates
nothing* — and the purpose is to direct curation effort without seeing a single synergy
score. This document reports that run.

Script: `scripts/run_toxicity_intersection.py`. Outputs: `validation/results/toxicity_intersection/`.
Inputs: the NCI-ALMANAC source file `ComboDrugGrowth_Nov2017.csv`, its compound-name file,
`drugcombs_scored.csv`, the candidate list `data/reference/toxicity_candidate_pairs.csv` and
the name map `data/reference/screen_drug_name_map.csv`. All five are hashed into
`toxicity_intersection.json`.

**Nothing in this run read a score.** Only `NSC1`, `NSC2`, `PANEL`, `CELLNAME` from the
ALMANAC file and `ID`, `Drug1`, `Drug2`, `Cell line` from the scored file are loaded. No
synergy value, no breadth fraction and no breadth status exists at this date, so Addendum J
§5's ordering rule holds: nothing here could have been informed by a result.

## 1. The scoreable universe of each screen

| | NCI-ALMANAC (panel-level breadth) | O'Neil (cell-line-level breadth) |
|---|---|---|
| Unordered drug pairs | **5,242** | **583** |
| Distinct drugs | 104 | 38 |
| Units per pair | 9 tissue panels | 39 cell lines |
| Pairs covering every unit | 5,219 of 5,242 | 583 of 583 |
| Pairs below Addendum I's 4-unit floor | 2 | 0 |

This is the ceiling: no pair outside these two lists can be labelled under the standard at
all, whatever the sources say, because breadth cannot be computed for it. Within the lists,
coverage is not the constraint — 5,219 ALMANAC pairs are screened in all nine panels and
every O'Neil pair in all 39 lines, so Addendum I's `insufficient` gate will remove almost
nothing on coverage grounds. Whether the endpoint is estimable therefore turns entirely on
how many of these pairs the curation can label, not on how well they are screened.

### A correction to Addendum I's descriptive counts

Addendum I describes the DrugCombDB ALMANAC slice as "IDs ≥ 132,369: 41,973 unordered pairs
over 92 cell-line labels". That range has no upper bound and so also sweeps in the ≥ 443,973
"OTHER" DrugCombDB studies, which Addendum F had already separated out. Reproduced here, the
open-ended slice gives **38,768 pairs over 5,159 drug names and 92 cell-line labels** (the
residual difference from 41,973 is name normalisation; Addendum I's figure was computed
without `normalize_name`). Bounded to Addendum F's actual ALMANAC range, 132,369–443,972, the
same file gives **5,142 pairs over 103 drug names, 60 cell lines and 311,604 blocks** — which
agrees with the NCI source file's 5,242 pairs over 104 drugs, as it should.

Nothing in Addendum I's cut-offs depends on this: the cut-offs were fixed on expressibility
and asymmetric risk, and no pair count enters them. It is a wrong descriptive sentence, not a
wrong threshold, and it is recorded rather than quietly fixed. **The ALMANAC breadth
quantity is computed on the NCI source file**, which is the only one of the two that carries
`PANEL`.

## 2. The candidate list, and what it covers

Addendum J §3 step 1 says to build the candidate list "from the four sources' drug
vocabularies". Three of the four — FDA labels (T1), ClinicalTrials.gov termination records
(T2) and phase I dose-reduction reports (T4) — have open-ended vocabularies: any pair of
drugs given together in humans can in principle appear in one, and enumerating them *is* the
record retrieval that Addendum J §5 places inside the curation. They are therefore not
enumerated here, and the universe of §1 is reported in their place as the ceiling they can
draw from.

The fourth source, T3, is enumerable today and is enumerated in full: the combinations named
in Table 1 of Meyer CT *et al.*, *Med* 2026;7(5):101103
([doi:10.1016/j.medj.2026.101103](https://doi.org/10.1016/j.medj.2026.101103), PMID
42054999), retrieved 2026-12-23 from PubMed Central (PMC13278385). Table 2 of the same paper,
which lists combinations in routine clinical use, supplies candidates for the §4 negative set
on criterion N1 only — N2 and N3 are not assessed here. Every row carries its verbatim quote
and `curation_status = draft_unreviewed`; no row of this file is a curated positive or
negative.

### Counts (Addendum J §3 step 3)

| Candidate set | Candidates | Resolvable to a drug pair | Scoreable in ALMANAC | Scoreable in O'Neil |
|---|---|---|---|---|
| Positive (T3, criterion C) | 8 | 5 | **0** | **2** |
| Negative, N1 candidates | 7 | 7 | **3** | **0** |
| Excluded (named but inadmissible) | 1 | 1 | 0 | 1 |

The two scoreable O'Neil positives are **niraparib + temozolomide** and **MK-8776 +
gemcitabine**; the paper itself places both in the O'Neil screen. The three scoreable ALMANAC
N1 candidates are **cisplatin + amifostine**, **doxorubicin + dexrazoxane** and **etoposide +
cisplatin**. Every candidate that is not scoreable is listed with its source in
`candidates_not_scoreable.csv`, as §3 step 4 requires; none is discarded.

Three Table 1 rows name a drug class and no drug pair at all — MEK inhibitor + HER-family
inhibitor, MEK inhibitor + PI3K pathway inhibitor, pan-RAF inhibitor + MEK inhibitor. They
are carried unresolved. Resolving them means following the paper's cited phase I reports,
which is tier T4 work and belongs to the curation.

### One pair deliberately excluded

Adavosertib + MK-8776 is **not** a criterion-C positive and is recorded as excluded with its
reason. The paper predicts that it will fail clinical trials for toxicity; it does not report
that it has. It is listed because it is the most synergistic pair in O'Neil by Bliss and is
therefore the single pair most likely to be admitted on a misreading — which would put the
most-synergistic pair into the positive set on the strength of a prediction, and manufacture
exactly the association the endpoint is meant to test.

## 3. Is the toxicity endpoint estimable?

Addendum J §6 fixes the rule in advance: each screen needs **at least 10 positive and 10
negative scoreable pairs** with a non-`insufficient` breadth status, or the endpoints are
reported as not estimable for that screen.

What this run settles, and what it does not:

* **It does not fire the rule.** T1, T2 and T4 are not enumerated, so the positive and
  negative sets are not yet counted. §3 cannot declare the endpoint not estimable, and does
  not.
* **It bounds the T3 contribution from above, and the bound is small.** The anchor cases that
  are in the positive set by construction contribute **2 pairs in O'Neil and 0 in ALMANAC**.
  Everything else must come from the record retrieval.
* **The two screens fail in opposite directions.** ALMANAC can reach the negative set but not
  the T3 positives; O'Neil the reverse. ALMANAC's vocabulary is 104 approved cytotoxics and
  older targeted agents — well stocked with routine co-administrations, poorly stocked with
  the modern targeted pairs whose combination toxicity is documented. O'Neil's 38 drugs
  include the two anchor positives but no supportive-care agent, so a negative set built on
  N1 "routine co-administration" has little to draw on there.
* **A third of O'Neil cannot meet criterion B at all.** Six of the 38 O'Neil drugs are named
  only by a development code with no INN (L-778123, MK-2206, MK-4541, MK-5108, MK-8776,
  MRK-003). A drug with no INN has no FDA label, so none of the **207 of 583** pairs
  containing one can satisfy criterion B. This is a floor on T1-ineligible pairs, not a count
  of unapproved drugs: adavosertib, veliparib, dactolisib, mirdametinib and ridaforolimus
  have INNs and are also unapproved.

**Honest reading.** Addendum J §9 warned that "both sets are small and will stay small" and
that the not-estimable rule is "likely enough to be worth stating as a probable outcome
rather than a safeguard". This run is consistent with that warning and strengthens it: the
enumerable part of the positive set is 2 pairs on one screen and 0 on the other, against a
requirement of 10 per screen, and the two screens' vocabularies are stocked for opposite
halves of the standard. For the endpoint to be estimable on O'Neil, T1/T2/T4 retrieval would
have to find 8 further documented dose-limiting positives and 10 negatives inside 583 pairs
of 38 drugs, 16 of which never reached approval. For ALMANAC it would have to find 10
positives inside 5,242 pairs of drugs that are mostly pre-2010 cytotoxics given together as a
matter of routine — which is the population Addendum J §8 says the *loose* criterion would
have swallowed whole and the *strict* criterion is designed to exclude.

Neither outcome is decided here, and the curation is what decides it. But on this evidence
the not-estimable outcome is the one to plan for, and Addendum J's instruction stands: it is
to be reported plainly, not rescued by loosening the criteria.

## 4. Limitations of this run

1. **Only one of the four sources is enumerated.** The candidate counts are a lower bound on
   candidates and say nothing about what T1, T2 and T4 retrieval will find. The universe
   counts of §1 are the only complete numbers here.
2. **The T3 enumeration is one reader's reading of one table**, by the same single curator
   Addendum J §5 names, with no second reader. The verbatim quotes are committed so the calls
   can be checked without repeating the search.
3. **Two Table 1 rows are tagged as needing re-checking in curation.** The O6-benzylguanine +
   temozolomide row's clinical observation names only BCNU, and the Chk1i + gemcitabine row's
   clinical statement is class-level while only its preclinical column names MK-8776. Both
   are carried as candidates with the discrepancy recorded, not resolved here.
4. **Resolution is exact-match only.** `normalize_name` does no fuzzy matching, and every
   salt, spelling variant and development code that had to collapse is in a committed map
   with its basis. A candidate drug missing from that map resolves to nothing and is reported
   as non-scoreable — the error direction is to under-count scoreable pairs, never to
   over-count them.
5. **Coverage is not a tested unit.** §1 counts the panels and cell lines each pair appears
   in. Whether a unit yields an estimable synergy value, which is what Addendum I's
   `insufficient` rule actually tests, is not known until the breadth run.
6. **The negative-set candidates are N1 only.** None has been checked against N2 (no
   criterion A–D met, on the same four sources, searched with the same effort) or N3 (a
   completed trial reporting safety outcomes). The ALMANAC count of 3 is an upper bound on
   those three pairs' admissibility, not an assertion that they are negatives.
