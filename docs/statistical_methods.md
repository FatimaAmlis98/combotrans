# Statistical and pharmacological methods

Notation: inhibition *E* ∈ [0, 1] (0 = vehicle, 1 = complete inhibition), concentrations in
µM. Synergy scores are reported in **percentage points** (pp): 100 × (observed − expected).

## 1. Response normalisation

| Input `response_type` | Conversion |
|---|---|
| inhibition_fraction | E = r |
| inhibition_percent | E = r / 100 |
| viability_fraction | E = 1 − r |
| viability_percent | E = 1 − r / 100 |
| nci_percent_growth | E = 1 − PG / 100 (PG < 0 = net kill ⇒ E > 1) |

The original value is retained (`response_original`). The type must be stated — it is never
guessed.

## 2. Dose-response model (4PL)

**Definition.** E(x) = bottom + (top − bottom) / (1 + (EC50 / x)^h).
**Fitting.** Non-linear least squares (SciPy TRF, bounded), log10(EC50) parameterisation,
multi-start; bottom fixed at 0 for vehicle-normalised monotherapy data.
**Outputs.** Parameters, Jacobian-based SEs, R², RMSE, AIC, EC50-in-range flag, absolute
IC50 with censoring qualifier (`=`, `>`, `<`, `undefined`).
**Failure conditions.** < 3 distinct positive doses or fewer points than free parameters;
no convergence; R² < 0.80 marks the fit *unacceptable* for Loewe/ZIP/SI.
**Limitations.** Assumes monotone sigmoidal response; biphasic or hormetic responses are
misfit. SEs are asymptotic.

## 3. Synergy reference models

Where this section follows a SynergyFinder convention, the tool referred to is SynergyFinder
(Ianevski *et al.* *Bioinformatics* 2017;33(15):2413–2415, doi:10.1093/bioinformatics/btx162)
and SynergyFinder 2.0 (Ianevski *et al.* *Nucleic Acids Res* 2020;48(W1):W488–W493,
doi:10.1093/nar/gkaa216). Both have published corrections
(doi:10.1093/bioinformatics/btaa102 and doi:10.1093/nar/gkac552); the full citations with
their corrections are in
[scientific methodology §8](scientific_methodology.md#8-related-work-and-positioning).

### Bliss independence
E_AB = E_A + E_B − E_A·E_B using *observed* monotherapy responses at the tested doses.
*Interpretation:* drugs act through probabilistically independent mechanisms.
*Inputs:* monotherapy responses at the combination doses. *Failure:* missing monotherapy.
*Limitation:* E must be a probability; values outside [0,1] are clipped (count reported).
Reference: Bliss 1939, Ann Appl Biol 26:585–615.

### Highest single agent (HSA)
E_HSA = max(E_A, E_B). Least stringent; measures combination *benefit*, not interaction.
Reference: Berenbaum 1989, Pharmacol Rev 41:93–141.

### Loewe additivity
Expected y solves a / C_A(y) + b / C_B(y) = 1, where C_X is the inverted fitted monotherapy
curve. g(y) is strictly decreasing on (0, min(top_A, top_B)); Brent's method finds the root.
*Failure:* if g at the lower Emax is still positive the additive expectation exceeds the
weaker drug's maximal effect — the cell is reported as **undefined** (not replaced by another
model). *Validation:* sham combination (drug with itself) gives ≈ 0.
References: Loewe 1953, Arzneimittelforschung 3:285–290; Greco et al. 1995, Pharmacol Rev
47:331–385.

### Zero interaction potency (ZIP)
Expected y_ZIP = ŷ_A + ŷ_B − ŷ_A ŷ_B from fitted monotherapy curves. Observed potency
shift: for each fixed dose of one drug, the other drug's response is fitted with the lower
asymptote fixed at the first drug's fitted effect (upper asymptote free, as in
SynergyFinder; fixed at 1 in the original paper — selectable). δ = average of the two
directional fits − y_ZIP. *Validation:* exact Bliss-null surfaces give δ ≈ 0; a
potency-shift surface gives δ > 0. Not bit-identical with SynergyFinder (different
optimiser/starting values). Reference: Yadav et al. 2015, Comput Struct Biotechnol J
13:504–513.

### Summary and disagreement
Matrix summaries are means over combination cells (SynergyFinder convention) plus maxima
and their location. Metrics are compared cell-wise (synergy > +5 pp, antagonism < −5 pp),
with Spearman correlations and explanations of disagreement. **Metrics are never
averaged** because their null hypotheses differ.

### Efficacy vs synergy
Efficacy status combines absolute activity (max observed combination inhibition ≥ 0.5) with
synergy (mean Bliss, Loewe or ZIP > 10 pp; SynergyFinder's suggested threshold). The four
outcomes keep "active but additive" and "synergistic but weak" distinct.

## 4. Uncertainty

Percentile bootstrap over **biological replicates** (whole replicate matrices resampled;
technical replicates averaged first). Monotherapy and directional fits are refitted in
each resample, propagating curve uncertainty into Loewe/ZIP. Not computed with < 2
biological replicates; with < 5 replicates a warning states that percentile intervals are
coarse and may under-cover. Default 1000 resamples (Bliss/HSA), ≤ 200 for curve-based
methods; seed fixed (20261103).

## 5. Quality control

| Check | Method | Default threshold |
|---|---|---|
| Replicate variability | CV of viability across biological replicates per dose cell | warn 20 %, critical 40 % |
| Replicate agreement | mean pairwise Pearson r across dose cells | < 0.80 |
| Outliers | modified z = 0.6745 (x − median)/MAD within a dose cell (n ≥ 3) | \|z\| > 3.5 (Iglewicz & Hoaglin 1993) |
| Controls | vehicle mean \|E\| ; positive mean E ; Z′ = 1 − 3(σp+σn)/\|μp−μn\| | 0.10 ; 0.80 ; 0.5 (Zhang et al. 1999) |
| Batch effects | Kruskal–Wallis on dose-adjusted residuals (residual from cell median) | p < 0.01 and median-residual range ≥ 0.10 |
| Dose matrix | design class, completeness, log-spacing CV, monotherapy points | completeness 0.8; ≥ 4 doses per drug for curves |

All thresholds are heuristics stored in `configs/quality_rules.yaml`; outliers are flagged,
never removed.

## 6. Exposure compatibility

* Unit conversion: c[µM] = c[ng/mL] / MW (MW required; never assumed).
* Unbound: Cu = C_total × fu, fu = 1 − PPB/100; only for plasma/serum inputs; caveats when
  sources or populations differ; binding assumed concentration-independent.
* Exposure ratio per drug = effective concentration / human reference (unbound Cmax
  preferred, else total). A cell's *limiting ratio* is the larger of the two drugs'.
* Rules: no Cmax ⇒ insufficient; limiting ratio > 10 ⇒ suggests incompatibility (valid with
  total Cmax since Cu ≤ C_total); both unbound and ≤ 1 ⇒ supports compatibility; otherwise
  context dependent.
* Duration context: one-compartment steady-state time above concentration
  t = ln(Cmax,ss / C*) / k, k = ln2 / t½, bounded to [0, τ]; or observed profile with linear
  interpolation. Compatibility is downgraded if the concentration is sustained for < 50 % of
  τ. Assumptions: linear PK, mono-exponential decline, absorption ignored.
* Supplementary: in-vitro AUC (C × duration) vs human AUC accumulated over the same time.

## 7. Selectivity

SI = IC50_normal / IC50_cancer, refused if assays, response types or durations (> 24 h
apart) differ or a fit is poor; bounds reported when an IC50 is censored. Combination
selectivity: Δ = E_cancer − E_normal over shared combination cells; Δ_eff over
cancer-effective cells (E_cancer ≥ 0.5). Δ_eff ≥ 0.20 selective; < 0.10 not selective;
otherwise context dependent. Bootstrap CI over replicates of both models.

## 8. Reproducibility and meta-analysis

Study effect = mean Bliss synergy (pp) with bootstrap SE. Independence links: same study,
derived dataset (linked to one source experiment), shared parent, identical measurement
fingerprint, same publication; connected components = independent units. Unit effect =
inverse-variance mean of member experiments.

Random effects: w = 1/v; Q = Σw(y − μ_FE)²; τ²_DL = max(0, (Q − (k−1)) / (Σw − Σw²/Σw));
μ_RE = Σw*y / Σw*, w* = 1/(v + τ²); I² = max(0, (Q − (k−1))/Q). CI: HKSJ
(t_{k−1} × √(Σw*(y−μ)²/((k−1)Σw*))) by default; Wald optional; prediction interval for k ≥ 3.
Validated against `statsmodels.stats.meta_analysis` (identical to 1e-8). References:
DerSimonian & Laird 1986, Control Clin Trials 7:177–188; Hartung & Knapp 2001, Stat Med
20:3875–3889; Sidik & Jonkman 2002, Stat Med 21:3153–3159; Higgins & Thompson 2002, Stat Med
21:1539–1558; IntHout et al. 2014, BMC Med Res Methodol 14:25.

Classification: one unit ⇒ single study; opposite significant directions or synergy vs
antagonism ⇒ contradictory; majority direction in ≥ 75 % of units and pooled CI excluding 0
in that direction ⇒ reproduced; else partially reproduced. Schedules are never pooled.

## 9. Multiple testing

ComboTrans reports estimates with intervals per combination and does not perform
screen-wide significance testing; no p-value is used for classification. Users ranking
many combinations should treat CI-based statements as per-combination and account for
multiplicity in any downstream hypothesis testing.
