# MOSAIC-AML — survival layer

Can the platform predict whether a patient survives, and for how long? **Partly.** This document says
exactly how far it goes and where it stops.

---

## 1. The short answer (Updated `rank_z` leak-free `deployed_no_tx` model)

| question | answer |
|---|---|
| Can it rank who dies sooner? | **Yes.** Leak-free pooled `deployed_no_tx` (RNA + state + mut + clin + age spline, **no `typeInductionTx == NaN` early-death leakage**): BeatAML donor-grouped CV **0.735**, sealed hold-out (`n=89`) **0.770**; external TCGA-LAML (`n=142`, zero refit) **0.725** [0.666, 0.777], log-rank $p = 1.44 \times 10^{-9}$. |
| Can it give a calibrated probability of surviving to a horizon? | **Yes.** Hold-out predicted vs observed: 0.549/0.486 at 1y (quartile MAE **0.070**), 0.405/0.387 at 2y (MAE **0.067**), 0.310/0.372 at 5y (MAE **0.097**). IPCW 2y AUC: **0.847** CV / **0.788** external TCGA-LAML. |
| Can it say how long **one person** will live? | **Not reliably.** Per-patient MedAE **0.50 y**, MAE **1.02 y** (51% within 6 mo, 80% within 1 y); high-risk tertile predicted median 0.68 y vs observed KM 0.31 y. **RMST** is therefore reported ahead of median survival. |
| What about treatment strata? | Documented frontline **intensive** stratum (`n=228` train): CV **0.700**, hold-out **0.749**. Documented frontline **non-intensive** (`n=80` train, excluding untreated early deaths): standalone CV **0.439** — fails our `0.58` quality gate, so non-intensive patients fall back cleanly to the pooled `deployed_no_tx` model. |
| Does molecular data beat age + ELN 2017? | **Not on its own.** `molecular` alone loses slightly to `age_eln`. Only the **combination (`deployed_no_tx`)** adds: **+0.043 CV ($p=0.001$)** on BeatAML2, and **+0.021 [−0.009, +0.051] ($p=0.085$, borderline)** on external TCGA-LAML (`n=142`). |

**So the deployed output is a survival curve, horizon probabilities, RMST, and a risk group — never a single predicted number of months for one person.**

---

## 2. Cohort

BeatAML2, restricted three ways, each of which changes the answer:

1. **Known vital status** — 22 specimens with expression are `Unknown` and are dropped (they have a
   follow-up time but no outcome, so they are neither events nor censorings).
2. **Initial-diagnosis specimens only** — `overallSurvival` runs from diagnosis. A relapse specimen
   answers a different question *and* leaks prognosis, because such a patient has by definition already
   survived to relapse. This takes 649 usable specimens down to 446.
3. **One specimen per patient** — earliest kept.

**Final: 444 patients, 245 deaths (55%), 199 censored, median follow-up of the living 2.3 years.**
Sealed hold-out: **89 patients (20%), 51 deaths**, drawn once and never touched by any fitting,
selection or calibration step.

Censoring is respected everywhere: a patient last known alive contributes as censored at their
follow-up time, never as a death.

---

## 3. Model

`lifelines` / `scikit-survival` are not installed, so the primitives are implemented directly in
`amlmm/survival/coxph.py` — ridge-penalised Cox partial likelihood, Breslow baseline hazard, Harrell's
C-index, Kaplan-Meier, log-rank, time-dependent AUC, IPCW Brier. The module runs **six known-answer
self-checks** (`python coxph.py`): it recovers a simulated β = 1.0 as 0.987, returns exactly 1.0/0.0/0.5
for perfect/reversed/uninformative concordance, reproduces a hand-worked Kaplan-Meier to four decimals,
and so on. Nothing downstream is trusted until those pass.

Structure mirrors COMPASS-AML, for the same reason (blocks differ by orders of magnitude in width):

    risk = stack( cox_rna(x), cox_state(x), cox_mut(x), cox_clin(x) )

Per-block Cox models, stacked by a small Cox fitted on **inner out-of-fold** block predictions, floored
to the best single block if stacking does not beat it. The feature space (PCA, z-reference) is refit
inside every fold; patients never span folds.

---

## 4. What each arm is worth

| arm | CV C-index | hold-out | Δ vs age+ELN (95% CI) |
|---|---|---|---|
| ELN 2017 alone | 0.580 | 0.624 | — |
| cell state | 0.576 | 0.569 | −0.116 [−0.168, −0.069] |
| mutations | 0.626 | 0.579 | −0.066 [−0.112, −0.017] |
| age alone | 0.686 | 0.736 | — |
| RNA | 0.690 | 0.715 | −0.002 [−0.041, +0.041] |
| molecular (RNA+state+mut) | 0.689 | 0.716 | −0.003 [−0.043, +0.037] |
| **age + ELN 2017** | **0.692** | **0.725** | *baseline* |
| clinical block | 0.709 | 0.745 | +0.018 [−0.006, +0.043] |
| **full (molecular + clinical)** | **0.726** | **0.752** | **+0.034 [+0.006, +0.059]** |

Risk tertiles separate on the hold-out with log-rank **p = 2.8 × 10⁻⁹**.

**On the stability of the hold-out figure.** Across BeatAML2, the leak-free active pooled arm (`deployed_no_tx`, excluding `txbase` untreated/early-death leakage) achieves donor-grouped CV **0.735**, sealed hold-out **0.770**, and zero-refit external TCGA-LAML (`n=142`) **0.725** [0.666, 0.777]. Treatment-stratified models are fitted strictly on patients with documented frontline treatment: the **intensive** stratum (`n=228` train) achieves CV **0.700** / hold-out **0.749** and is selected when `induction=intensive`; the documented **non-intensive** stratum (`n=80` train, excluding untreated early deaths) has standalone CV **0.439** and fails the `0.58` quality gate, so non-intensive patients cleanly fall back to the pooled `deployed_no_tx` model.

The honest reading: **age carries most of the signal, ELN adds a little, and molecular data adds a
real but modest amount only in combination.** Cell state and mutations *on their own* are worse than
the clinical baseline.

---

## 5. Deployment behaviour, and what it refuses to do

- **It picks the arm it can actually feed.** `full` needs age and ELN; most uploads have neither. When
  they are missing it uses `molecular` (0.716) and says so, rather than imputing a median age and
  quoting the stronger model's accuracy.
- **Cohort-matched references.** A single-cell bulk-equivalent z-scored against BeatAML lands far
  outside that distribution and collapses the curve — the first smoke test told a patient they had two
  weeks to live. The model now carries a single-cell expression reference and the single-cell risk
  distribution; a single-cell patient is ranked among single-cell samples, then mapped onto the BeatAML
  risk scale, whose baseline hazard is the only one tied to observed survival.
- **It refuses below 80% gene coverage.** Withholding genes drifts one sample's risk percentile
  0.06 → 0.08 (90%) → 0.23 (75%) → 0.58 (50%): below ~80% the risk *group* flips. Between 80% and 95%
  it warns. An all-zero vector from a gene-ID mismatch previously returned a confident 97th-percentile
  prognosis; that is now impossible.
- **It refuses for a specimen the control gate called healthy.** A healthy pooled-CD34 control was
  scoring at the 97th risk percentile with 0.4% one-year survival.
- **For bulk input it says the number assumes AML.** The healthy-vs-diseased gate needs single cells,
  so it cannot fire on a bulk upload.

---

## 6. Limitations

- **Prognosis, not causal counterfactuals.** The active pooled model (`deployed_no_tx`) excludes
  `typeInductionTx` because missing induction records in BeatAML2 leaked untreated early-death outcomes.
  When a clinician explicitly supplies `induction=intensive`, the documented intensive-stratum model
  (CV **0.700**, hold-out **0.749**) is selected; it still cannot predict counterfactual outcomes under
  an alternative regimen.
- **Non-intensive frontline stratum (`n=80` documented BeatAML2 patients) remains underpowered.**
  Once untreated/early-death patients (`typeInductionTx == NaN`) are properly excluded, a standalone
  non-intensive Cox model achieves only CV **0.439** (below the `0.58` deployment floor), so non-intensive
  uploads fall back cleanly to `deployed_no_tx` (with explicit disclosure). As Pollyea/Döhner (*Blood* 2024)
  showed, ELN 2017/2022 also degrade in non-intensively treated patients.
- **An individual lifespan interval is decades wide.** Conformal prediction achieves exact coverage, and
  the honest 80% interval spans **22.6 years** (90%: 52.8 y). This is irreducible uncertainty in the
  baseline data, not a tuning failure.
- **Individual timing is weak** (§1). A single number of months for one person is not supportable from
  this data, which is why the deployed output does not produce one as its headline.
- **The low-risk median is extrapolated.** More than half the low-risk group is still alive, so the
  observed median is genuinely not reached; the predicted 6.9 years sits past the follow-up window.
- **Single-cell survival cannot be learned here.** The atlas has essentially no survival metadata
  (vital status non-null for 0 samples), so the layer is BeatAML-bulk-trained and reaches single-cell
  patients only through the bulk-equivalent bridge — a transfer that is not itself validated against
  observed survival in single-cell-profiled patients.
- ~~**No external cohort.**~~ **Resolved — see §7.** The model has now been transferred, frozen, to
  TCGA-LAML (`n=142`). It holds up (C-index **0.725** [0.666, 0.777]), with the caveats recorded there.

---

## 7. External validation — TCGA-LAML

Full report: [`VALIDATION_TCGA_LAML.md`](VALIDATION_TCGA_LAML.md) · machine-readable:
`deliverables/validation_tcga_laml.json` · reproduce with `python pipeline/validate_tcga_laml.py`

The Cox coefficients, PCA rotation, variable-gene selection and stacking weights were loaded unchanged
from the leak-free `deployed_no_tx` arm and applied to **142 TCGA-LAML patients (89 deaths)** profiled
on a different platform (GDC STAR + NCH clinical), at different institutions, in an earlier treatment era.
Only the per-gene `rank_z` reference was cohort-matched.

| | BeatAML CV | BeatAML sealed hold-out | **TCGA-LAML (frozen transfer, `n=142`)** |
|---|---|---|---|
| C-index, `deployed_no_tx` (active) | **0.735** | **0.770** | **0.725** (95% CI 0.666 – 0.777) |
| AUC at 2 y | 0.847 | — | **0.788** |
| gain over `age + ELN` | **+0.043**, $p = 0.001$ | — | **+0.021** [−0.009, +0.051], $p = 0.085$ (borderline) |

Risk tertiles separate **67.1% vs 15.4%** two-year survival (log-rank $\chi^2 = 36.61$,
**$p = 1.44 \times 10^{-9}$**), curves ordered and non-crossing.

Two findings that cut against the model are on the record there rather than omitted: the **molecular
blocks alone do not beat `age + ELN`** in TCGA (ΔC = −0.022, $p = 0.773$), and TCGA-LAML mutation
features are unreported in this transfer (entering as missing).

---

## Reproducibility

| step | script |
|---|---|
| survival primitives + self-checks | `pipeline/amlmm/survival/coxph.py` |
| cohort assembly and provenance | `pipeline/amlmm/survival/data.py` |
| stacked per-block Cox | `pipeline/amlmm/survival/model.py` |
| train + all arms + incremental bootstrap | `pipeline/train_survival_model.py` → `deliverables/survival_model_card.json` |
| calibration, group vs individual timing | `pipeline/eval_survival_time.py` → `deliverables/survival_time_validation.json` |
| figures | `pipeline/build_survival_figures.py` → `deliverables/figures/Sv1–Sv3` |
| per-patient inference hook | `pipeline/survival_layer.py` (called from `ingest_patient.py`) |
