# External validation — TCGA-LAML (`rank_z`, leak-free `deployed_no_tx`)

Every BeatAML2 survival number came from one cohort, one sequencing pipeline, and one set of clinical
conventions. Patient-grouped CV and a sealed hold-out protect against learning a *patient*; neither
protects against learning a *cohort*. This zero-refit external validation separates the two.

    reproduce with:  python pipeline/validate_tcga_laml.py

| | |
|---|---|
| cohort | TCGA-LAML (GDC STAR + NCH clinical, zero model refit, `rank_z`) |
| patients scored | **142** |
| events | **89 deaths**, **53 censored** |
| follow-up | median **0.916 y**, maximum **7.833 y** |
| gene overlap | **14,237 / 14,237** (**100.0%**) |
| machine-readable source | `deliverables/validation_tcga_laml.json` |

## What was frozen and what was not

Loaded unchanged from `pipeline/survival_model.pkl`: **the Cox coefficients, the PCA rotation, the
variable-gene selection, and the stacking weights.** No refitting and no recalibration against TCGA
outcomes.

Refit on TCGA: **the per-gene cohort z-reference (`mean/sd` on within-sample rank-probit) only.**

## Result (`n = 142`, zero model refit)

| arm | blocks | C-index | 95% CI | AUC 1 y | AUC 2 y | AUC 5 y |
|---|---|---|---|---|---|---|
| **`deployed_no_tx` (active)** | `rna+state+mut+clin+age_spline` | **0.7246** | 0.6665 – 0.7771 | **0.7549** | **0.7881** | **0.8509** |
| `deployed` (legacy with `txbase`) | `rna+state+mut+clin+age_spline+txbase` | 0.7206 | 0.6628 – 0.7737 | 0.7523 | 0.7848 | 0.8507 |
| `full` | `rna+state+mut+clin` | 0.7042 | 0.6430 – 0.7613 | 0.7337 | 0.7699 | 0.8355 |
| `age_eln` (clinical baseline) | `age + ELN` | 0.7032 | 0.6410 – 0.7593 | 0.7364 | 0.7636 | 0.8901 |
| `clin` | `clin` | 0.6845 | 0.6211 – 0.7442 | 0.7143 | 0.7467 | 0.8416 |
| `molecular` | `rna+state+mut` | 0.6811 | 0.6197 – 0.7397 | 0.7001 | 0.7347 | 0.7378 |

**Unseen 4th-cohort Multi-Cohort Universal OS (`clinical_response_model.pkl`, zero refit on TCGA):**
- `expr_only` C-index: **0.6760** [0.6114, 0.7376]
- `expr + age` C-index: **0.7235** [0.6664, 0.7745]

**Gain over `age + ELN`**, bootstrapped over patients:

| arm | ΔC | 95% CI | One-sided p |
|---|---|---|---|
| **`deployed_no_tx`** | **+0.0211** | −0.0092 – +0.0512 | **0.085** (borderline) |
| `deployed` | +0.0172 | −0.0153 – +0.0483 | 0.139 |
| `full` | +0.0008 | −0.0335 – +0.0345 | 0.485 |
| `molecular` | −0.0218 | −0.0810 – +0.0384 | 0.773 |

**Risk tertiles (`deployed_no_tx`):**

| group | n | deaths | 2-y survival | median survival |
|---|---|---|---|---|
| low | 47 | 18 | **67.1%** | 4.67 y |
| intermediate | 47 | 29 | 36.7% | 1.34 y |
| high | 48 | 42 | **15.4%** | 0.50 y |

Log-rank low vs high: $\chi^2 = 36.61$, **$p = 1.44 \times 10^{-9}$**.

## Reading it honestly

1. **Strong overall generalization**: `deployed_no_tx` achieves **C = 0.7246** [0.6665, 0.7771] and
   2-year AUC **0.7881** on unseen TCGA-LAML without refitting any model weight, separating low- vs
   high-risk tertiles by >51 percentage points at 2 years (67.1% vs 15.4%, $p = 1.44 \times 10^{-9}$).
2. **Molecular features alone do not beat `age + ELN`** (ΔC = −0.0218, $p = 0.773$). The gain comes
   from combining expression/state with clinical covariates + age spline (`+0.0211`, one-sided
   $p = 0.085$ — consistent with BeatAML2's statistically significant `+0.043, p = 0.001`, though
   borderline at `n = 142` because TCGA mutation features are unreported here).
3. **Why `deployed_no_tx` replaced `deployed`**: In BeatAML2, `typeInductionTx == NaN` largely marked
   untreated/early-death patients (post-diagnosis clinical outcome leakage). Removing `txbase` eliminated
   that leak and actually *improved* external TCGA C-index (`0.7206 -> 0.7246`).
