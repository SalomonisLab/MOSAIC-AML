# External validation — TCGA-LAML (`rank_z`, leak-free `deployed_no_tx`)

Every BeatAML2 survival number came from one cohort, one sequencing pipeline, and one set of clinical
conventions. Patient-grouped CV and a sealed hold-out protect against learning a *patient*; neither
protects against learning a *cohort*. This external validation, run with every model weight frozen,
separates the two. It reports two normalization regimes, labeled in each table: zero refit (the
per-gene reference frozen from BeatAML2, the regime the desktop app uses) and transductive (the
per-gene reference refit on the TCGA cohort).

    reproduce with:  python pipeline/validate_tcga_laml.py

| | |
|---|---|
| cohort | TCGA-LAML (GDC STAR + NCH clinical, model weights frozen, `rank_z`) |
| patients scored | **142** |
| events | **89 deaths**, **53 censored** |
| follow-up | median **0.916 y**, maximum **7.833 y** |
| gene overlap | **14,237 / 14,237** (**100.0%**) |
| machine-readable source | `deliverables/validation_tcga_laml.json` |

## What was frozen and what was not

Loaded unchanged from `pipeline/survival_model.pkl`: **the Cox coefficients, the PCA rotation, the
variable-gene selection, and the stacking weights.** No refitting and no recalibration against TCGA
outcomes.

Refit on TCGA in the transductive arms only: **the per-gene cohort z-reference (`mean/sd` on
within-sample rank-probit).** The zero-refit arms fit nothing on TCGA. Source keys in
`validation_tcga_laml.json`: `true_n1_zero_refit_arms` and `true_n1_zero_refit_gain_over_age_eln`
(zero refit); `arms` and `gain_over_age_eln` (transductive, `cohort_z_matched_transductive`).

## Result, zero refit (`n = 142`, per-gene reference frozen from BeatAML2)

| arm | blocks | C-index | 95% CI | AUC 1 y | AUC 2 y | AUC 5 y |
|---|---|---|---|---|---|---|
| **`deployed_no_tx` (active)** | `rna+state+mut+clin+age_spline` | **0.7331** | 0.6773 – 0.7829 | 0.7652 | 0.8003 | 0.8700 |
| `deployed` (legacy with `txbase`) | `rna+state+mut+clin+age_spline+txbase` | 0.7329 | 0.6766 – 0.7840 | 0.7640 | 0.7999 | 0.8733 |
| `full` | `rna+state+mut+clin` | 0.7145 | 0.6539 – 0.7703 | 0.7453 | 0.7799 | 0.8470 |
| `molecular` | `rna+state+mut` | 0.7042 | 0.6455 – 0.7576 | 0.7205 | 0.7590 | 0.7863 |
| `age_eln` (clinical baseline) | `age + ELN` | 0.7032 | 0.6410 – 0.7593 | 0.7364 | 0.7636 | 0.8901 |
| `clin` | `clin` | 0.6845 | 0.6211 – 0.7442 | 0.7143 | 0.7467 | 0.8416 |

**Gain over `age + ELN`, zero refit**, bootstrapped over patients:

| arm | ΔC | 95% CI | One-sided p |
|---|---|---|---|
| `deployed_no_tx` | +0.0295 | −0.0010 – +0.0595 | 0.029 |
| `deployed` | +0.0294 | −0.0022 – +0.0602 | 0.0355 |
| `full` | +0.0110 | −0.0225 – +0.0441 | 0.2555 |
| `molecular` | +0.0012 | −0.0610 – +0.0650 | 0.486 |

Every interval in this table includes zero, so a gain over `age + ELN` is not established in this
cohort. The one-sided p of 0.029 for `deployed_no_tx` corresponds to a two-sided p of about 0.058
(2 × 0.029, derived, not stored), which agrees with an interval that includes zero.

## Result, transductive (`n = 142`, per-gene reference refit on TCGA)

| arm | blocks | C-index | 95% CI | AUC 1 y | AUC 2 y | AUC 5 y |
|---|---|---|---|---|---|---|
| **`deployed_no_tx` (active)** | `rna+state+mut+clin+age_spline` | **0.7246** | 0.6665 – 0.7771 | **0.7549** | **0.7881** | **0.8509** |
| `deployed` (legacy with `txbase`) | `rna+state+mut+clin+age_spline+txbase` | 0.7206 | 0.6628 – 0.7737 | 0.7523 | 0.7848 | 0.8507 |
| `full` | `rna+state+mut+clin` | 0.7042 | 0.6430 – 0.7613 | 0.7337 | 0.7699 | 0.8355 |
| `age_eln` (clinical baseline) | `age + ELN` | 0.7032 | 0.6410 – 0.7593 | 0.7364 | 0.7636 | 0.8901 |
| `clin` | `clin` | 0.6845 | 0.6211 – 0.7442 | 0.7143 | 0.7467 | 0.8416 |
| `molecular` | `rna+state+mut` | 0.6811 | 0.6197 – 0.7397 | 0.7001 | 0.7347 | 0.7378 |

**Unseen 4th-cohort Multi-Cohort Universal OS (`clinical_response_model.pkl`, no model refit on TCGA; the
result file does not record which normalization regime was used):**
- `expr_only` C-index: **0.6760** [0.6114, 0.7376]
- `expr + age` C-index: **0.7235** [0.6664, 0.7745]

**Gain over `age + ELN`, transductive**, bootstrapped over patients:

| arm | ΔC | 95% CI | One-sided p |
|---|---|---|---|
| **`deployed_no_tx`** | **+0.0211** | −0.0092 – +0.0512 | **0.085** |
| `deployed` | +0.0172 | −0.0153 – +0.0483 | 0.139 |
| `full` | +0.0008 | −0.0335 – +0.0345 | 0.485 |
| `molecular` | −0.0218 | −0.0810 – +0.0384 | 0.773 |

**Risk tertiles (`deployed_no_tx`, transductive arm; no tertile table is stored for the zero-refit arm):**

| group | n | deaths | 2-y survival | median survival |
|---|---|---|---|---|
| low | 47 | 18 | **67.1%** | 4.67 y |
| intermediate | 47 | 29 | 36.7% | 1.34 y |
| high | 48 | 42 | **15.4%** | 0.50 y |

Log-rank low vs high: $\chi^2 = 36.61$, **$p = 1.44 \times 10^{-9}$**.

## Reading it honestly

1. **Discrimination on an unseen cohort**: with every model weight frozen and the BeatAML2 per-gene
   reference frozen (zero refit), `deployed_no_tx` gives **C = 0.7331** [0.6773, 0.7829] and 2-year AUC
   **0.8003**. With the per-gene reference refit on TCGA (transductive) it gives **C = 0.7246**
   [0.6665, 0.7771] and 2-year AUC **0.7881**. In the transductive arm the risk tertiles differ by 51.7
   percentage points in 2-year survival (67.1% vs 15.4%, log-rank $p = 1.44 \times 10^{-9}$).
2. **Gain over `age + ELN` is not established.** Zero refit: ΔC = +0.0295, 95% CI −0.0010 to +0.0595,
   one-sided $p = 0.029$; the interval includes zero. Transductive: ΔC = +0.0211, 95% CI −0.0092 to
   +0.0512, one-sided $p = 0.085$. Molecular features alone are not above `age + ELN` in either regime
   (zero refit ΔC = +0.0012, transductive ΔC = −0.0218, $p = 0.773$). For comparison, the BeatAML2
   donor-grouped CV gain is +0.043 (95% CI 0.016 to 0.069, `n = 355`). The saved results do not test why
   the TCGA gain is smaller.
3. **Why `deployed_no_tx` replaced `deployed`**: In BeatAML2, `typeInductionTx == NaN` largely marked
   untreated/early-death patients (post-diagnosis clinical outcome leakage). Removing `txbase` removed
   that leak. The external TCGA C-index changed by +0.0040 in the transductive arm (0.7206 to 0.7246) and
   by +0.0002 in the zero-refit arm (0.7329 to 0.7331); both changes are far smaller than the confidence
   interval width (about 0.10).
