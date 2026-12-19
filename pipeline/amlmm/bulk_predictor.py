"""Deployable PRIMARY mutation caller — variant-level, from BULK RNA (or a single-cell bulk-equivalent).

Trained on BeatAML2 (n=707, full WES) over ~50 variant-level categories (FLT3_ITD / TKD, DNMT3A_R882 vs
nonR882, NRAS/KRAS G12/G13/Q61, TP53 hotspot-DBD vs LOF, splicing factors, ...) — the coverage the
single-cell multimodal system can't reach. One clean linear model per category on the 14,237 genes shared
across BeatAML / Leucegene / our atlas, so the SAME model scores plain bulk RNA-seq AND a single-cell
sample collapsed to its bulk-equivalent.

Cross-cohort calibration: every cohort is put on a common log2 scale then z-scored per cohort (handles the
platform/normalization batch difference). At predict time a new sample is z-scored against a stored
reference distribution (`sc` for atlas bulk-equivalents, `beataml` for bulk RNA-seq), then scored by the
BeatAML-trained model and percentile-mapped to [0,1] against the training score distribution.

  Train:   BulkMutationPredictor.train_from_bundle("bundle_data.npz", sym2ens) -> bulk_mutation_predictor.pkl
  Predict: P.predict(bulk_series, ref="sc")  # series indexed by ENSG or gene symbol -> {cat: {prob, call, ...}}
"""
from __future__ import annotations
import math
import pickle
import numpy as np


def _pct(sorted_train, v):
    n = len(sorted_train); v = np.asarray(v, float); out = np.full(len(v), np.nan); ok = ~np.isnan(v)
    if n >= 2:
        out[ok] = np.searchsorted(sorted_train, v[ok], side="right") / n
    elif n == 1:
        out[ok] = 0.5
    return out


class BulkMutationPredictor:
    VERSION = "2.0"

    def __init__(self):
        self.genes = []            # ENSG order of the feature space (14,237)
        self.refs = {}             # ref_name -> (mu[genes], sd[genes]) on the common scale
        self.score_refs = {}       # ref_name -> {cat: sorted decision scores OVER THAT COHORT}
        self.categories = []       # variant-level category names
        self.models = {}           # cat -> dict(est, sel, sorted_scores, sign, threshold, cv_auroc, n_pos, platt)
        self.sym2ens = {}          # gene symbol -> ENSG (to accept symbol-keyed samples)
        self.norm_mode = "rank_z"  # "rank_z" (platform-invariant within-sample rank-probit) or legacy "clog"
        self.meta = {}

    # ---------- helpers ----------
    @staticmethod
    def _clog(x_lin):
        return np.log2(np.clip(np.asarray(x_lin, float), 0, None) + 1.0)

    @staticmethod
    def _rank_probit(x_lin):
        from scipy.stats import rankdata, norm
        a = np.nan_to_num(np.asarray(x_lin, float), nan=0.0, posinf=0.0, neginf=0.0)
        if a.ndim == 1:
            r = rankdata(a, method="average") / (len(a) + 1.0)
            return np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
        out = np.empty_like(a, dtype=float)
        G = a.shape[1]
        for i in range(a.shape[0]):
            r = rankdata(a[i], method="average") / (G + 1.0)
            out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
        return out

    def _scale(self, x_lin):
        if getattr(self, "norm_mode", "clog") == "rank_z":
            return self._rank_probit(x_lin)
        return self._clog(x_lin)

    def _align_with_mask(self, sample):
        """sample: dict / pandas Series keyed by ENSG or gene symbol -> (linear vector over self.genes,
        boolean mask of the genes the sample actually supplied). Genes the sample lacks are 0.0 in the vector."""
        if not hasattr(self, "_gidx"):
            self._gidx = set(self.genes)
        if hasattr(sample, "to_dict"):
            sample = sample.to_dict()
        g2v = {}
        for k, v in sample.items():
            k = str(k)
            k0 = k.split(".")[0] if k.startswith("ENSG") else k
            if k0 in self._gidx:
                g2v[k0] = v
            else:
                e = self.sym2ens.get(k)
                if e in self._gidx:
                    g2v[e] = v
        vec = np.array([float(g2v.get(g, 0.0)) for g in self.genes], float)
        mask = np.array([g in g2v for g in self.genes], bool)
        return vec, mask

    def _align_with_count(self, sample):
        """sample: dict / pandas Series keyed by ENSG or gene symbol -> (linear vector, n_matched_genes)."""
        vec, mask = self._align_with_mask(sample)
        return vec, int(mask.sum())

    def _align(self, sample):
        """sample: dict / pandas Series keyed by ENSG or gene symbol -> linear vector over self.genes."""
        vec, _ = self._align_with_count(sample)
        return vec

    def _z(self, scaled, ref):
        mu, sd = self.refs[ref]
        z = (scaled - mu) / sd
        if getattr(self, "norm_mode", "clog") == "rank_z":
            z = np.clip(z, -5.0, 5.0)
        return z

    # ---------- inference ----------
    def predict_one(self, cat, z, ref="sc"):
        """Score one sample for one variant category.

        Returns both `cohort_percentile` (also stored as `probability` for UI compatibility) and
        true OOF-Platt `calibrated_probability` (strictly monotone a > 0, incorporating prevalence;
        None whenever CV AUROC < 0.65 or slope <= 0).
        """
        m = self.models[cat]
        d = m["est"].decision_function(z[m["sel"]].reshape(1, -1))
        d_val = float(d[0])
        base = (self.score_refs.get(ref) or {}).get(cat)
        if base is None:
            base = m["sorted_scores"]
        q = _pct(base, d)[0]
        if q != q:
            return None
        prob = q if m.get("sign", 1.0) > 0 else 1.0 - q
        ct = getattr(self, "cohort_thresholds", None) or {}
        thr = float(ct["thresholds"][cat]) if cat in (ct.get("thresholds") or {}) else m["threshold"]
        ca = m["cv_auroc"]
        weak = (ca is None or ca < 0.65)
        conf = "ok" if not weak else ("abstain: weak (CV AUROC %.2f)" % ca if ca is not None else "abstain: unknown")

        # True calibrated posterior P(mut=1 | x) from monotone OOF Platt fit (a > 0)
        cal_p = None
        cal_basis = None
        pl = m.get("platt")
        if not weak and pl and pl.get("a", 0.0) > 0:
            # Score using z-standardized decision score relative to the reference cohort when available,
            # so platform shift in decision offset/spread cannot saturate Platt probabilities.
            ref_mu = float(np.mean(base)) if len(base) >= 10 else float(pl.get("mu", 0.0))
            ref_sd = float(np.std(base)) if len(base) >= 10 else float(pl.get("sd", 1.0))
            d_std = (d_val - ref_mu) / (ref_sd if ref_sd > 1e-6 else 1.0)
            logit = pl["a"] * d_std + pl["b"]
            cal_p = round(float(1.0 / (1.0 + np.exp(-np.clip(logit, -20.0, 20.0)))), 4)
            cal_basis = "OOF Platt P(mut|x) from %d BeatAML patients (%d carriers, CV AUROC %.2f)" % (
                m.get("n_total", 0), m["n_pos"], ca)

        out = {"probability": round(float(prob), 3),
               "cohort_percentile": round(float(prob), 3),
               "calibrated_probability": cal_p,
               "calibration_basis": cal_basis,
               "call": ("present" if (not weak and prob >= thr) else "absent"),
               "threshold": round(float(thr), 3), "cv_auroc": ca, "n_pos_train": m["n_pos"],
               "confidence": conf}
        if abs(float(thr) - float(m["threshold"])) > 1e-9:
            out["threshold_source"] = {"cohort": ct.get("cohort"),
                                       "fitted_on_specimens": ct.get("n_specimens"),
                                       "shipped_threshold": round(float(m["threshold"]), 3)}
        return out

    def predict(self, sample, ref="sc"):
        if not hasattr(self, "_gidx"):
            self._gidx = set(self.genes)
        if ref not in self.refs:
            ref = next(iter(self.refs))
        vec, mask = self._align_with_mask(sample)
        n_matched = int(mask.sum())
        cov_stats = self.coverage_stats(mask, ref)
        is_empty_or_const = (cov_stats["level"] == "abstain") or (not np.isfinite(vec).any()) or (float(np.nanstd(vec)) < 1e-12)
        if is_empty_or_const:
            reason = (
                "abstain: " + cov_stats["abstain_reason"]
                if cov_stats["level"] == "abstain" else
                "abstain: constant or all-zero expression input"
            )
            return {
                cat: {
                    "probability": 0.0,
                    "cohort_percentile": 0.0,
                    "calibrated_probability": None,
                    "calibration_basis": None,
                    "call": "absent",
                    "threshold": round(float(self.models[cat]["threshold"]), 3),
                    "cv_auroc": self.models[cat]["cv_auroc"],
                    "n_pos_train": self.models[cat]["n_pos"],
                    "confidence": reason,
                }
                for cat in self.categories
            }
        scaled = self._scale(vec)
        z = self._z(scaled, ref)
        out = {}
        for cat in self.categories:
            r = self.predict_one(cat, z, ref)
            if r is not None:
                out[cat] = r
        # Compute reference_fit on UNCLIPPED z so OOD magnitude is never hidden by rank_z clipping
        mu, sd = self.refs[ref]
        z_unclipped = (scaled - mu) / sd
        w = self.reference_fit(z_unclipped, ref)
        if w:
            for r in out.values():
                r["reference_mismatch"] = w
        ad = getattr(self, "cohort_adapter", None)
        if ad is not None:
            out = ad.apply(self, sample, out)
            for r in out.values():
                if (r.get("cohort_adapter") or {}).get("applied") and "shipped" in r:
                    r.pop("reference_mismatch", None)
        if cov_stats["level"] == "warn":
            cw = self.coverage_warning(cov_stats)
            for r in out.values():
                r["coverage_warning"] = cw
        return dict(sorted(out.items(), key=lambda kv: -(kv[1]["probability"] or 0)))

    # ---- gene coverage: WHICH genes are missing, not how many (Round 9) ----------------------------------------
    # A gene the sample lacks is scored as zero and the within-sample rank transform then puts it at the bottom.
    # That costs almost nothing when the gene really is lowly expressed (a table filtered to detected genes, genes
    # with zero reads dropped) and a lot when it is not (a random or protein-coding-only subset). Two numbers,
    # both computed from the genes that are missing and what the model stores about them:
    #   missing_mass          sum over missing model genes of their mean rank percentile in the reference cohort,
    #                         divided by the number of model genes (percentile = Phi(mu / sqrt(1 + sd^2)) from the
    #                         stored per-gene mean and sd of the rank-probit). It is exactly the mean amount by
    #                         which the genes that ARE present move up the ranking when the missing genes are
    #                         zero-filled: ~0 for the lowest-expressed genes, half the missing fraction for a
    #                         random subset.
    #   missing_model_weight  share of the mutation models' squared coefficient weight (usable categories, CV
    #                         AUROC >= 0.65) that sits on the missing genes.
    # Measured on 20 real BeatAML2 specimens (the 50-category probability vector, Spearman against the complete-
    # table result; every number is a mean over specimens and, for random removal, 3 draws each):
    #   random removal of 1% / 2% / 3% / 4% / 5% / 6% / 8% / 10% / 20% of the genes (missing_mass 0.005 / 0.010 /
    #     0.015 / 0.020 / 0.025 / 0.030 / 0.040 / 0.050 / 0.100):  0.984 / 0.963 / 0.947 / 0.929 / 0.913 / 0.885 /
    #     0.849 / 0.809 / 0.623
    #   the sample's own lowest-expressed genes removed (a detection-filtered table), 5% / 10% / 15% / 20% / 30%:
    #     0.993 / 0.969 / 0.934 / 0.892 / 0.792;  genes under 5 / 10 / 30 reads dropped (8% / 12% / 19% of the
    #     genes): 0.979 / 0.957 / 0.905;  the 5% / 10% / 15% lowest of the reference removed: 0.957 / 0.919 / 0.843
    #   non-protein-coding genes removed (6% of the genes): 0.883;  the genes absent from the FIMM AML table (6%):
    #     0.881;  the genes absent from GSE155431 (17%, 41% of the model weight): 0.775
    #   the same filters applied to 20 TCGA-LAML STAR tables (symbol keyed): zero-count genes dropped 1.000, genes
    #     under 10 reads dropped 0.982, under 30 reads 0.957, protein-coding only 0.898
    # The abstain limits sit where random removal stops agreeing at 0.90 (missing_mass 0.0275, as much as losing
    # 5.5% of the genes at random) and where the missing genes carry 40% of the model weight (the three filter
    # families cross 0.90 at 36-46%); the warn limits where random removal drops under ~0.97 (missing_mass 0.010)
    # and where they carry 30% of the weight (the filter families agree at 0.92-0.97 there). Of the 920 tables
    # measured with genes removed, none of the 186 rated 'ok' agreed below 0.90. Real specimens (707 BeatAML2,
    # 151 TCGA-LAML STAR, 192 single-cell bulk-equivalents) have
    # missing_mass <= 0.0039 and missing_model_weight <= 0.014, so nothing that was 'ok' before changes. Known cost:
    # the reference's percentile overstates what a TCGA table loses by an aggressive per-specimen filter (genes
    # under 30 reads: abstains on 123 of 151 although 20 tested agreed at 0.957), which is the safe direction.
    #
    # Round 10, zero-filled genes. A gene the table supplies as exactly 0 (or NaN) is scored by the model exactly like
    # an absent gene, but it is "supplied", so it costs nothing in the two numbers above: a table with 10% of its genes
    # zero-filled was rated 'ok' (Spearman 0.76 on the profile, one call, no warning) while the same genes deleted fail.
    # Counting those zeros as missing (the same sums over the supplied-as-zero genes) was MEASURED AND NOT ADOPTED: real
    # tables hold many natural zeros (genes per specimen, min / median / max: BeatAML2 78 / 396 / 1,164, TCGA-LAML STAR
    # 74 / 222 / 537, single-cell bulk-equivalents 715 / 1,519 / 4,793 = up to 34% of the model's genes), so the rule moved
    # 166 of the 1,050 real specimens out of 'ok' (BeatAML2 1 of 707 to warn; TCGA 0 of 151; single-cell 165 of 192, 146 to
    # warn and 19 to abstain; missing_mass up to 0.0112 / 0.0095 / 0.0811, missing_model_weight up to 0.24 / 0.12 / 0.63
    # against the old maxima 0.0039 and 0.014). What does separate zero-filling from natural zeros is WHICH genes are
    # zero. Of the supplied genes that are exactly 0, those in the top fifth of the reference (percentile >= 0.8: 2,404
    # model genes with the beataml reference, 2,291 with sc) number at most 1 (BeatAML2), 4 (TCGA) and 3 (single-cell)
    # in the 1,050 real specimens, against 135 / 226 / 341 when 5% / 10% / 15% of the genes of a marrow-like table are
    # zero-filled at random (at least 97 / 209 / 332 on 30 real BeatAML2 specimens zero-filled the same way), and 0 for a
    # table filtered to the detected genes whether the unexpressed genes are zeroed or dropped. `n_zero_well_expressed`
    # is that count; from ZERO_WELL_EXPRESSED_WARN = 20 genes (5x the real maximum, about a fifth of the fewest found at
    # 5% zero-fill) the input check is raised to 'warn' with a plain note (input_qc.classify). It never abstains and never
    # fails a table: re-measured with the final code, all 1,050 real specimens are still 'ok' (coverage 'ok', missing_mass
    # <= 0.0039, missing_model_weight <= 0.014, the note fires on none) and all 562 negative controls still 'fail'.
    COVERAGE_ABSTAIN_MASS = 0.0275
    COVERAGE_ABSTAIN_WEIGHT = 0.40
    COVERAGE_WARN_MASS = 0.010
    COVERAGE_WARN_WEIGHT = 0.30
    MIN_MATCHED_GENES = 500
    ZERO_WELL_EXPRESSED_PCT = 0.8
    ZERO_WELL_EXPRESSED_WARN = 20
    # (missing_mass, Spearman) for random removal, from the measurement above; used only to word the warning
    RANDOM_REMOVAL_AGREEMENT = ((0.005, 0.984), (0.010, 0.963), (0.015, 0.947), (0.020, 0.929), (0.025, 0.913),
                                (0.030, 0.885), (0.040, 0.849), (0.050, 0.809), (0.100, 0.623))

    def _coverage_weights(self, ref):
        """(mean reference rank percentile per model gene, normalised model weight per model gene), cached."""
        from scipy.special import ndtr
        pct_cache = self.__dict__.setdefault("_cov_pct", {})
        if ref not in pct_cache:
            mu, sd = (np.asarray(a, float) for a in self.refs[ref])
            pct_cache[ref] = ndtr(mu / np.sqrt(1.0 + sd ** 2))
        if "_cov_wmodel" not in self.__dict__:
            w = np.zeros(len(self.genes), float)
            for cat in self.categories:
                m = self.models[cat]
                ca = m.get("cv_auroc")
                if ca is None or ca < 0.65:
                    continue                                  # a weak category abstains whatever the input is
                w[np.asarray(m["sel"])] += np.asarray(m["est"].coef_[0], float) ** 2
            self._cov_wmodel = w / w.sum() if w.sum() > 0 else w
        return pct_cache[ref], self._cov_wmodel

    def coverage_stats(self, mask, ref="beataml", vec=None):
        """What the genes this table lacks cost the mutation caller. `mask` is the boolean vector over self.genes
        of the genes the table supplies (see _align_with_mask). Returns gene_overlap, missing_mass,
        missing_model_weight, level ('ok' | 'warn' | 'abstain') and, when it abstains, `abstain_reason`.
        With `vec` (the aligned values of _align_with_mask) it also counts, for the input check's note only, the
        supplied genes that are exactly 0 or not finite (`n_zero`) and, of those, the genes in the top fifth of the
        reference (`n_zero_well_expressed`, see the comment above COVERAGE_ABSTAIN_MASS). Neither count touches `level`."""
        if ref not in self.refs:
            ref = next(iter(self.refs))
        mask = np.asarray(mask, bool)
        n_genes = max(len(self.genes), 1)
        n_matched = int(mask.sum())
        pct, wmodel = self._coverage_weights(ref)
        miss = ~mask
        mass = float(pct[miss].sum() / n_genes)
        weight = float(wmodel[miss].sum())
        # the share of the genes whose loss AT RANDOM would cost the same (a random gene has mean percentile ~0.5)
        eq = mass / max(float(pct.mean()), 1e-9)
        out = {"n_model_genes": len(self.genes), "n_matched": n_matched, "n_missing": n_genes - n_matched,
               "gene_overlap": n_matched / n_genes, "missing_mass": mass, "missing_model_weight": weight,
               "random_equivalent": eq, "random_equivalent_limit": self.COVERAGE_ABSTAIN_MASS / max(float(pct.mean()), 1e-9),
               "level": "ok", "abstain_reason": None, "n_zero": None, "n_zero_well_expressed": None}
        if vec is not None:
            v = np.asarray(vec, float)
            zero = mask & ~(np.isfinite(v) & (v != 0.0))
            out["n_zero"] = int(zero.sum())
            out["n_zero_well_expressed"] = int((zero & (pct >= self.ZERO_WELL_EXPRESSED_PCT)).sum())
        if n_matched < self.MIN_MATCHED_GENES:
            out["level"] = "abstain"
            out["abstain_reason"] = ("insufficient genes matched (%d of the model's %d, at least %d are needed)"
                                     % (n_matched, len(self.genes), self.MIN_MATCHED_GENES))
        elif mass >= self.COVERAGE_ABSTAIN_MASS or weight >= self.COVERAGE_ABSTAIN_WEIGHT:
            out["level"] = "abstain"
            out["abstain_reason"] = (
                "too many of the genes the models need are missing (%d of the model's %d genes absent; losing them "
                "costs as much as losing %.1f%% of the genes at random, limit %.1f%%, and they carry %.0f%% of the "
                "model weight, limit %.0f%%)" % (out["n_missing"], len(self.genes), 100 * eq,
                                                 100 * out["random_equivalent_limit"], 100 * weight,
                                                 100 * self.COVERAGE_ABSTAIN_WEIGHT))
        elif mass >= self.COVERAGE_WARN_MASS or weight >= self.COVERAGE_WARN_WEIGHT:
            out["level"] = "warn"
        return out

    def _random_removal_agreement(self, mass):
        xs, ys = zip(*self.RANDOM_REMOVAL_AGREEMENT)
        return float(np.interp(mass, xs, ys))

    def coverage_warning(self, cov):
        """`cov` is the dict from coverage_stats. The wording states what was measured, nothing more."""
        mass, weight = cov["missing_mass"], cov["missing_model_weight"]
        agree = self._random_removal_agreement(mass)
        return {"flag": "low gene coverage", "gene_overlap": round(float(cov["gene_overlap"]), 3),
                "missing_mass": round(mass, 4), "missing_model_weight": round(weight, 3),
                "random_equivalent_missing": round(float(cov["random_equivalent"]), 4),
                "abstain_at": {"missing_mass": self.COVERAGE_ABSTAIN_MASS, "missing_model_weight": self.COVERAGE_ABSTAIN_WEIGHT},
                "detail": ("this table lacks %d of the model's %d genes (%.1f%%); a missing gene is scored as zero. "
                           "Together they cost as much as losing %.1f%% of the genes at random (the caller abstains "
                           "at %.1f%%) and carry %.0f%% of the model weight (it abstains at %.0f%%). On 20 BeatAML2 "
                           "specimens, losing random genes at that level left the 50 category scores correlated at "
                           "about %.2f (Spearman) with the complete-table result; tables that lack genes the models "
                           "rely on agreed less (0.78 to 0.88: protein-coding genes only, the FIMM AML table, "
                           "GSE155431) and tables filtered to the detected genes agreed more (0.92 to 0.99). Treat "
                           "these calls as leads to confirm by sequencing."
                           % (cov["n_missing"], cov["n_model_genes"], 100.0 * cov["n_missing"] / cov["n_model_genes"],
                              100 * cov["random_equivalent"], 100 * cov["random_equivalent_limit"], 100 * weight,
                              100 * self.COVERAGE_ABSTAIN_WEIGHT, agree))}

    # E|N(0,1)| -- what mean|z| must be for a specimen the reference actually describes
    EXPECTED_ABS_Z = 0.7979
    MISMATCH_AT = 2.0

    def reference_fit(self, z, ref):
        """Does the reference we just z-scored against actually describe this specimen? Works at n=1.

        The z-scoring itself supplies the null. If the reference describes the specimen, its z over the
        model's genes is standard normal and mean|z| must land near E|N(0,1)| = 0.798 -- by
        construction, with no cohort, no comparison set and no threshold to tune from data.

        Measured:

            BeatAML specimen vs `beataml`   0.739   (n=707, p95 = 0.99)   in-distribution
            atlas single-cell vs `sc`       0.770                          in-distribution
            GSE281087 vs `sc`              21.25    (n=15)                 27x off -- FLAGGED
            atlas single-cell vs `beataml`  5.35                           wrong reference -- FLAGGED

        This is the guard the single-patient path was missing. `predict_cohort` needs >=8 samples, and
        two cheaper detectors failed before this one: a present-call count (fired on 0/15
        out-of-distribution and 13/20 in-distribution) and the cellHarmony mapping cosine, which runs
        backwards because clean sorted populations map crisply while messy AML maps poorly.

        It does not correct the calls -- it says they rest on a reference that does not fit, which on
        GSE281087 is the difference between 54 wrong positive calls and 54 wrong positive calls that
        announce themselves.
        """
        v = np.asarray(z, float).ravel()
        v = v[np.isfinite(v)]
        if v.size < 100:
            return None
        mz = float(np.mean(np.abs(v)))
        cut = 1.65 if getattr(self, "norm_mode", "clog") == "rank_z" else self.MISMATCH_AT
        if mz <= cut:
            return None
        return {"flag": "reference does not describe this specimen",
                "mean_abs_z": round(mz, 3), "expected": self.EXPECTED_ABS_Z, "reference": ref,
                "ratio": round(mz / self.EXPECTED_ABS_Z, 1),
                "detail": ("z-scored against the %r reference this specimen has mean|z| = %.2f, where a "
                           "specimen the reference describes gives ~0.8. The calls below are ranked "
                           "against a cohort this sample does not belong to; treat their ORDER as "
                           "informative and their present/absent thresholds as unreliable."
                           % (ref, mz))}

    # A per-sample "too many present calls" detector was built here and REMOVED after measurement: on
    # GSE281087 each specimen makes 4-7 present calls against 3.7 expected for a reference sample, so it
    # fired on 0 of the 15 out-of-distribution specimens while flagging 13 of 20 in-distribution ones.
    # It also refuted the framing that motivated it. GSE281087 does not make too MANY positive calls --
    # it makes about the right number and gets them wrong. The single-patient upload path therefore has
    # no working out-of-distribution guard for the mutation caller, and that gap is real and open.

    def use_cohort_thresholds(self, path_or_dict):
        """Attach thresholds fitted for a specific cohort by calibrate_to_cohort.py.

        Categories absent from the file keep their shipped threshold -- the calibration tool refuses to
        fit a category with fewer than three labelled positives, because a cut fitted on one or two is
        noise dressed as calibration.
        """
        import json as _json
        d = path_or_dict
        if isinstance(d, str):
            with open(d, encoding="utf-8") as f:
                d = _json.load(f)
        if not isinstance(d, dict) or "thresholds" not in d:
            raise ValueError("expected a calibrate_to_cohort.py output containing a 'thresholds' key")
        self.cohort_thresholds = d
        return len(d["thresholds"])

    def use_cohort_adapter(self, path_or_adapter):
        """Attach a cohort adapter fitted by train_cohort_adapter.py.

        Each category then uses whichever model was better on that cohort: the routed ones are called by
        the cohort-fitted model, every other category stays exactly as shipped. The adapter refuses (and
        leaves every call as shipped) on a sample that does not look like its cohort."""
        from .cohort_adapter import CohortAdapter
        ad = path_or_adapter if isinstance(path_or_adapter, CohortAdapter) else CohortAdapter.load(path_or_adapter)
        bp_mode = getattr(self, "norm_mode", "clog")
        ad_mode = getattr(ad, "norm_mode", "clog")
        if ad_mode != bp_mode:
            self.cohort_adapter = None
            return {"applied": False, "cohort": getattr(ad, "cohort", None),
                    "reason": "adapter norm_mode (%s) does not match predictor norm_mode (%s)" % (ad_mode, bp_mode)}
        self.cohort_adapter = ad
        return ad.summary()

    MIN_COHORT = 8

    def predict_cohort(self, samples, ref="sc", cohort=None):
        """Score a whole cohort, percentiling against ITS OWN scores when no reference matches it.

        `predict_one` already percentiles against a cohort reference rather than the raw score scale --
        that fix exists because sc scores occupy a compressed band of the BeatAML scale. But it can only
        use a reference that was actually built: `beataml`, `sc`, `leucegene`. A new cohort that matches
        none of them falls back to the nearest one and inherits its offset.

        GSE281087 is what that costs. Those specimens are CD34-sorted and have no matched reference, and
        54 of their 65 positive calls are wrong. Measured on that cohort, with the trained thresholds
        left exactly as they are: false positives 54 -> 39, precision 0.182 -> 0.235, sensitivity
        unchanged at 0.400.

        Be clear about how much of the problem this is. The cohort is NOT over-calling: each specimen
        makes 4-7 present calls against 3.7 expected for a reference sample. It makes roughly the right
        number of calls and gets them wrong, because per-category discrimination there is ~0.688 AUROC
        against ~0.908 internally. Re-referencing recovers the offset component and nothing else -- it
        is a real 28% cut in false positives, not a repair of the cohort.

        This is deliberately NOT applied when a matched reference exists. Re-percentiling Leucegene,
        which has its own reference, takes F1 from 0.558 to 0.457: forcing every category to call the
        same fraction of samples overrides a calibration that was already right.
        """
        keys = list(samples)
        matched = cohort in (self.score_refs or {})
        if matched or len(keys) < self.MIN_COHORT:
            why = ("cohort reference '%s' exists" % cohort if matched
                   else "only %d samples (need %d)" % (len(keys), self.MIN_COHORT))
            out = {k: self.predict(samples[k], ref) for k in keys}
            for v in out.values():
                for r in v.values():
                    r["calibration"] = {"scope": "reference", "reference": ref, "reason": why}
            return out

        if not hasattr(self, "_gidx"):
            self._gidx = set(self.genes)
        r0 = ref if ref in self.refs else next(iter(self.refs))
        dec = {}                                            # category -> raw decision value per sample
        for k in keys:
            z = self._z(self._scale(self._align(samples[k])), r0)
            for cat in self.categories:
                m = self.models[cat]
                dec.setdefault(cat, []).append(
                    float(m["est"].decision_function(z[m["sel"]].reshape(1, -1))[0]))

        out = {k: {} for k in keys}
        for cat, vals in dec.items():
            m = self.models[cat]
            base = np.sort(np.asarray(vals, float))         # the cohort IS the reference
            q = _pct(base, np.asarray(vals, float))
            ref_mu = float(np.mean(base)) if len(base) >= 10 else 0.0
            ref_sd = float(np.std(base)) if len(base) >= 10 else 1.0
            pl = m.get("platt")
            for k, d, qq in zip(keys, vals, q):
                if qq != qq:
                    continue
                prob = qq if m.get("sign", 1.0) > 0 else 1.0 - qq
                thr, ca = m["threshold"], m["cv_auroc"]
                weak = (ca is None or ca < 0.65)
                cal_p = None
                cal_basis = None
                if not weak and pl and pl.get("a", 0.0) > 0:
                    d_std = (float(d) - ref_mu) / (ref_sd if ref_sd > 1e-6 else 1.0)
                    cal_p = round(float(1.0 / (1.0 + np.exp(-np.clip(pl["a"] * d_std + pl["b"], -20.0, 20.0)))), 4)
                    cal_basis = "OOF Platt P(mut|x) from %d BeatAML patients (%d carriers, CV AUROC %.2f)" % (
                        m.get("n_total", 0), m["n_pos"], ca)
                out[k][cat] = {
                    "probability": round(float(prob), 3),
                    "cohort_percentile": round(float(prob), 3),
                    "calibrated_probability": cal_p,
                    "calibration_basis": cal_basis,
                    "call": "present" if (not weak and prob >= thr) else "absent",
                    "threshold": round(float(thr), 3), "cv_auroc": ca, "n_pos_train": m["n_pos"],
                    "confidence": ("ok" if not weak
                                   else ("abstain: weak (CV AUROC %.2f)" % ca if ca is not None
                                         else "abstain: unknown")),
                    "calibration": {"scope": "cohort", "reference": "self (%d samples)" % len(keys),
                                    "reason": "no score reference matches cohort %r" % (cohort,),
                                    "caveat": "ranks within this cohort, so it assumes the cohort's "
                                              "positive rate resembles the training cohort's"}}
        return {k: dict(sorted(v.items(), key=lambda kv: -(kv[1]["probability"] or 0)))
                for k, v in out.items()}

    # ---------- persistence ----------
    def save(self, path):
        with open(path, "wb") as f:
            pickle.dump(self, f)

    @staticmethod
    def load(path):
        with open(path, "rb") as f:
            return pickle.load(f)

    def summary(self):
        aucs = [m["cv_auroc"] for m in self.models.values() if m["cv_auroc"] is not None]
        return {"version": self.VERSION, "n_categories": len(self.categories),
                "mean_cv_auroc": round(float(np.mean(aucs)), 3) if aucs else None,
                "refs": list(self.refs), "genes": len(self.genes), **self.meta}

    # ---------- training ----------
    @classmethod
    def train_from_bundle(cls, bundle_path, sym2ens, varcap=6000, min_pos=6, base="logL2",
                          C=0.02, norm_mode="rank_z"):
        from sklearn.linear_model import LogisticRegression
        from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
        from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
        from sklearn.metrics import roc_auc_score
        d = np.load(bundle_path, allow_pickle=True)
        genes = [str(g) for g in d["genes"]]; cats = [str(c) for c in d["drivers"]]
        baX_all = d["ba_X"].astype(float); baL_all = d["ba_L"].astype(float)
        # Exclude BeatAML healthy BM/CD34 controls from AML mutation training if flagged
        if "ba_control" in d.files:
            aml_mask = np.array([str(c) == "No" for c in d["ba_control"]], dtype=bool)
        else:
            aml_mask = np.ones(len(baX_all), dtype=bool)
        baX = baX_all[aml_mask]; baL = baL_all[aml_mask]
        ba_sub = (np.array([str(s) for s in d["ba_subjects"]])[aml_mask]
                  if "ba_subjects" in d.files else np.arange(len(baX)))

        self = cls(); self.genes = genes; self.sym2ens = dict(sym2ens); self.norm_mode = norm_mode

        def scale_z_ref(X):
            sc = self._scale(X)
            mu = sc.mean(0); sd = sc.std(0); raw_v = sc.var(0)
            sd_eff = np.maximum(sd, 0.15) if norm_mode == "rank_z" else np.where(sd == 0, 1.0, sd)
            Z = (sc - mu) / sd_eff
            if norm_mode == "rank_z":
                Z = np.clip(Z, -5.0, 5.0)
            return mu, sd_eff, raw_v, Z

        Zs, raw_vars = {}, {}
        ref_specs = [("beataml", "ba_X"), ("sc", "sc_X"), ("tcga", "tcga_X")]
        if "lg_X" in d.files:
            # Never silently alias TCGA under the name "leucegene"
            is_dup_tcga = ("tcga_X" in d.files and d["lg_X"].shape == d["tcga_X"].shape
                           and np.allclose(d["lg_X"], d["tcga_X"], equal_nan=True))
            if not is_dup_tcga:
                ref_specs.append(("leucegene", "lg_X"))
        for name, key in ref_specs:
            if key not in d.files:
                continue
            Xsrc = baX if key == "ba_X" else d[key].astype(float)
            mu, sd, rv, Z = scale_z_ref(Xsrc)
            self.refs[name] = (mu, sd); Zs[name] = Z; raw_vars[name] = rv
        Zba = Zs["beataml"]
        rv_ba = raw_vars["beataml"]

        def mk(name):
            if name == "shrLDA":
                return LinearDiscriminantAnalysis(solver="lsqr", shrinkage=0.5)
            return LogisticRegression(C=C, class_weight="balanced", max_iter=2000)

        def topvar_from_raw(raw_v_vec):
            return np.argsort(raw_v_vec)[::-1][:min(varcap, len(raw_v_vec))]

        # Precompute pre-z-score scaled BeatAML matrix so inner CV folds select top-var on TRAIN raw_v!
        sc_ba = self._scale(baX)

        for j, cat in enumerate(cats):
            y = baL[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
            Z = Zba[ok]; sc_sub = sc_ba[ok]; grp = ba_sub[ok]
            if yv.sum() < min_pos or (yv == 0).sum() < min_pos:
                continue
            # Donor-grouped stratified 5-fold CV (zero donor leakage!)
            oof = np.full(len(yv), np.nan)
            n_pos_grp = len(set(grp[yv == 1]))
            n_neg_grp = len(set(grp[yv == 0]))
            ns = min(5, n_pos_grp, n_neg_grp)
            if ns >= 2:
                splitter = StratifiedGroupKFold(ns).split(Z, yv, grp)
            else:
                splitter = StratifiedKFold(min(5, int(yv.sum()), int((yv == 0).sum())), shuffle=True, random_state=0).split(Z, yv)
            for tri, tei in splitter:
                if len(set(yv[tri])) < 2:
                    continue
                sel_f = topvar_from_raw(sc_sub[tri].var(0))
                # Standardise strictly on training fold (zero test-fold mu/sd leakage into CV!)
                Xtr_s = sc_sub[tri][:, sel_f]
                Xte_s = sc_sub[tei][:, sel_f]
                mu_f = Xtr_s.mean(0)
                sd_f = np.maximum(Xtr_s.std(0), 0.15) if norm_mode == "rank_z" else np.where(Xtr_s.std(0) == 0, 1.0, Xtr_s.std(0))
                Ztr_f = (Xtr_s - mu_f) / sd_f
                Zte_f = (Xte_s - mu_f) / sd_f
                if norm_mode == "rank_z":
                    Ztr_f = np.clip(Ztr_f, -5.0, 5.0)
                    Zte_f = np.clip(Zte_f, -5.0, 5.0)
                est_f = mk(base).fit(Ztr_f, yv[tri])
                oof[tei] = est_f.decision_function(Zte_f)
            om = ~np.isnan(oof)
            try:
                a = float(roc_auc_score(yv[om], oof[om]))
            except Exception:
                a = np.nan
            # Real one-sided Mann-Whitney U p-value on OOF scores (never hardcode fake p=0.001!)
            try:
                from scipy.stats import mannwhitneyu
                pos_s, neg_s = oof[om][yv[om] == 1], oof[om][yv[om] == 0]
                oof_p = float(mannwhitneyu(pos_s, neg_s, alternative="greater").pvalue) if (len(pos_s) >= 2 and len(neg_s) >= 2) else 1.0
            except Exception:
                oof_p = 1.0
            # Never flip below-chance noise (removed max(a, 1 - a) inflation!).
            sign = 1.0
            cv_auroc = round(a, 3) if a == a else None

            # Deployed model: refit on ALL BeatAML using PRE-z-score raw variance!
            sel = topvar_from_raw(sc_sub.var(0))
            est = mk(base).fit(Z[:, sel], yv)
            # OOF score reference for BeatAML (NOT in-sample training scores!)
            oof_sorted = np.sort(oof[om])
            oof_mu = float(np.mean(oof[om])); oof_sd = float(np.std(oof[om]) or 1.0)

            # Monotone Platt calibration on standardized OOF decision scores -> true P(mut=1|x)
            platt = None
            if a == a and a >= 0.60 and om.sum() >= 20:
                z_oof = ((oof[om] - oof_mu) / oof_sd).reshape(-1, 1)
                lr_p = LogisticRegression(C=1e6, max_iter=1000).fit(z_oof, yv[om])
                slope = float(lr_p.coef_[0][0])
                if slope > 0:
                    platt = {"a": round(slope, 5), "b": round(float(lr_p.intercept_[0]), 5),
                             "mu": round(oof_mu, 5), "sd": round(oof_sd, 5)}

            # F1-max threshold on OOF percentiles
            p = _pct(oof_sorted, oof[om])
            yv_oof = yv[om]; bt, bf1 = 0.5, -1.0
            for t in np.unique(p):
                pr = p >= t
                tp = int((pr & (yv_oof == 1)).sum()); fp = int((pr & (yv_oof == 0)).sum()); fn = int(((~pr) & (yv_oof == 1)).sum())
                prec = tp / (tp + fp) if (tp + fp) else 0.0; rec = tp / (tp + fn) if (tp + fn) else 0.0
                f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
                if f1 > bf1:
                    bf1, bt = f1, float(t)

            # Cohort-matched score references: BeatAML uses honest OOF scores; other cohorts use deployed est.
            self.score_refs.setdefault("beataml", {})[cat] = oof_sorted
            for _name, _Z in Zs.items():
                if _name == "beataml":
                    continue
                self.score_refs.setdefault(_name, {})[cat] = np.sort(est.decision_function(_Z[:, sel]))
            self.categories.append(cat)
            self.models[cat] = {"est": est, "sel": sel, "sorted_scores": oof_sorted, "sign": sign,
                                "threshold": round(bt, 3), "cv_auroc": cv_auroc, "oof_p": oof_p,
                                "n_pos": int(yv.sum()), "n_total": int(len(yv)), "platt": platt}
        self.meta = {"trained_on": "BeatAML2 AML (n=%d, donor-grouped CV, %s)" % (len(baX), norm_mode),
                     "base_model": base, "C": C, "varcap": varcap, "min_pos": min_pos, "norm_mode": norm_mode}
        return self
