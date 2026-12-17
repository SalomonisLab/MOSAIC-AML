"""Shared mutation probability calibration utilities for MOSAIC-AML.

Used INSIDE `pipeline/ingest_patient.py` BEFORE downstream `therapy`, `drug_layer`, and `survival_layer`
consume mutation probabilities (eliminating post-hoc split-brain between displayed probabilities and
downstream layers), and reused idempotently by `desktop/engine/mosaic_engine.py`.

Key scientific rule (Round 4 C2 fix):
  - Never overwrite a variant-specific category's `calibrated_probability` (e.g. IDH2_R172, NRAS_G13,
    U2AF1_Q157, TP53_LOF) with a GENE-LEVEL external Platt curve fitted to P(any mutation in GENE).
  - External Platt replaces `calibrated_probability` ONLY when:
      1. `a > 0` and `external_auroc >= 0.60`, AND
      2. Either `label_granularity == "variant-level"` (e.g. FLT3_ITD) OR the category itself is
         whole-gene (`"_" not in category`, e.g. ASXL1, BCOR, SRSF2, STAG2, TET2), OR legacy test
         fixtures where `label_granularity` is omitted.
  - When `label_granularity == "gene-level"` on a variant-suffixed category (`"_" in category`):
      * Keep the variant-specific BeatAML internal OOF Platt as `calibrated_probability`
        (`calibration_scope = "internal_beataml_variant_oof"`).
      * Expose external gene-level probability & AUROC separately as `external_gene_probability`,
        `external_gene_auroc`, and `external_gene_basis`.
"""
from __future__ import annotations

import gzip
import json
import math
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIPELINE = HERE.parent
ROOT = PIPELINE.parent
CAL_CANDIDATES = [
    ROOT / "desktop" / "engine" / "calibration.json",
    PIPELINE / "calibration.json",
]
ADAPTER = PIPELINE / "cohort_adapters" / "32266596_custom.json.gz"


def _ncdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _nppf(p: float) -> float:
    lo, hi = -10.0, 10.0
    for _ in range(80):
        mid = (lo + hi) / 2.0
        lo, hi = (mid, hi) if _ncdf(mid) < p else (lo, mid)
    return (lo + hi) / 2.0


def binormal_probability(q: float, auc: float, pi: float) -> float:
    """Chance of carrying the mutation at held-out score percentile q under the binormal model."""
    auc = min(max(float(auc), 0.501), 0.999)
    pi = min(max(float(pi), 1e-4), 1.0 - 1e-4)
    q = min(max(float(q), 1e-4), 1.0 - 1e-4)
    d = math.sqrt(2.0) * _nppf(auc)
    F = lambda s: (1.0 - pi) * _ncdf(s) + pi * _ncdf(s - d)
    lo, hi = -12.0, 12.0 + d
    for _ in range(100):
        mid = (lo + hi) / 2.0
        lo, hi = (mid, hi) if F(mid) < q else (lo, mid)
    s = (lo + hi) / 2.0
    a = pi * math.exp(-0.5 * (s - d) ** 2)
    b = (1.0 - pi) * math.exp(-0.5 * s * s)
    return a / (a + b)


def load_calibration_json(path: str | Path | None = None) -> dict | None:
    if path is not None:
        p = Path(path)
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
    env_p = os.environ.get("MOSAIC_CALIBRATION_JSON")
    if env_p and os.path.exists(env_p):
        return json.loads(Path(env_p).read_text(encoding="utf-8"))
    for cand in CAL_CANDIDATES:
        if cand.exists():
            try:
                return json.loads(cand.read_text(encoding="utf-8"))
            except Exception:
                continue
    return None


def _adapter_units(adapter_path: Path = ADAPTER):
    try:
        d = json.load(gzip.open(adapter_path, "rt", encoding="utf-8"))
    except Exception:
        return {}, {}
    by_name, by_cat = {}, {}
    for u in d.get("units", []):
        by_name[u["name"]] = u
        for c in (u.get("replaces") or []) + (u.get("direct_categories") or []):
            by_cat.setdefault(c, u)
    return by_name, by_cat


# Single-dominant-hotspot canonical AML genes where >99% of somatic AML mutations belong to the
# single named variant class (so external gene-level carrier rate equals variant-level rate).
_CANONICAL_SINGLE_VARIANT_CATEGORIES = {"NPM1_exon12_frameshift", "IDH1_R132"}


def _is_granularity_matched(cat: str, cal_entry: dict) -> bool:
    """Return True if `cal_entry` matches the category's granularity (never apply gene-level
    external carrier prevalence onto a multi-variant sub-category like IDH2_R172 or NRAS_G13)."""
    gran = str(cal_entry.get("label_granularity") or "").strip().lower()
    if gran == "variant-level":
        return True
    if gran == "gene-level":
        # Whole-gene categories (no '_' variant suffix, e.g. ASXL1, BCOR, SRSF2, STAG2, TET2)
        # and >99%-single-hotspot canonical AML genes (NPM1_exon12_frameshift, IDH1_R132) match.
        return ("_" not in str(cat or "")) or (str(cat or "") in _CANONICAL_SINGLE_VARIANT_CATEGORIES)
    # Legacy/unit-test fixtures without an explicit label_granularity field remain compatible.
    return True


def calibrate_predictions(preds: list[dict], cal: dict | None, units=None) -> tuple[list[dict], dict | None]:
    """Calibrate mutation prediction records in-place and return `(preds, calibration_meta)`."""
    cats = (cal or {}).get("categories", {})
    by_name, by_cat = units if units is not None else _adapter_units()
    used_oof_platt = False
    used_external_cal = False

    for r in preds or []:
        cat = str(r.get("mutation") or "")
        src, p = str(r.get("source", "")), r.get("probability")
        conf = str(r.get("confidence", ""))
        ca = r.get("cohort_adapter") or {}
        shipped = src.startswith("bulk_rna (BeatAML-trained") and "re-referenced" not in src
        c = cats.get(cat)
        gran_matched = bool(c and _is_granularity_matched(cat, c))

        # Abstain guard FIRST so abstained categories never carry misleading external AUROC badges (Round 5 L1).
        if conf.startswith("abstain"):
            r["calibrated_probability"] = None
            r["calibration_scope"] = "abstained"
            r["calibration_basis"] = r.get("calibration_basis") or "abstained: model CV accuracy below reliability floor"
            continue

        if c and isinstance(c.get("auroc"), (int, float)):
            if gran_matched:
                r["external_auroc"] = round(float(c["auroc"]), 3)
                r["external_n"] = c.get("n")
                r["external_carriers"] = c.get("carriers")
            else:
                r["external_gene_auroc"] = round(float(c["auroc"]), 3)
                r["external_gene_n"] = c.get("n")
                r["external_gene_carriers"] = c.get("carriers")
                r["external_auroc"] = None

        if shipped and c and float(c.get("a", 0.0)) > 0 and float(c.get("auroc", 1.0)) >= 0.60 and isinstance(p, (int, float)):
            q = min(max(float(p), 0.001), 0.999)
            p_ext = round(1.0 / (1.0 + math.exp(-(c["a"] * math.log(q / (1.0 - q)) + c["b"]))), 4)
            if gran_matched:
                r["calibrated_probability"] = p_ext
                r["calibration_scope"] = "external"
                r["calibration_basis"] = (
                    "chance %s is mutated; fitted on %d external patients (%d carriers, ext AUROC %.2f)"
                    % (c["gene"], c["n"], c["carriers"], float(c.get("auroc", 0.0)))
                )
                used_external_cal = True
                continue
            else:
                # Gene-level external fit MUST NOT overwrite a variant-specific probability!
                r["external_gene_probability"] = p_ext
                r["external_gene_basis"] = (
                    "gene-level external P(any %s mutation) on %d patients (%d carriers, gene ext AUROC %.2f; "
                    "NOT applied to variant-specific %s probability)"
                    % (c["gene"], c["n"], c["carriers"], float(c.get("auroc", 0.0)), cat)
                )
                if isinstance(r.get("calibrated_probability"), (int, float)):
                    r["calibration_scope"] = "internal_beataml_variant_oof"
                    used_oof_platt = True
                    continue

        if shipped and isinstance(r.get("calibrated_probability"), (int, float)):
            r["calibration_scope"] = "internal_beataml_only"
            used_oof_platt = True
            continue

        r["calibrated_probability"] = None
        if not isinstance(p, (int, float)):
            r["calibration_basis"] = "no score"
            continue
        if src.startswith("cohort adapter") or "re-referenced" in src:
            u = by_name.get(ca.get("unit")) or by_cat.get(cat)
            auc = None if u is None else (u.get("cv_auroc") if src.startswith("cohort adapter") else u.get("shipped_auroc"))
            if u and auc and u.get("n"):
                r["calibrated_probability"] = round(binormal_probability(p, auc, u["n_pos"] / u["n"]), 4)
                r["calibration_scope"] = "cohort_adapter_binormal"
                r["calibration_basis"] = (
                    "chance %s is present; from the cohort model's held-out AUROC %.2f and carrier rate "
                    "%d/%d (binormal)" % (u["name"], auc, u["n_pos"], u["n"])
                )
            else:
                r["calibration_basis"] = "cohort-adapter call without a stored held-out accuracy"
            continue
        r["calibration_scope"] = "uncalibrated"
        r["calibration_basis"] = "too few carriers in the external cohorts to calibrate"

    if used_external_cal and used_oof_platt:
        cal_meta = {
            "method": "hybrid_external_plus_oof_platt",
            "basis": ("External Platt (TCGA-LAML + 32266596) ONLY where label granularity matches "
                      "(variant-level FLT3_ITD and whole-gene categories); variant-specific BeatAML "
                      "internal OOF Platt retained for sub-gene variants so gene-level prevalence never "
                      "inflates rare-variant probabilities."),
            "external_validation": (cal or {}).get("meta"),
        }
    elif used_oof_platt and not used_external_cal:
        cal_meta = {
            "method": "oof_platt",
            "basis": "BeatAML2 internal out-of-fold Platt (monotone a > 0, cohort-standardized score)",
            "external_validation": (cal or {}).get("meta"),
        }
    else:
        cal_meta = (cal or {}).get("meta")
    return preds, cal_meta
