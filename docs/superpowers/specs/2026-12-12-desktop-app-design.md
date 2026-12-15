# MOSAIC-AML desktop app: design (approved 2026-12-12)

## Intent
Replace the old decision board (`gui/mosaic_board.html` + `gui_server.py`) with a desktop app in which a user adds a
patient and the whole analysis runs on their own computer: no cluster, no server, no data leaving the machine.
For the lab and the PI to run a patient end to end on a laptop and read a clear report.

## Goals
- Home: patient list (headline per patient: predicted mutations, remission chance, risk) and **Add patient**
  (10x folder/.h5 or .h5ad single-cell sample, or a bulk expression table; optional known mutations), with live progress.
- Patient page, in order: Summary (3 to 5 findings) · Mutations (calibrated probability, "confirm by sequencing") ·
  Treatment (remission probability with its range, mutation-linked drug options) · Survival (curve, risk group) ·
  Evidence (plots behind each call).
- One-click PDF report export.
- Everything local; AI narration removed.

## Non-goals / anti-goals
- No cluster submission, no network calls with patient data, no bundled API key.
- Not a rewrite of the analysis: the app drives the existing pipeline (`pipeline/ingest_patient.py`).

## Constraints
- Analysis in Python (numpy, pandas, scipy, scikit-learn 1.9.1 pickles, anndata/h5py); the app bundles a Python runtime.
- Drug ranking (COMPASS) needs `aml-bakeoff/bundle_data.npz`, which is only on the cluster: shown as unavailable until
  the file is copied in.

## Approaches
1. **Electron + bundled Python engine driven as a subprocess (chosen).** Reuses the pipeline unchanged; the UI is new.
2. Electron UI over a local Python HTTP server: an open port for no gain.
3. Port the analysis to JavaScript: rewrites validated models; rejected.

## Decided
Electron with a bundled Python; Windows installer first; AI narration removed; calibrated call probability shown.

## Left to the builder
UI framework, styling, how progress is reported, calibration fitting details, packaging layout.
