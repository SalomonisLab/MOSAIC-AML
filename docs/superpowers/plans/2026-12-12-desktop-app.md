# MOSAIC-AML Desktop App Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** An Electron desktop app in `desktop/` that adds a patient and runs the full MOSAIC analysis on device, then shows a new report UI and exports a PDF.

**Architecture:** Electron main process owns a patient store under `app.getPath("userData")/patients` and runs one Python job per ingest (`desktop/engine/mosaic_engine.py`, which calls `pipeline/ingest_patient.py` with `--no-llm` and adds calibrated probabilities). Progress streams back as JSON lines on stdout. The React renderer talks only to a `window.mosaic` preload API.

**Tech Stack:** Electron 38, React 18, Vite 6, electron-builder 26 (all from the local npm cache, installed with `--offline`); Python 3.12 with numpy, pandas, scipy, scikit-learn 1.9.1, anndata 0.13.4, h5py 3.16.0 (the runtime on this machine). <!-- rigor-provenance: ignore scikit-learn -->

**Spec:** `docs/superpowers/specs/2026-12-12-desktop-app-design.md`

## Global Constraints
- No network access with patient data; no API key in the app; `--no-llm` on every run.
- Nothing is downloaded: `npm install --offline`; Python packaging copies the local Python 3.12 install.
- RESEARCH DECISION SUPPORT, not medical advice: shown on every patient page and in the PDF.
- Commits only when the user asks.

## Review Focus
1. A bulk table with an unexpected layout (genes in columns, 2 or more sample columns, Ensembl IDs): the job fails with the pipeline's message shown, not a hang.
2. Python missing or crashing at start: the Add-patient dialog shows the error and the job is marked failed.
3. Two patients with the same name: the second gets its own folder, nothing overwritten.
4. A report missing a section (bulk has no composition; drugs unavailable): that section says why, the page still renders.
5. Closing the app mid-job: the Python process is killed; the patient shows as failed on next start.

---

### Task 1: Engine wrapper and calibration
**Files:** Create `desktop/engine/mosaic_engine.py`, `desktop/engine/fit_calibration.py`, `desktop/engine/calibration.json`, `desktop/engine/test_engine.py`
**Interfaces — Produces:**
- CLI `python mosaic_engine.py ingest --kind {bulk,sc} --input PATH --name NAME --out-root DIR [--mutations CSV] [--age N] [--eln LABEL]`; stdout JSON lines `{"event":"progress","stage":str,"message":str,"pct":int}` then `{"event":"done","run_dir":str}` or `{"event":"error","message":str}`; exit 0/1.
- `calibrate_report(report: dict, cal: dict) -> dict` adds `calibrated_probability` (float|None) and `calibration_basis` to each `mutation_predictions[i]`.
- `calibration.json`: `{category: {"gene": str, "a": float, "b": float, "n": int, "carriers": int}}`, p = sigmoid(a * logit(clip(percentile)) + b), fitted on the shipped caller's cohort-referenced scores in 32266596 (ref "sc") and TCGA-LAML (ref "beataml") against gene-level labels; categories with < 8 carriers omitted.
- [ ] Test: `test_calibrate_report_adds_probability` (known a, b, percentile 0.9 → expected value) and `test_ingest_bad_input_emits_error` (missing file → last line `event == "error"`, exit 1). Run `py -3.12 -m pytest desktop/engine -q`, expect FAIL, implement, expect PASS.

### Task 2: Electron shell, engine bridge, patient store
**Files:** Create `desktop/package.json`, `desktop/vite.config.js`, `desktop/electron/main.js`, `desktop/electron/preload.js`, `desktop/electron/store.js`, `desktop/electron/jobs.js`, `desktop/test/store.test.mjs`
**Interfaces — Produces** (`window.mosaic`): `listPatients(): Promise<PatientSummary[]>`, `getReport(id): Promise<object>`, `pickInput(kind): Promise<string|null>`, `addPatient({name, kind, input, mutations, age, eln}): Promise<{id}>`, `onJob(cb)` events `{id, stage, message, pct, state}`, `deletePatient(id)`, `exportPdf(id): Promise<string|null>`.
- `PatientSummary = {id, name, created, state: "running"|"done"|"failed", kind, headline: {mutations: string[], remission: number|null, risk: string|null}}`
- Store: `userData/patients/<id>/{meta.json, run/patient_report.json}`; id = slug(name) + "-" + 6 random hex.
- [ ] Test (node:test): `uniqueIds`, `summaryFromReport` (bulk fixture → headline), `staleRunningBecomesFailed`. Run `node --test desktop/test`, FAIL → implement → PASS.

### Task 3: Renderer UI
**Files:** Create `desktop/index.html`, `desktop/src/main.jsx`, `desktop/src/App.jsx`, `desktop/src/styles.css`, `desktop/src/views/{PatientList,AddPatient,PatientPage}.jsx`, `desktop/src/sections/{Summary,Mutations,Treatment,Survival,Evidence}.jsx`, `desktop/src/lib/report.js`, `desktop/test/report.test.mjs`
**Interfaces — Consumes:** Task 2 API. **Produces:** `report.js` pure helpers `summaryFindings(report) -> string[]` (3 to 5), `mutationRows(report) -> rows sorted by calibrated probability`, `survivalCurve(report) -> [{years, p}]`.
- Light and dark themes; every section renders its own "not available: <reason>" state.
- [ ] Test: `summaryFindings` on bulk and sc fixtures returns 3 to 5 strings; `mutationRows` puts calibrated present calls first.

### Task 4: PDF export and packaging
**Files:** Modify `desktop/electron/main.js`; create `desktop/scripts/bundle-python.mjs`, `desktop/electron-builder.yml`
- PDF: hidden window loads `index.html#/print/<id>`, `webContents.printToPDF`, save dialog.
- Bundle: copy Python 3.12 (python.exe, DLLs, stdlib, and only numpy, pandas, scipy, sklearn, joblib, threadpoolctl, anndata, h5py and their deps) plus `pipeline/` and the marrow reference into `resources/`; NSIS installer.
- [ ] Verify: `npm run dist` builds the installer; the unpacked app adds the bulk test patient with system Python hidden from PATH.
