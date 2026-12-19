#!/usr/bin/env bash
# Runs a packaged MOSAIC-AML on two synthetic patients, using only the Python that ships inside it, and checks the
# reports: a bulk patient with an RNA fusion TSV, and a single-cell patient. CI runs it twice: on win-unpacked and on
# the app the NSIS installer put on disk, so the installer itself is tested and not only the folder it was built from.
#
#   scripts/smoke-packaged.sh <folder holding MOSAIC-AML.exe and resources/> <empty work folder>
set -euo pipefail

APP="$(cd "$1" && pwd)"
mkdir -p "$2"
WORK="$(cd "$2" && pwd)"
EXE="$APP/MOSAIC-AML.exe"
PY="$APP/resources/python/python.exe"
[ -f "$EXE" ] || { echo "no MOSAIC-AML.exe in $APP"; exit 1; }
[ -f "$PY" ] || { echo "no bundled python.exe in $APP/resources"; exit 1; }
export PIPE_DIR="$(cygpath -m "$APP/resources/mosaic/pipeline")"
export WORK_DIR="$(cygpath -m "$WORK")"

"$PY" -c "import os, sys; sys.path.insert(0, os.environ['PIPE_DIR']); import ingest_patient, predict_drugs, survival_layer, control_gate, bulk_fusion_gate_layer, sc_mil_gate, clinical_response_layer; from amlmm.modalities import vcf_fusion_ingest; print('engine imports ok')"

# a bulk patient WITH VCF + RNA fusion TSV end to end on the bundled Python only
"$PY" - <<'EOF'
import os, sys, pickle, numpy as np
pipe, work = os.environ["PIPE_DIR"], os.environ["WORK_DIR"]
sys.path.insert(0, pipe)
bp = pickle.load(open(os.path.join(pipe, "bulk_mutation_predictor.pkl"), "rb"))
inv = {e: s for s, e in bp.sym2ens.items()}
rng = np.random.default_rng(0)
# A profile drawn from the stored BeatAML reference mean passes the input check, so the report that is built and printed is a
# full one. (A flat random table fails the check, and a failed check folds the model sections out of the PDF: 2 pages, not 9.)
counts = rng.poisson(20.0 * np.exp(1.5 * np.asarray(bp.refs["beataml"][0], float)))
with open(os.path.join(work, "smoke_bulk.tsv"), "w") as f:
    f.write("gene\tcounts\n")
    for g, v in zip(bp.genes, counts):
        f.write("%s\t%d\n" % (inv.get(g, g), v))
with open(os.path.join(work, "smoke_fusions.tsv"), "w") as f:
    f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
    f.write("PML\tRARA\t12\t10\t8\thigh\n")
EOF
MOSAIC_DATA_DIR="$WORK_DIR/smoke_data" MOSAIC_TEST_OUT="$WORK_DIR/smoke.json" \
  MOSAIC_TEST_ADD="{\"name\":\"smoke\",\"kind\":\"bulk\",\"input\":\"$WORK_DIR/smoke_bulk.tsv\",\"fusions\":\"$WORK_DIR/smoke_fusions.tsv\",\"age\":62}" \
  timeout 600 "$EXE" || true
cat "$WORK/smoke.json"
node -e "const fs=require('fs'), path=require('path'); const W=process.env.WORK_DIR; const r=JSON.parse(fs.readFileSync(path.join(W,'smoke.json'),'utf8')); if (r.meta.state !== 'done' || !r.report) { console.error('smoke test failed: ' + r.meta.message); process.exit(1) } const rep=JSON.parse(fs.readFileSync(path.join(W, 'smoke_data', r.meta.id, 'run', 'patient_report.json'), 'utf8')); const log=fs.readFileSync(path.join(W, 'smoke_data', r.meta.id, 'run', 'engine.log'), 'utf8'); if (/WARN .* skipped:/i.test(log)) { console.error('bulk smoke had skipped layer:\n' + log); process.exit(1); } if (!rep.drug_response?.available || !rep.survival?.available || !rep.bulk_fusion_predictions?.available || !rep.sequencing_ingest?.emergency_apl || !rep.calibration_applied_in_pipeline || !rep.treatment_response?.some((x) => x.name === 'intensive_cr' && x.available)) { console.error('bulk smoke missing required layers'); process.exit(1); }"

# The window and the PDF of that bulk patient: the installed app must draw the patient page and print its report.
# (A broken dist/, preload or print route passes the engine checks above and would still be published without this.)
BULK_ID="$(node -e "console.log(JSON.parse(require('fs').readFileSync(process.env.WORK_DIR + '/smoke.json','utf8')).meta.id)")"
MOSAIC_DATA_DIR="$WORK_DIR/smoke_data" MOSAIC_PDF_TEST="$BULK_ID" MOSAIC_PDF_OUT="$WORK_DIR/smoke_report.pdf" timeout 120 "$EXE" || { echo "PDF export failed"; exit 1; }
# Git Bash rewrites an environment value that looks like a POSIX path ("/patient/x" becomes "C:/Program Files/Git/patient/x"),
# which silently sent the window to the home screen; MSYS2_ENV_CONV_EXCL keeps this one value as written.
MSYS2_ENV_CONV_EXCL="MOSAIC_SNAPSHOT_HASH" MOSAIC_DATA_DIR="$WORK_DIR/smoke_data" MOSAIC_SNAPSHOT="$WORK_DIR/smoke_window.png" MOSAIC_SNAPSHOT_HASH="/patient/$BULK_ID" MOSAIC_SNAPSHOT_WAIT=6000 \
  timeout 120 "$EXE" || { echo "window snapshot failed"; exit 1; }
node -e "const fs=require('fs'); const W=process.env.WORK_DIR; const pdf=fs.readFileSync(W+'/smoke_report.pdf'); if (pdf.slice(0,5).toString() !== '%PDF-' || pdf.length < 100000) { console.error('PDF too small or not a PDF: ' + pdf.length + ' bytes'); process.exit(1) } const pages=(pdf.toString('latin1').match(/\/Type\s*\/Page(?!\w)/g)||[]).length; if (pages < 3) { console.error('the PDF has ' + pages + ' page(s); a patient report is several (an error page or a half-drawn report is one)'); process.exit(1) } const png=fs.readFileSync(W+'/smoke_window.png'); if (png.slice(1,4).toString() !== 'PNG' || png.length < 40000) { console.error('window screenshot looks blank: ' + png.length + ' bytes'); process.exit(1) } console.log('pdf ' + pdf.length + ' bytes, ' + pages + ' pages, window ' + png.length + ' bytes')"

# a single-cell patient end to end on the bundled Python only: synthetic .h5ad over reference + model genes
"$PY" - <<'EOF'
import os, sys, pickle, numpy as np, anndata as ad
pipe, work = os.environ["PIPE_DIR"], os.environ["WORK_DIR"]
sys.path.insert(0, pipe)
from amlmm import scrna
ref = scrna.load_reference()
bp = pickle.load(open(os.path.join(pipe, "bulk_mutation_predictor.pkl"), "rb"))
inv = {e: s for s, e in bp.sym2ens.items()}
genes = list(dict.fromkeys(list(ref.index[:400]) + [inv.get(g, g) for g in bp.genes]))
rng = np.random.default_rng(1)
a = ad.AnnData(X=rng.poisson(2, size=(60, len(genes))).astype(np.float32))
a.obs_names = [f"C{i}" for i in range(60)]
a.var_names = genes
a.write_h5ad(os.path.join(work, "smoke_sc.h5ad"))
EOF
MOSAIC_DATA_DIR="$WORK_DIR/smoke_data" MOSAIC_TEST_OUT="$WORK_DIR/smoke_sc.json" \
  MOSAIC_TEST_ADD="{\"name\":\"smoke-sc\",\"kind\":\"sc\",\"input\":\"$WORK_DIR/smoke_sc.h5ad\",\"age\":64,\"eln\":\"Adverse\",\"induction\":\"non_intensive\"}" \
  timeout 600 "$EXE" || true
cat "$WORK/smoke_sc.json"
node -e "const fs=require('fs'), path=require('path'); const W=process.env.WORK_DIR; const r=JSON.parse(fs.readFileSync(path.join(W,'smoke_sc.json'),'utf8')); if (r.meta.state !== 'done' || !r.report) { console.error('sc smoke test failed: ' + r.meta.message); process.exit(1) } const rep=JSON.parse(fs.readFileSync(path.join(W, 'smoke_data', r.meta.id, 'run', 'patient_report.json'), 'utf8')); const log=fs.readFileSync(path.join(W, 'smoke_data', r.meta.id, 'run', 'engine.log'), 'utf8'); if (/WARN .* skipped:/i.test(log)) { console.error('sc smoke had skipped layer:\n' + log); process.exit(1); } if (!rep.drug_response?.available || !rep.survival?.available || !rep.control_gate?.mil_multiplatform?.available || !rep.bulk_fusion_predictions?.available || !rep.treatment_response?.some((x) => x.name === 'intensive_cr' && x.available)) { console.error('sc smoke missing required layers'); process.exit(1); }"
echo "smoke ok: $APP"
