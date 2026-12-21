import React, { useState } from "react";
import { X, FileUp, Folder } from "lucide-react";

const api = window.mosaic;

export default function AddPatient({ onClose, onStarted }) {
  const [f, setF] = useState({
    name: "", kind: "sc", input: "", bulkColumn: "", mutations: "", age: "", eln: "",
    sex: "", wbc: "", blasts_bm: "", blasts_pb: "", induction: "", diseaseStage: "", vcf: "", maf: "", fusions: "", bam: "", bamSame: false, forceAml: false,
  });
  const [bulkCols, setBulkCols] = useState([]);
  const [moreClin, setMoreClin] = useState(false);
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  const set = (k) => (e) => setF((x) => ({ ...x, [k]: e.target ? e.target.value : e }));

  async function pick(kind) {
    const p = await api.pickInput(kind);
    if (!p) return;
    let cols = [];
    if (kind === "bulk" && api.bulkColumns) {
      cols = (await api.bulkColumns(p)) || [];
    }
    setBulkCols(cols);
    setF((x) => ({
      ...x, input: p, bulkColumn: cols.length > 1 ? cols[0] : "",
      name: x.name || p.split(/[\\/]/).pop().replace(/\.(h5ad|h5|tsv|txt|csv|gz)$/i, ""),
    }));
  }

  async function start(e) {
    e.preventDefault(); setErr(""); setBusy(true);
    try {
      const { id } = await api.addPatient(f);
      onStarted(id);
    } catch (x) {
      setErr(String(x.message || x).replace(/^Error invoking remote method '[^']+': (Error: )?/, ""));
      setBusy(false);
    }
  }

  return (
    <div className="modal-back" onMouseDown={(e) => e.target === e.currentTarget && onClose()}>
      <form className="modal" onSubmit={start} aria-label="Add patient">
        <div className="modal-head"><h2>Add patient</h2><button type="button" className="icon-btn" onClick={onClose} aria-label="Close"><X size={18} /></button></div>

        <label className="field"><span>Patient name</span>
          <input autoFocus value={f.name} onChange={set("name")} placeholder="e.g. AML-7" /></label>

        <div className="field"><span>Sample type</span>
          <div className="seg" role="radiogroup">
            <button type="button" role="radio" aria-checked={f.kind === "sc"} className={f.kind === "sc" ? "on" : ""} onClick={() => { setBulkCols([]); setF((x) => ({ ...x, kind: "sc", input: "", bulkColumn: "" })); }}>Single-cell</button>
            <button type="button" role="radio" aria-checked={f.kind === "bulk"} className={f.kind === "bulk" ? "on" : ""} onClick={() => { setBulkCols([]); setF((x) => ({ ...x, kind: "bulk", input: "", bulkColumn: "" })); }}>Bulk RNA</button>
          </div>
          <small className="muted">{f.kind === "sc" ? "A 10x folder (.h5 or MTX), a 10x .h5 (v2/v3), or an .h5ad (gene symbols or Ensembl IDs)." : "A table with one column of gene names and one or more sample columns (counts, TPM or log values)."}</small>
        </div>

        <div className="field"><span>Sample file</span>
          <div className="pick">
            <button type="button" className="btn" onClick={() => pick(f.kind)}><FileUp size={15} /> Choose file</button>
            {f.kind === "sc" && <button type="button" className="btn" onClick={() => pick("scdir")}><Folder size={15} /> Choose 10x folder</button>}
          </div>
          {f.input && <code className="path" title={f.input}>{f.input}</code>}
        </div>

        {f.kind === "bulk" && bulkCols.length > 1 && (
          <label className="field"><span>Sample column <em>({bulkCols.length} found in table)</em></span>
            <select value={f.bulkColumn} onChange={set("bulkColumn")}>
              {bulkCols.map((c) => <option key={c} value={c}>{c}</option>)}
            </select>
          </label>
        )}

        <label className="field"><span>Sequenced mutations <em>(optional)</em></span>
          <input value={f.mutations} onChange={set("mutations")} placeholder="e.g. NPM1, FLT3-ITD" /></label>

        <div className="row3">
          <label className="field"><span>Age at diagnosis <em>(optional)</em></span>
            <input type="number" min="0" max="120" value={f.age} onChange={set("age")} /></label>
          <label className="field"><span>ELN risk <em>(optional)</em></span>
            <select value={f.eln} onChange={set("eln")}>
              <option value="">unknown</option><option value="Favorable">Favorable</option>
              <option value="Intermediate">Intermediate</option><option value="Adverse">Adverse</option>
            </select></label>
          <label className="field"><span>Induction intent <em>(recommended)</em></span>
            <select value={f.induction} onChange={set("induction")}>
              <option value="">unknown (pooled)</option>
              <option value="intensive">Intensive chemo (7+3)</option>
              <option value="non_intensive">Non-intensive / HMA+Ven</option>
            </select></label>
        </div>

        <button type="button" className="btn ghost small" onClick={() => setMoreClin((v) => !v)}>
          {moreClin ? "Hide extra clinical & sequencing details" : "More clinical & sequencing details (WBC, blasts, sex, VCF/fusions, RNA reads, --force-aml)…"}
        </button>

        {moreClin && (
          <div className="clin-more">
            <div className="row3">
              <label className="field"><span>Disease origin <em>(optional)</em></span>
                <select value={f.diseaseStage} onChange={set("diseaseStage")}>
                  <option value="">unknown</option>
                  <option value="denovo">De novo AML</option>
                  <option value="relapse">Relapsed / refractory</option>
                  <option value="secondary">Secondary / post-MDS / t-AML</option>
                </select></label>
              <label className="field"><span>Sex <em>(optional)</em></span>
                <select value={f.sex} onChange={set("sex")}>
                  <option value="">unknown</option><option value="Female">Female</option><option value="Male">Male</option>
                </select></label>
              <label className="field"><span>WBC (×10⁹/L)</span>
                <input type="number" step="0.1" min="0" max="1000" value={f.wbc} onChange={set("wbc")} placeholder="e.g. 25" /></label>
            </div>
            <div className="row2">
              <label className="field"><span>BM blasts (%)</span>
                <input type="number" step="1" min="0" max="100" value={f.blasts_bm} onChange={set("blasts_bm")} placeholder="0–100" /></label>
              <label className="field"><span>PB blasts (%)</span>
                <input type="number" step="1" min="0" max="100" value={f.blasts_pb} onChange={set("blasts_pb")} placeholder="0–100" /></label>
            </div>
            <div className="row3">
              <div className="field"><span>Somatic VCF <em>(optional)</em></span>
                <div className="pick">
                  <button type="button" className="btn small" onClick={async () => { const p = await api.pickInput("vcf"); if (p) setF((x) => ({ ...x, vcf: p })); }}><FileUp size={13} /> Choose VCF</button>
                  {f.vcf && <button type="button" className="btn ghost small" onClick={() => setF((x) => ({ ...x, vcf: "" }))}>Clear</button>}
                </div>
                {f.vcf && <code className="path" title={f.vcf}>{f.vcf.split(/[\\/]/).pop()}</code>}
              </div>
              <div className="field"><span>Somatic MAF <em>(optional)</em></span>
                <div className="pick">
                  <button type="button" className="btn small" onClick={async () => { const p = await api.pickInput("vcf"); if (p) setF((x) => ({ ...x, maf: p })); }}><FileUp size={13} /> Choose MAF</button>
                  {f.maf && <button type="button" className="btn ghost small" onClick={() => setF((x) => ({ ...x, maf: "" }))}>Clear</button>}
                </div>
                {f.maf && <code className="path" title={f.maf}>{f.maf.split(/[\\/]/).pop()}</code>}
              </div>
              <div className="field"><span>RNA Fusions TSV <em>(Arriba / STAR)</em></span>
                <div className="pick">
                  <button type="button" className="btn small" onClick={async () => { const p = await api.pickInput("fusions"); if (p) setF((x) => ({ ...x, fusions: p })); }}><FileUp size={13} /> Choose fusions</button>
                  {f.fusions && <button type="button" className="btn ghost small" onClick={() => setF((x) => ({ ...x, fusions: "" }))}>Clear</button>}
                </div>
                {f.fusions && <code className="path" title={f.fusions}>{f.fusions.split(/[\\/]/).pop()}</code>}
              </div>
            </div>
            <div className="field" data-bam-field><span>This patient's RNA-seq reads <em>(optional, .bam with its .bai index)</em></span>
              <div className="pick">
                <button type="button" className="btn small" onClick={async () => { const p = await api.pickInput("bam"); if (p) setF((x) => ({ ...x, bam: p, bamSame: false })); }}><FileUp size={13} /> Choose BAM</button>
                {f.bam && <button type="button" className="btn ghost small" onClick={() => setF((x) => ({ ...x, bam: "", bamSame: false }))}>Clear</button>}
              </div>
              {f.bam && <code className="path" title={f.bam}>{f.bam.split(/[\\/]/).pop()}</code>}
              <span className="muted small">The reads themselves are checked for hotspot mutations, the NPM1 insertion, FLT3-ITD, truncating, missense and in-frame variants and the exon junctions of the common AML fusions (inv(16), t(8;21), PML::RARA, KMT2A), and added to the expression result. Takes about a minute; nothing leaves this computer.</span>
              {f.bam && (
                <label style={{ display: "flex", alignItems: "flex-start", gap: 8, marginTop: 4 }} data-bam-same>
                  <input type="checkbox" checked={Boolean(f.bamSame)} onChange={(e) => setF((x) => ({ ...x, bamSame: e.target.checked }))} />
                  <span>These reads are from the same specimen as the expression file. The app cannot check this, and reads from another patient would give wrong likelihoods.</span>
                </label>
              )}
            </div>
            <label className="field" style={{ flexDirection: "row", alignItems: "center", gap: 8, marginTop: 6 }}>
              <input type="checkbox" checked={Boolean(f.forceAml)} onChange={(e) => setF((x) => ({ ...x, forceAml: e.target.checked }))} />
              <span>Confirmed AML — bypass healthy-marrow control gate (<code>--force-aml</code>)</span>
            </label>
          </div>
        )}

        {err && <div className="error" role="alert">{err}</div>}
        <div className="modal-foot">
          <span className="muted small">Runs on this computer. Takes about 1 to 5 minutes.</span>
          <button type="button" className="btn ghost" onClick={onClose}>Cancel</button>
          <button className="btn primary" disabled={busy || !f.input || !f.name.trim() || (Boolean(f.bam) && !f.bamSame)}>{busy ? "Starting…" : "Start analysis"}</button>
        </div>
      </form>
    </div>
  );
}
