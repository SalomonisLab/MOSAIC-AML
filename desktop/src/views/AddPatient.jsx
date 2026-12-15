import React, { useState } from "react";
import { X, FileUp, Folder } from "lucide-react";

const api = window.mosaic;

export default function AddPatient({ onClose, onStarted }) {
  const [f, setF] = useState({ name: "", kind: "sc", input: "", mutations: "", age: "", eln: "" });
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  const set = (k) => (e) => setF((x) => ({ ...x, [k]: e.target ? e.target.value : e }));

  async function pick(kind) {
    const p = await api.pickInput(kind);
    if (p) setF((x) => ({ ...x, input: p, name: x.name || p.split(/[\\/]/).pop().replace(/\.(h5ad|h5|tsv|txt|csv|gz)$/i, "") }));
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
            <button type="button" role="radio" aria-checked={f.kind === "sc"} className={f.kind === "sc" ? "on" : ""} onClick={() => setF((x) => ({ ...x, kind: "sc", input: "" }))}>Single-cell</button>
            <button type="button" role="radio" aria-checked={f.kind === "bulk"} className={f.kind === "bulk" ? "on" : ""} onClick={() => setF((x) => ({ ...x, kind: "bulk", input: "" }))}>Bulk RNA</button>
          </div>
          <small className="muted">{f.kind === "sc" ? "A 10x folder or filtered_feature_bc_matrix.h5, or an .h5ad with gene-level counts." : "A table with one column of gene names and one column of values (counts, TPM or log values)."}</small>
        </div>

        <div className="field"><span>Sample file</span>
          <div className="pick">
            <button type="button" className="btn" onClick={() => pick(f.kind)}><FileUp size={15} /> Choose file</button>
            {f.kind === "sc" && <button type="button" className="btn" onClick={() => pick("scdir")}><Folder size={15} /> Choose 10x folder</button>}
          </div>
          {f.input && <code className="path" title={f.input}>{f.input}</code>}
        </div>

        <label className="field"><span>Sequenced mutations <em>(optional)</em></span>
          <input value={f.mutations} onChange={set("mutations")} placeholder="e.g. NPM1, FLT3-ITD" /></label>

        <div className="row2">
          <label className="field"><span>Age at diagnosis <em>(optional)</em></span>
            <input type="number" min="0" max="120" value={f.age} onChange={set("age")} /></label>
          <label className="field"><span>ELN risk <em>(optional)</em></span>
            <select value={f.eln} onChange={set("eln")}>
              <option value="">unknown</option><option value="Favorable">Favorable</option>
              <option value="Intermediate">Intermediate</option><option value="Adverse">Adverse</option>
            </select></label>
        </div>

        {err && <div className="error" role="alert">{err}</div>}
        <div className="modal-foot">
          <span className="muted small">Runs on this computer. Takes about 1 to 5 minutes.</span>
          <button type="button" className="btn ghost" onClick={onClose}>Cancel</button>
          <button className="btn primary" disabled={busy || !f.input || !f.name.trim()}>{busy ? "Starting…" : "Start analysis"}</button>
        </div>
      </form>
    </div>
  );
}
