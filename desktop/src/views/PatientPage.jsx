import React, { useEffect, useRef, useState } from "react";
import { FileDown, Trash2, RotateCcw, Loader2, AlertTriangle } from "lucide-react";
import { Summary, Sequencing, Mutations, Treatment, Survival, Evidence } from "../sections/Sections.jsx";
import { go } from "../App.jsx";

const api = window.mosaic;
const BASE_TABS = ["Summary", "Mutations", "Treatment", "Survival", "Evidence"];

export default function PatientPage({ id, live, onChanged }) {
  const [meta, setMeta] = useState(null);
  const [loaded, setLoaded] = useState(false);
  const [report, setReport] = useState(null);
  const [saved, setSaved] = useState("");
  const refs = useRef({});

  async function load() {
    setLoaded(false);
    const m = await api.getMeta(id);
    setMeta(m);
    if (m && m.state === "done") {
      setReport(await api.getReport(id));
    } else {
      setReport(null);
    }
    setLoaded(true);
  }
  useEffect(() => { load(); }, [id]);
  useEffect(() => { if (live && live.state !== "running") load(); }, [live && live.state]);

  if (!loaded) return <div className="page"><p className="muted">Loading…</p></div>;
  if (!meta) return <div className="page"><div className="card failed"><AlertTriangle size={18} /><div><b>Patient not found.</b><div className="small muted">This patient record may have been deleted.</div></div></div></div>;
  const state = (live && live.state === "running") ? "running" : (meta.state === "running" ? "running" : (live ? live.state : meta.state));

  async function del() {
    if (!window.confirm(`Delete ${meta.name} and its report from this computer?`)) return;
    await api.deletePatient(id); onChanged(); go("/");
  }
  async function pdf() {
    setSaved("Preparing PDF…");
    try {
      const p = await api.exportPdf(id);
      setSaved(p ? `Saved to ${p}` : "");
    } catch (e) {
      setSaved(`PDF export failed: ${String(e.message || e)}`);
    }
  }

  return (
    <div className="page">
      <header className="phead">
        <div>
          <h1>{meta.name}</h1>
          <div className="muted small">{meta.kind === "sc" ? "Single-cell sample" : "Bulk RNA"} · added {new Date(meta.created).toLocaleString()}
            {meta.bulkColumn ? ` · col ${meta.bulkColumn}` : ""}
            {meta.mutations ? ` · sequenced: ${meta.mutations}` : ""}
            {meta.age != null ? ` · age ${meta.age}` : ""}{meta.sex ? ` · ${meta.sex}` : ""}
            {meta.eln ? ` · ELN ${meta.eln}` : ""}
            {meta.induction ? ` · ${meta.induction.replace(/_/g, "-")} induction` : ""}
            {meta.wbc != null ? ` · WBC ${meta.wbc}` : ""}
            {meta.blasts_bm != null ? ` · BM blasts ${meta.blasts_bm}%` : ""}
            {meta.blasts_pb != null ? ` · PB blasts ${meta.blasts_pb}%` : ""}
            {meta.diseaseStage ? ` · ${meta.diseaseStage}` : ""}
            {meta.vcf ? ` · VCF ${String(meta.vcf).split(/[\\/]/).pop()}` : ""}
            {meta.maf ? ` · MAF ${String(meta.maf).split(/[\\/]/).pop()}` : ""}
            {meta.fusions ? ` · fusions ${String(meta.fusions).split(/[\\/]/).pop()}` : ""}
            {meta.forceAml ? " · control gate overridden (--force-aml)" : ""}</div>
        </div>
        <div className="actions">
          {state === "done" && report && report.control_gate && report.control_gate.call === "control" && !meta.forceAml && (
            <button className="btn" onClick={async () => { setReport(null); await api.retryPatient(id, { forceAml: true }); onChanged(); await load(); }} title="Re-run with --force-aml if this is a clinically confirmed AML sample">
              <RotateCcw size={15} /> Re-run as confirmed AML
            </button>
          )}
          {state === "done" && report && <button className="btn" onClick={pdf}><FileDown size={15} /> Export PDF</button>}
          {state === "failed" && <button className="btn" onClick={async () => { setReport(null); await api.retryPatient(id); onChanged(); await load(); }}><RotateCcw size={15} /> Run again</button>}
          <button className="btn ghost danger" onClick={del} aria-label="Delete patient"><Trash2 size={15} /></button>
        </div>
      </header>
      {saved && <div className="toast">{saved}</div>}

      {state === "running" && (
        <div className="card running"><Loader2 className="spin" size={18} />
          <div><b>Analyzing on this computer…</b><div className="muted small">{(live && live.message) || meta.message || "starting"}</div>
            <div className="bar big"><span style={{ width: `${(live && live.pct) || meta.pct || 2}%` }} /></div></div></div>)}

      {state === "failed" && (
        <div className="card failed"><AlertTriangle size={18} />
          <div><b>The analysis did not finish.</b><div className="small">{(live && live.message) || meta.message}</div></div></div>)}

      {state === "done" && !report && (
        <div className="card failed"><AlertTriangle size={18} />
          <div><b>Report file could not be read.</b><div className="small muted">The saved patient_report.json is missing or corrupted. Try running the analysis again.</div></div></div>)}

      {state === "done" && report && (<>
        <div className="disclaimer">Research decision support, not medical advice. Predicted mutations are hypotheses until sequenced.</div>
        <nav className="tabs">{(report.sequencing_ingest ? ["Summary", "Sequencing", ...BASE_TABS.slice(1)] : BASE_TABS).map((t) => <button key={t} onClick={() => refs.current[t]?.scrollIntoView({ behavior: "smooth", block: "start" })}>{t}</button>)}</nav>
        <div ref={(e) => (refs.current.Summary = e)}><Summary report={report} /></div>
        <div ref={(e) => (refs.current.Sequencing = e)}><Sequencing report={report} /></div>
        <div ref={(e) => (refs.current.Mutations = e)}><Mutations report={report} /></div>
        <div ref={(e) => (refs.current.Treatment = e)}><Treatment report={report} /></div>
        <div ref={(e) => (refs.current.Survival = e)}><Survival report={report} /></div>
        <div ref={(e) => (refs.current.Evidence = e)}><Evidence report={report} /></div>
      </>)}
    </div>
  );
}
