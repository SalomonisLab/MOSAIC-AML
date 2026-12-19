import React, { useEffect, useRef, useState } from "react";
import { FileDown, Trash2, RotateCcw, Loader2, AlertTriangle } from "lucide-react";
import { Summary, Sequencing, Mutations, Treatment, Survival, Evidence, QcGate } from "../sections/Sections.jsx";
import ErrorBoundary from "../components/ErrorBoundary.jsx";
import { ReportBanners, MetaLine, VersionLine, FailedCard } from "../components/ReportMeta.jsx";
import { RerunChanges, RerunError } from "../components/RerunBanner.jsx";
import { confirmForceAml, describeFailure, bridgeMessage } from "../lib/report.js";
import { DISCLAIMER } from "../lib/credits.js";
import { go } from "../App.jsx";

const api = window.mosaic;
const BASE_TABS = ["Summary", "Mutations", "Treatment", "Survival", "Evidence"];

export default function PatientPage({ id, live, onChanged, plan }) {
  const [meta, setMeta] = useState(null);
  const [loaded, setLoaded] = useState(false);
  const [report, setReport] = useState(null);
  const [saved, setSaved] = useState("");
  const [appVersion, setAppVersion] = useState("");
  const [changes, setChanges] = useState(null);       // what a re-run changed, when this patient was re-run on a newer version
  const [changesHidden, setChangesHidden] = useState(false);
  const refs = useRef({});

  useEffect(() => { Promise.resolve(api.appInfo()).then((i) => setAppVersion((i && i.version) || "")).catch(() => {}); }, []);

  async function load() {
    setLoaded(false);
    const m = await api.getMeta(id);
    setMeta(m);
    if (m && m.state === "done") {
      setReport(await api.getReport(id));
      try { setChanges((m.rerun && (await api.getChanges(id))) || null); } catch { setChanges(null); }
    } else {
      setReport(null);
      setChanges(null);
    }
    setChangesHidden(false);
    setLoaded(true);
  }
  useEffect(() => { load(); }, [id]);
  useEffect(() => { if (live && live.state !== "running") load(); }, [live && live.state]);

  if (!loaded) return <div className="page"><p className="muted">Loading…</p></div>;
  if (!meta) return <div className="page"><div className="card failed"><AlertTriangle size={18} /><div><b>Patient not found.</b><div className="small muted">This patient record may have been deleted.</div></div></div></div>;
  const state = (live && live.state === "running") ? "running" : (meta.state === "running" ? "running" : (live ? live.state : meta.state));

  const eligible = plan && plan.eligible.some((e) => e.id === id);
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
      setSaved(`PDF export failed: ${describeFailure(bridgeMessage(e), "the PDF could not be made.").text}`);
    }
  }

  return (
    <div className="page">
      <header className="phead">
        <div>
          <h1>{meta.name}</h1>
          <MetaLine meta={meta} report={state === "done" ? report : null} whenLabel="added" when={meta.created} />
          {state === "done" && report && <VersionLine report={report} appVersion={appVersion} />}
        </div>
        <div className="actions">
          {state === "done" && report && report.control_gate && report.control_gate.call === "control" && !meta.forceAml && (
            <button className="btn" onClick={async () => { if (!confirmForceAml((m) => window.confirm(m))) return; setReport(null); await api.retryPatient(id, { forceAml: true }); onChanged(); await load(); }} title="Re-run with --force-aml if this is a clinically confirmed AML sample">
              <RotateCcw size={15} /> Re-run as confirmed AML
            </button>
          )}
          {state === "done" && eligible && (
            <button className="btn" onClick={() => api.rerunStart([id])} title="This report was made by an older version of the app; run it again with the current one. The earlier result is kept.">
              <RotateCcw size={15} /> Re-run on v{plan.current}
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

      {state === "failed" && <FailedCard message={(live && live.message) || meta.message} />}

      {state === "done" && !report && (
        <div className="card failed"><AlertTriangle size={18} />
          <div><b>Report file could not be read.</b><div className="small muted">The saved patient_report.json is missing or corrupted. Try running the analysis again.</div></div></div>)}

      {state === "done" && report && (<>
        <RerunError meta={meta} version={appVersion} />
        {!changesHidden && <RerunChanges changes={changes} meta={meta} onHide={() => setChangesHidden(true)} />}
        <ReportBanners meta={meta} report={report} />
        <div className="disclaimer">{DISCLAIMER}</div>
        <nav className="tabs">{(report.sequencing_ingest ? ["Summary", "Sequencing", ...BASE_TABS.slice(1)] : BASE_TABS).map((t) => <button key={t} onClick={() => refs.current[t]?.scrollIntoView({ behavior: "smooth", block: "start" })}>{t}</button>)}</nav>
        <div ref={(e) => (refs.current.Summary = e)}><ErrorBoundary title="The Summary could not be drawn."><Summary report={report} showQc={false} /></ErrorBoundary></div>
        <div ref={(e) => (refs.current.Sequencing = e)}><ErrorBoundary title="The Sequencing section could not be drawn."><Sequencing report={report} /></ErrorBoundary></div>
        <div ref={(e) => (refs.current.Mutations = e)}><ErrorBoundary title="The Mutations section could not be drawn."><QcGate report={report} title="Mutations"><Mutations report={report} /></QcGate></ErrorBoundary></div>
        <div ref={(e) => (refs.current.Treatment = e)}><ErrorBoundary title="The Treatment section could not be drawn."><QcGate report={report} title="Treatment"><Treatment report={report} /></QcGate></ErrorBoundary></div>
        <div ref={(e) => (refs.current.Survival = e)}><ErrorBoundary title="The Survival section could not be drawn."><QcGate report={report} title="Survival"><Survival report={report} /></QcGate></ErrorBoundary></div>
        <div ref={(e) => (refs.current.Evidence = e)}><ErrorBoundary title="The Evidence section could not be drawn."><Evidence report={report} /></ErrorBoundary></div>
      </>)}
    </div>
  );
}
