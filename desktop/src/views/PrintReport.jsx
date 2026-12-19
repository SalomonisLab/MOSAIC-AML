import React, { useEffect, useState } from "react";
import { Summary, Sequencing, Mutations, Treatment, Survival, Evidence, QcGate } from "../sections/Sections.jsx";
import { ReportBanners, MetaLine } from "../components/ReportMeta.jsx";
import { schemaInfo, versionLine, LEGACY_REPORT_TEXT } from "../lib/report.js";
import { DISCLAIMER, CREDITS_FOOTER } from "../lib/credits.js";

const api = window.mosaic;

// The main process waits for document.documentElement.dataset.printReady: "1" once the report is drawn, "error" when it
// is missing or cannot be drawn. It never prints a blank page.
export const setPrintReady = (doc, value) => { doc.documentElement.dataset.printReady = value; };
const signal = (value) => setPrintReady(document, value);

// A readable report is an object with something in it; a missing file, a parse failure or a bare value is not.
export const isUsableReport = (r) => Boolean(r) && typeof r === "object" && !Array.isArray(r) && Object.keys(r).length > 0;

// Everything the PDF needs, or {phase: "error"} when the patient or its report is missing or unreadable.
export async function loadPrintData(bridge, id) {
  try {
    const [meta, report, info] = await Promise.all([bridge.getMeta(id), bridge.getReport(id), Promise.resolve(bridge.appInfo()).catch(() => null)]);
    if (!meta || !isUsableReport(report)) return { phase: "error" };
    return { phase: "ok", meta, report, appVersion: (info && info.version) || "" };
  } catch {
    return { phase: "error" };
  }
}

// The PDF layout: every section stacked, light theme.
export function PrintDocument({ meta, report, appVersion }) {
  const legacy = schemaInfo(report).legacy;
  return (
    <div className="print" data-theme="light">
      <header className="print-head">
        <div><div className="brand-name">MOSAIC-AML report</div><h1>{meta.name}</h1>
          <MetaLine meta={meta} report={report} whenLabel="analyzed" when={meta.finished || meta.created} />
        </div>
      </header>
      <ReportBanners meta={meta} report={report} showLegacy={false} />
      {legacy && <div className="warn-box" role="note" data-banner="legacy-note"><span>{LEGACY_REPORT_TEXT}</span></div>}
      <div className="disclaimer">{DISCLAIMER}</div>
      <Summary report={report} showQc={false} printMode /><Sequencing report={report} />
      {/* A failed input check: the model sections, and the Evidence sample check and cell makeup, are left out of the
          PDF, each with a line saying so. */}
      <QcGate report={report} title="Mutations" printMode><Mutations report={report} showAll /></QcGate>
      <QcGate report={report} title="Treatment" printMode><Treatment report={report} printMode /></QcGate>
      <QcGate report={report} title="Survival" printMode><Survival report={report} /></QcGate>
      <Evidence report={report} printMode />
      <footer className="muted small">
        <div data-version-line>{versionLine(report, appVersion)}</div>
        <div>Generated on this computer by MOSAIC-AML desktop. No patient data left the machine.</div>
        <div>{CREDITS_FOOTER}</div>
      </footer>
    </div>
  );
}

class Boundary extends React.Component {
  state = { failed: false };
  static getDerivedStateFromError() { return { failed: true }; }
  componentDidCatch() { signal("error"); }
  render() { return this.state.failed ? <div className="print"><p>This report could not be drawn.</p></div> : this.props.children; }
}

// Says "ready" once the report has been painted (two animation frames after it mounted), unless the page already said "error".
export function announceReady(doc, bridge, raf) {
  raf(() => raf(() => {
    if (doc.documentElement.dataset.printReady === "error") return;
    setPrintReady(doc, "1");
    bridge.printReady();
  }));
}

// Rendered last inside the boundary: it only mounts when every section above it drew without throwing.
export function ReadySignal() {
  useEffect(() => { announceReady(document, api, (cb) => requestAnimationFrame(cb)); }, []);
  return null;
}

// The page as the PDF export sees it: the report inside the error boundary, and the ready signal last in the same boundary. A section
// that throws takes the whole boundary down, so the signal never fires for a broken report and the boundary says "error" instead.
// Exported so that a test can check this tree without a browser.
export function PrintTree({ meta, report, appVersion }) {
  return (
    <Boundary>
      <PrintDocument meta={meta} report={report} appVersion={appVersion} />
      <ReadySignal />
    </Boundary>
  );
}

export default function PrintReport({ id }) {
  const [state, setState] = useState({ phase: "loading" });
  useEffect(() => {
    document.documentElement.dataset.theme = "light";          // the PDF is always the light theme, whatever the OS uses
    delete document.documentElement.dataset.printReady;
    let live = true;
    loadPrintData(api, id).then((data) => {
      if (!live) return;
      if (data.phase === "error") signal("error");
      setState(data);
    });
    return () => { live = false; };
  }, [id]);
  if (state.phase === "error") return <div className="print"><p>The report for this patient is missing or could not be read.</p></div>;
  if (state.phase !== "ok") return null;
  return <PrintTree meta={state.meta} report={state.report} appVersion={state.appVersion} />;
}
