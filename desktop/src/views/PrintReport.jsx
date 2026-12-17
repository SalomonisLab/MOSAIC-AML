import React, { useEffect, useState } from "react";
import { Summary, Sequencing, Mutations, Treatment, Survival, Evidence } from "../sections/Sections.jsx";

const api = window.mosaic;

// The PDF layout: every section stacked, light theme, then tell the main process it can print.
export default function PrintReport({ id }) {
  const [meta, setMeta] = useState(null);
  const [report, setReport] = useState(null);
  useEffect(() => { (async () => { setMeta(await api.getMeta(id)); setReport(await api.getReport(id)); })(); }, [id]);
  useEffect(() => {
    if (meta && report) requestAnimationFrame(() => requestAnimationFrame(() => api.printReady()));
  }, [meta, report]);
  if (!meta || !report) return null;
  return (
    <div className="print" data-theme="light">
      <header className="print-head">
        <div><div className="brand-name">MOSAIC-AML report</div><h1>{meta.name}</h1>
          <div className="muted small">
            {meta.kind === "sc" ? "Single-cell sample" : "Bulk RNA"} · analyzed {new Date(meta.finished || meta.created).toLocaleString()}
            {meta.bulkColumn ? ` · col ${meta.bulkColumn}` : ""}
            {meta.mutations ? ` · sequenced: ${meta.mutations}` : ""}
            {meta.age != null ? ` · age ${meta.age}` : ""}{meta.sex ? ` · ${meta.sex}` : ""}
            {meta.eln ? ` · ELN ${meta.eln}` : ""}
            {meta.induction ? ` · ${String(meta.induction).replace(/_/g, "-")} induction` : ""}
            {meta.wbc != null ? ` · WBC ${meta.wbc}` : ""}
            {meta.blasts_bm != null ? ` · BM blasts ${meta.blasts_bm}%` : ""}
            {meta.blasts_pb != null ? ` · PB blasts ${meta.blasts_pb}%` : ""}
            {meta.diseaseStage ? ` · ${meta.diseaseStage}` : ""}
            {meta.vcf ? ` · VCF ${String(meta.vcf).split(/[\\/]/).pop()}` : ""}
            {meta.maf ? ` · MAF ${String(meta.maf).split(/[\\/]/).pop()}` : ""}
            {meta.fusions ? ` · fusions ${String(meta.fusions).split(/[\\/]/).pop()}` : ""}
            {meta.forceAml ? " · control gate overridden (--force-aml)" : ""}
          </div></div>
      </header>
      <div className="disclaimer">Research decision support, not medical advice. Predicted mutations are hypotheses until sequenced.</div>
      <Summary report={report} /><Sequencing report={report} /><Mutations report={report} showAll /><Treatment report={report} printMode /><Survival report={report} /><Evidence report={report} />
      <footer className="muted small">Generated on this computer by MOSAIC-AML desktop. No patient data left the machine.</footer>
    </div>
  );
}
