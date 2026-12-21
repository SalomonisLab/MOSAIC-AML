import React from "react";
import { AlertTriangle, OctagonAlert } from "lucide-react";
import { inputQcOf, schemaInfo, headerMutations, ignoredMutationReasons, versionLine, baseName, describeFailure, bridgeMessage, LEGACY_REPORT_TEXT, qcFailText, QC_WARN_TEXT } from "../lib/report.js";

// The card for an analysis that did not finish. The message reads as one sentence; a raw engine error or traceback is folded
// behind "details", and no folder path is shown.
export function FailedCard({ message }) {
  const why = describeFailure(bridgeMessage(message), "The analysis stopped before it produced a report.");
  return (
    <div className="card failed" data-failed-card><AlertTriangle size={18} />
      <div><b>The analysis did not finish.</b><div className="small">{why.text}</div>
        {why.details && <details className="fail-details"><summary>details</summary><pre>{why.details}</pre></details>}</div>
    </div>
  );
}

// Banners that must be seen before any number on the page: a failed or doubtful input check, an older report, and
// mutation tokens the engine could not read (and therefore ignored).
export function ReportBanners({ meta, report, showQc = true, showLegacy = true, showIgnored = true }) {
  const qc = inputQcOf(report);
  const schema = schemaInfo(report);
  const ignored = showIgnored ? headerMutations(meta, report).ignored : [];
  const why = showIgnored ? ignoredMutationReasons(report) : {};
  return (
    <>
      {showQc && qc && qc.status === "fail" && (
        <div className="warn-box bad" role="alert" data-banner="qc-fail">
          <OctagonAlert size={16} />
          <span><b>Input check failed.</b> {qcFailText(qc)}
            {qc.notes.length > 0 && <span className="banner-notes"> {qc.notes.join(" ")}</span>}</span>
        </div>
      )}
      {showQc && qc && qc.status === "warn" && (
        <div className="warn-box" role="alert" data-banner="qc-warn">
          <AlertTriangle size={16} />
          <span><b>Input check warning.</b> {QC_WARN_TEXT}
            {qc.notes.length > 0 && <span className="banner-notes"> {qc.notes.join(" ")}</span>}</span>
        </div>
      )}
      {showLegacy && schema.legacy && (
        <div className="warn-box" role="note" data-banner="legacy">
          <AlertTriangle size={16} />
          <span>{LEGACY_REPORT_TEXT}</span>
        </div>
      )}
      {ignored.length > 0 && (
        <div className="warn-box" role="alert" data-banner="unrecognized">
          <AlertTriangle size={16} />
          <div><b>Entered, but not used in the analysis:</b>
            <ul className="banner-list">
              {ignored.map((t) => <li key={t}><b>{t}</b>{why[t] ? `: ${why[t]}` : " (not recognized)"}</li>)}
            </ul></div>
        </div>
      )}
    </>
  );
}

// The patient's descriptive line (sample type, clinical fields, files). "sequenced:" lists only what the engine accepted.
export function MetaLine({ meta, report, whenLabel, when }) {
  const m = headerMutations(meta, report);
  const mutText = m.accepted.length ? `sequenced: ${m.accepted.join(", ")}`
    : (!m.checked && m.entered ? `entered, not yet checked: ${m.entered}` : "");
  return (
    <div className="muted small">{meta.kind === "sc" ? "Single-cell sample" : "Bulk RNA"} · {whenLabel} {new Date(when).toLocaleString()}
      {meta.bulkColumn ? ` · col ${meta.bulkColumn}` : ""}
      {mutText ? ` · ${mutText}` : ""}
      {meta.age != null ? ` · age ${meta.age}` : ""}{meta.sex ? ` · ${meta.sex}` : ""}
      {meta.eln ? ` · ELN ${meta.eln}` : ""}
      {meta.induction ? ` · ${String(meta.induction).replace(/_/g, "-")} induction` : ""}
      {meta.wbc != null ? ` · WBC ${meta.wbc}` : ""}
      {meta.blasts_bm != null ? ` · BM blasts ${meta.blasts_bm}%` : ""}
      {meta.blasts_pb != null ? ` · PB blasts ${meta.blasts_pb}%` : ""}
      {meta.diseaseStage ? ` · ${meta.diseaseStage}` : ""}
      {meta.vcf ? ` · VCF ${baseName(meta.vcf)}` : ""}
      {meta.maf ? ` · MAF ${baseName(meta.maf)}` : ""}
      {meta.fusions ? ` · fusions ${baseName(meta.fusions)}` : ""}
      {meta.bam ? ` · RNA reads ${baseName(meta.bam)}` : ""}
      {meta.forceAml ? " · control gate overridden (--force-aml)" : ""}</div>
  );
}

export function VersionLine({ report, appVersion }) {
  return <div className="muted small" data-version-line>{versionLine(report, appVersion)}</div>;
}
