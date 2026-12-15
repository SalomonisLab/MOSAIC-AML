import React, { useState } from "react";
import { CheckCircle2, CircleAlert, FlaskConical, Info } from "lucide-react";
import { mutationRows, summaryFindings, remission, drugsOf, survivalCurve, compositionOf, pct, num, splitCategory } from "../lib/report.js";
import { LikelihoodBar, SurvivalChart, FractionBars } from "../components/Charts.jsx";

export function Unavailable({ children }) {
  return <div className="unavail"><Info size={15} /> <span>{children}</span></div>;
}

export function Summary({ report }) {
  const f = summaryFindings(report);
  const tests = (report.tests_panel || []).filter((t) => t.priority === "confirm").slice(0, 4);
  return (
    <section className="card">
      <h2>Summary</h2>
      <ul className="findings">{f.map((s, i) => <li key={i}>{s}</li>)}</ul>
      {tests.length > 0 && (<>
        <h3>Confirm first</h3>
        <ul className="tests">{tests.map((t, i) => <li key={i}><FlaskConical size={14} /> <b>{t.test}</b> <span className="muted">{t.why}</span></li>)}</ul>
      </>)}
    </section>
  );
}

export function Mutations({ report, compact = false }) {
  const [all, setAll] = useState(false);
  const rows = mutationRows(report);
  const shown = compact || all ? rows : rows.filter((r) => r.present || (r.calibrated ?? 0) >= 0.2).slice(0, 14);
  const cal = report.calibration;
  return (
    <section className="card">
      <h2>Mutations predicted from expression</h2>
      <p className="muted small">{cal
        ? "Likelihood = chance the gene is mutated, calibrated on patients from two external cohorts the model never trained on. Every call needs sequencing before it guides treatment."
        : "This report has no calibrated likelihoods (it was made before calibration was added); the score shown is the model's rank against its reference cohort, not a chance. Run the patient again to get likelihoods."}</p>
      {!rows.length ? <Unavailable>No mutation predictions in this report.</Unavailable> : (
        <table className="mut">
          <thead><tr><th>Gene</th><th>Variant</th><th>Called</th><th>Likelihood</th><th title="How well this model separates carriers from non-carriers on held-out patients">Model accuracy</th></tr></thead>
          <tbody>
            {shown.map((r) => (
              <tr key={r.category} className={r.present ? "present" : ""}>
                <td><b>{r.gene}</b>{r.supplied && <span className="chip seq" title="You entered this mutation as sequenced">sequenced</span>}</td>
                <td className="muted">{r.variant}</td>
                <td>{r.present ? <span className="call yes"><CheckCircle2 size={14} /> present</span> : <span className="call no">absent</span>}</td>
                <td><LikelihoodBar value={r.calibrated} label={r.basis || ""} /> {r.calibrated == null && r.present && <span className="muted small" title={r.basis || ""}>(score {pct(r.score)})</span>}</td>
                <td className="muted">{num(r.auroc) !== null ? `AUROC ${r.auroc.toFixed(2)}` : "–"}</td>
              </tr>))}
          </tbody>
        </table>)}
      {!compact && rows.length > shown.length && <button className="btn ghost small" onClick={() => setAll(true)}>Show all {rows.length} categories</button>}
    </section>
  );
}

export function Treatment({ report }) {
  const rem = remission(report);
  const panel = report.treatment_panel || [];
  const d = drugsOf(report);
  return (
    <section className="card">
      <h2>Treatment</h2>
      <h3>Chance of remission after intensive induction</h3>
      {rem.available ? (
        <div className="bigstat"><span className="big">{pct(rem.probability)}</span>
          <span className="muted small">{rem.held_out && rem.held_out.auroc ? `Model AUROC ${rem.held_out.auroc} on held-out patients` : ""}{rem.applies_to ? ` · for ${rem.applies_to}` : ""}</span></div>
      ) : <Unavailable>{rem.reason}</Unavailable>}

      <h3>Drugs linked to the predicted mutations</h3>
      {panel.length ? (
        <div className="drivers">{panel.map((t, i) => (
          <div className="driver" key={i}>
            <div className="driver-head"><b>{splitCategory(t.driver).gene}</b>{splitCategory(t.driver).variant && <span className="muted">&nbsp;{splitCategory(t.driver).variant}</span>}
              <span className={`chip ${t.predicted ? "warn" : "ok"}`}>{t.predicted ? <><CircleAlert size={12} /> predicted · confirm first</> : "sequenced"}</span>
              {t.evidence && t.predicted && <span className="chip">{t.evidence} evidence</span>}</div>
            <div className="driver-drugs">{(t.drugs || []).map((x, j) => <span key={j} className="drug"><b>{x.drug}</b> <span className="muted">{x.class}{x.tier ? ` · ${x.tier}` : ""}</span></span>)}</div>
            {t.rationale && <div className="muted small">{t.rationale}</div>}
          </div>))}</div>
      ) : <Unavailable>No targetable mutation was called with enough confidence to suggest a drug.</Unavailable>}

      <h3>Predicted ex-vivo drug sensitivity (approved AML drugs)</h3>
      {d.available ? (d.approved.length ? (
        <table className="drugs"><thead><tr><th>Drug</th><th>Chance of ex-vivo sensitivity</th></tr></thead>
          <tbody>{d.approved.map((x, i) => <tr key={i}><td>{x.inhibitor}</td><td><LikelihoodBar value={num(x.prob_sensitive)} /></td></tr>)}</tbody></table>
      ) : <Unavailable>No approved AML drug passed the model's reliability checks for this sample.</Unavailable>)
        : <Unavailable>{d.reason}</Unavailable>}
      {d.available && <p className="muted small">{d.caveat}</p>}
    </section>
  );
}

export function Survival({ report }) {
  const s = report.survival || {};
  const pts = survivalCurve(report);
  if (s.available === false || !pts.length) return <section className="card"><h2>Survival</h2><Unavailable>{s.reason || "Survival was not estimated for this sample."}</Unavailable></section>;
  const acc = s.model_accuracy || {};
  return (
    <section className="card">
      <h2>Survival</h2>
      <div className="surv">
        <div className="surv-stats">
          <div><span className="muted small">Risk group</span><div className={`big risk-${s.risk_group}`}>{s.risk_group}</div></div>
          <div><span className="muted small">Risk percentile</span><div className="mid">{pct(s.risk_percentile)}</div></div>
          <div><span className="muted small">Median survival (point estimate)</span><div className="mid">{num(s.median_survival_years) !== null ? `${s.median_survival_years.toFixed(1)} years` : "–"}</div></div>
        </div>
        <SurvivalChart points={pts} />
      </div>
      <p className="muted small">{s.arm_note} Model C-index {acc.c_index_holdout ?? "–"} on held-out BeatAML patients ({acc.n_train ?? "–"} training patients).</p>
      {s.caveat && <p className="muted small">{s.caveat}</p>}
    </section>
  );
}

export function Evidence({ report }) {
  const comp = compositionOf(report);
  const gate = report.control_gate;
  const ing = report.ingest || {};
  return (
    <section className="card">
      <h2>Evidence</h2>
      <h3>Sample check</h3>
      {gate ? <p>Healthy-vs-AML check: <b>{gate.call === "control" ? "looks like healthy marrow" : "AML not ruled out"}</b> (score {pct(gate.p_diseased)}, AUROC {num(gate.cv_auc) !== null ? gate.cv_auc.toFixed(2) : "–"}). {gate.interpretation || ""}</p>
        : <Unavailable>The healthy-vs-AML check needs single cells; it did not run for this sample.</Unavailable>}
      <h3>Cell makeup</h3>
      {comp ? (<>
        <p>Closest subtype by cell makeup: <b>{comp.subtype}</b> ({pct(comp.probability)}), from {comp.nCells ?? "–"} cells. The classifier knows {comp.classes.join(", ")}.</p>
        <FractionBars items={comp.states.map((s) => ({ label: s.state, value: s.fraction }))} />
      </>) : <Unavailable>Cell makeup needs a single-cell sample.</Unavailable>}
      <h3>Input</h3>
      <dl className="kv">
        <dt>Source</dt><dd><code>{ing.source || (report.provenance || {}).source || "–"}</code></dd>
        <dt>Type</dt><dd>{ing.input_kind || report.mode}</dd>
        {ing.n_genes && (<><dt>Genes read</dt><dd>{ing.n_genes}</dd></>)}
        {ing.bulk_scale_detected && (<><dt>Scale detected</dt><dd>{ing.bulk_scale_detected}</dd></>)}
        <dt>Mutation caller</dt><dd>{(report.mutation_caller || {}).caller} · {((report.mutation_caller || {}).predictor || {}).trained_on}</dd>
      </dl>
    </section>
  );
}
