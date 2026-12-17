import React, { useState } from "react";
import { CheckCircle2, CircleAlert, FlaskConical, Info, AlertTriangle } from "lucide-react";
import { mutationRows, summaryFindings, remission, drugsOf, survivalCurve, compositionOf, referenceMismatchOf, consensusOf, sequencingOf, bulkFusionsOf, pct, num, splitCategory } from "../lib/report.js";
import { LikelihoodBar, SurvivalChart, FractionBars } from "../components/Charts.jsx";

export function Unavailable({ children }) {
  return <div className="unavail"><Info size={15} /> <span>{children}</span></div>;
}

export function Summary({ report }) {
  const f = summaryFindings(report);
  const cons = consensusOf(report);
  const seq = sequencingOf(report);
  const bf = bulkFusionsOf(report);
  const tests = (report.tests_panel || []).filter((t) => t.priority === "confirm").slice(0, 4);
  return (
    <section className="card">
      <h2>Summary</h2>
      {seq && seq.emergencyApl && (
        <div className="warn-box" role="alert" style={{ borderColor: "#dc2626", background: "rgba(220, 38, 38, 0.12)", marginBottom: 12 }}>
          <AlertTriangle size={16} color="#dc2626" />
          <span><b style={{ color: "#dc2626" }}>CLINICAL EMERGENCY (APL):</b> {seq.emergencyAlert}</span>
        </div>
      )}
      {bf && bf.suspectedApl && !(seq && seq.emergencyApl) && (
        <div className="warn-box" role="alert" style={{ borderColor: "#d97706", background: "rgba(217, 119, 6, 0.12)", marginBottom: 12 }}>
          <AlertTriangle size={16} color="#d97706" />
          <span><b style={{ color: "#b45309" }}>SUSPECTED APL (RNA signature):</b> Bulk RNA fusion caller flags PML::RARA (t(15;17)). Predicted from expression, NOT sequenced — order SAME-DAY PML::RARA FISH / RT-PCR.</span>
        </div>
      )}
      {cons && (
        <div className="consensus">
          <span className="muted small">Leading hypothesis:</span> <b>{cons.hypothesis}</b>
          {cons.confirmed && <span className="chip ok">confirmed by genetics</span>}
          {cons.confidence && <div className="muted small">{cons.confidence}</div>}
          {cons.rationale && <div className="muted small">{cons.rationale}</div>}
        </div>
      )}
      <ul className="findings">{f.map((s, i) => <li key={i}>{s}</li>)}</ul>
      {tests.length > 0 && (<>
        <h3>Confirm first</h3>
        <ul className="tests">{tests.map((t, i) => <li key={i}><FlaskConical size={14} /> <b>{t.test}</b> <span className="muted">{t.why}</span></li>)}</ul>
      </>)}
    </section>
  );
}

export function Sequencing({ report }) {
  const seq = sequencingOf(report);
  if (!seq || !seq.available) return null;
  const eln = seq.elnHint;
  return (
    <section className="card">
      <h2>Sequencing &amp; fusion findings (observed)</h2>
      {eln && (
        <div className="consensus" style={{ marginBottom: 10 }}>
          <span className="muted small">ELN-2022 risk hint:</span>{" "}
          <b>{eln.eln_2022}</b>
          {eln.emergency && <span className="chip warn" style={{ marginLeft: 6 }}>URGENT APL</span>}
          {eln.definite === false && <span className="chip" style={{ marginLeft: 6 }}>karyotype required</span>}
          {(eln.reasons || []).length > 0 && <div className="muted small">{eln.reasons.join(" · ")}</div>}
        </div>
      )}
      {seq.variants.length > 0 && (
        <>
          <h3>Somatic DNA variants ({seq.variants.length})</h3>
          <table className="mut">
            <thead><tr><th>Gene</th><th>Token</th><th>Protein change</th><th>VAF</th><th>Depth</th><th>Clonality</th></tr></thead>
            <tbody>
              {seq.variants.map((v, i) => (
                <tr key={i} className="present">
                  <td><b>{v.gene}</b></td>
                  <td><span className="chip seq">{v.token}</span></td>
                  <td className="muted">{v.hgvsp || v.consequence || "–"}</td>
                  <td>{v.vaf != null ? pct(v.vaf, 1) : "–"}</td>
                  <td className="muted">{v.dp != null ? `${v.dp}x` : "–"}</td>
                  <td className="muted">{v.clonality || "–"}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </>
      )}
      {seq.fusions.length > 0 && (
        <>
          <h3>RNA-seq cytogenetic fusions ({seq.fusions.length})</h3>
          <table className="mut">
            <thead><tr><th>Fusion</th><th>Flag</th><th>ELN tier</th><th>Support reads</th><th>Caller</th></tr></thead>
            <tbody>
              {seq.fusions.map((f, i) => (
                <tr key={i} className="present">
                  <td>
                    <b>{f.fusion}</b>
                    {f.emergency && <span className="chip warn" style={{ marginLeft: 6 }}>APL emergency</span>}
                    {f.low_confidence_urgent_confirm && <span className="chip warn" style={{ marginLeft: 6 }}>low support · confirm STAT</span>}
                  </td>
                  <td><span className="chip seq">{f.cyto_flag}</span></td>
                  <td className="muted">{f.eln_tier || "–"}</td>
                  <td>{f.support_reads != null ? f.support_reads : "–"}</td>
                  <td className="muted">{f.caller || "–"}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </>
      )}
      {seq.variants.length === 0 && seq.fusions.length === 0 && (
        <Unavailable>Sequencing files were parsed, and no protein-altering AML driver variants or canonical fusions passed quality filters.</Unavailable>
      )}
    </section>
  );
}

export function Mutations({ report, showAll = false }) {
  const [all, setAll] = useState(false);
  const rows = mutationRows(report);
  const notable = rows.filter((r) => r.present || (r.calibrated ?? 0) >= 0.2);
  const shown = showAll || all ? rows : (notable.length ? notable : rows.slice(0, 14));
  const cal = report.calibration;
  const mismatch = referenceMismatchOf(report);
  const bf = bulkFusionsOf(report);
  return (
    <section className="card">
      <h2>Mutations predicted from expression</h2>
      <p className="muted small">{cal
        ? (cal.method === "hybrid_external_plus_oof_platt"
          ? "Likelihood = chance the gene is mutated. Externally validated categories use TCGA-LAML + 32266596 Platt calibration (showing Ext. AUROC); categories without external carriers use BeatAML2 internal CV Platt (marked internal only). Every call needs sequencing before it guides treatment."
          : cal.method === "oof_platt"
            ? "Likelihood = chance the gene is mutated, calibrated from BeatAML2 internal out-of-fold Platt scaling. Every call needs sequencing before it guides treatment."
            : "Likelihood = chance the gene is mutated, calibrated on external cohorts (TCGA-LAML + 32266596). Every call needs sequencing before it guides treatment.")
        : "This report has no calibrated likelihoods (it was made before calibration was added); the score shown is the model's rank against its reference cohort, not a chance. Run the patient again to get likelihoods."}</p>
      {mismatch && (
        <div className="warn-box" role="alert">
          <AlertTriangle size={15} />
          <span><b>Reference mismatch ({mismatch.ratio ? `${mismatch.ratio}x` : `mean |z| = ${mismatch.mean_abs_z}`}).</b> {mismatch.detail || "This specimen differs substantially from the reference cohort; treat call thresholds as unreliable."}</span>
        </div>
      )}
      {!rows.length ? <Unavailable>{(report.mutation_caller && report.mutation_caller.reason) || "No mutation predictions in this report."}</Unavailable> : (
        <table className="mut">
          <thead><tr><th>Gene</th><th>Variant</th><th>Called</th><th>Likelihood</th><th title="External cohort AUROC when validated, otherwise BeatAML2 internal donor-grouped CV AUROC">Model accuracy</th></tr></thead>
          <tbody>
            {shown.map((r) => (
              <tr key={r.category} className={r.confidentPresent ? "present" : (r.present ? "weak-present" : "")}>
                <td><b>{r.gene}</b>{r.supplied && <span className="chip seq" title="You entered this mutation as sequenced">sequenced</span>}</td>
                <td className="muted">{r.variant}</td>
                <td>
                  {r.confidentPresent ? <span className="call yes"><CheckCircle2 size={14} /> present</span>
                    : r.present ? <span className="call weak" title={r.confidence || "weak model"}><CircleAlert size={14} /> weak signal</span>
                    : <span className="call no">absent</span>}
                </td>
                <td><LikelihoodBar value={r.calibrated} label={r.basis || ""} /> {r.calibrated == null && r.present && <span className="muted small" title={r.basis || ""}>(score {pct(r.score)})</span>}</td>
                <td className="muted">
                  {num(r.externalAuroc) !== null
                    ? <>Ext {r.externalAuroc.toFixed(2)}{num(r.cvAuroc) !== null ? ` (CV ${r.cvAuroc.toFixed(2)})` : ""}</>
                    : num(r.externalGeneAuroc) !== null
                      ? <span title="Gene-level external AUROC (TCGA+32266596); variant-specific probability uses BeatAML OOF Platt">Gene Ext {r.externalGeneAuroc.toFixed(2)}{num(r.cvAuroc) !== null ? ` (CV ${r.cvAuroc.toFixed(2)})` : ""}</span>
                      : num(r.cvAuroc ?? r.auroc) !== null
                        ? <>CV {(r.cvAuroc ?? r.auroc).toFixed(2)} <span className="chip" title="No external cohort validation yet">internal only</span></>
                        : "–"}
                  {r.weak && <span className="chip warn" title={r.confidence || ""}>abstain</span>}
                </td>
              </tr>))}
          </tbody>
        </table>)}
      {!showAll && rows.length > shown.length && <button className="btn ghost small" onClick={() => setAll(true)}>Show all {rows.length} categories</button>}
      {bf && bf.predictions.length > 0 && (
        <>
          <h3 style={{ marginTop: 16 }}>
            {bf.experimentalOnScRNA
              ? "Experimental cytogenetic fusion screen (scRNA pseudobulk — unvalidated on single-cell)"
              : "Predicted cytogenetic fusions (bulk RNA signature · confirm by FISH/karyotype)"}
          </h3>
          <table className="mut">
            <thead><tr><th>Fusion / karyotype</th><th>Called</th><th>Likelihood</th><th>Model accuracy</th><th>Confirmatory test</th></tr></thead>
            <tbody>
              {bf.predictions.map((p) => (
                <tr key={p.fusion} className={p.call === "present" ? "present" : ""}>
                  <td>
                    <b>{p.label}</b>
                    {p.urgent_apl_screen && <span className="chip warn" style={{ marginLeft: 6 }}>URGENT FISH</span>}
                  </td>
                  <td>
                    {p.call === "present" ? <span className="call yes"><CheckCircle2 size={14} /> present</span>
                      : <span className="call no">absent</span>}
                  </td>
                  <td><LikelihoodBar value={num(p.calibrated_probability)} /></td>
                  <td className="muted">
                    {num(p.external_fimm_auroc) !== null
                      ? <>FIMM {p.external_fimm_auroc.toFixed(2)}{num(p.cv_auroc) !== null ? ` (CV ${p.cv_auroc.toFixed(2)})` : ""}</>
                      : num(p.cv_auroc) !== null
                        ? <>CV {p.cv_auroc.toFixed(2)} <span className="chip">internal</span></>
                        : "–"}
                  </td>
                  <td className="muted small">{p.confirmatory_test}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </>
      )}
    </section>
  );
}

const DRUG_TIERS = [
  ["approved", "Approved AML"],
  ["other", "Approved (other)"],
  ["trial", "Clinical trial"],
  ["research", "Research"],
];

export function Treatment({ report, printMode = false }) {
  const [tier, setTier] = useState("approved");
  const rem = remission(report);
  const panel = report.treatment_panel || [];
  const d = drugsOf(report);
  const allTiers = d.available ? DRUG_TIERS : [];
  const activeTiers = d.available ? DRUG_TIERS.filter(([k]) => (d[k] || []).length > 0) : [];
  const chosenTier = allTiers.some(([k]) => k === tier) ? tier : "approved";
  const tiersToShow = printMode ? activeTiers : allTiers.filter(([k]) => k === chosenTier);
  return (
    <section className="card">
      <h2>Treatment</h2>
      <h3>Chance of complete remission ({/non[_-]?intensive/i.test(String(rem.name || "")) ? "non-intensive induction" : "intensive induction"})</h3>
      {rem.available ? (
        <>
          {rem.age_caution && <div className="warn-box"><AlertTriangle size={15} /><span>{rem.age_caution}</span></div>}
          <div className="bigstat"><span className="big">{pct(rem.probability)}</span>
            <span className="muted small">{rem.held_out && (rem.held_out.auroc ?? rem.held_out.mean_loco_auroc) ? `Model AUROC ${(rem.held_out.auroc ?? rem.held_out.mean_loco_auroc)} on held-out patients` : ""}{rem.applies_to ? ` · for ${rem.applies_to}` : ""}</span></div>
          {(rem.others || []).map((o, idx) => (
            <div key={idx} className="muted small" style={{ marginTop: 4 }}>
              Also estimated ({String(o.name || "alternative regimen").replace(/_/g, " ")}): <b>{pct(o.probability)}</b>
              {o.applies_to ? ` · ${o.applies_to}` : ""}
            </div>
          ))}
        </>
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

      <h3>Predicted ex-vivo drug sensitivity</h3>
      {d.available ? (
        <>
          {d.mechanismAvailable === false && (
            <Unavailable>Mechanistic target/pathway evidence (Model C) did not run because the BeatAML expression reference bundle is not shipped in the desktop app; scores below reflect empirical ex-vivo response only.</Unavailable>
          )}
          {d.modelBCalibrated === false && d.modelBWarning && (
            <Unavailable>{d.modelBWarning}</Unavailable>
          )}
          {!printMode && allTiers.length > 1 && (
            <div className="seg tier-seg" role="tablist" aria-label="Drug tiers">
              {allTiers.map(([k, label]) => (
                <button key={k} type="button" role="tab" aria-selected={chosenTier === k} className={chosenTier === k ? "on" : ""} onClick={() => setTier(k)}>
                  {label} ({(d[k] || []).length})
                </button>
              ))}
            </div>
          )}
          {tiersToShow.length ? tiersToShow.map(([k, label]) => {
            const clean = (d[k] || []).filter((x) => !(x.contraindications || []).length);
            const contra = (d[k] || []).filter((x) => (x.contraindications || []).length > 0);
            const renderRow = (x, i, isContra) => (
              <tr key={`${isContra ? "c" : "ok"}-${i}`} style={isContra ? { background: "rgba(220, 38, 38, 0.08)" } : undefined}>
                <td><b>{x.inhibitor}</b></td>
                <td className="muted">{num(x.utility) !== null ? x.utility.toFixed(2) : "–"}</td>
                <td><LikelihoodBar value={num(x.prob_sensitive)} /></td>
                <td className="muted">{num(x.model_oof_auroc) !== null ? x.model_oof_auroc.toFixed(2) : "–"}</td>
                <td className="muted small">
                  {isContra && (
                    <div style={{ color: "#dc2626", fontWeight: 600 }}>
                      <span className="chip warn" style={{ marginRight: 4 }}>CONTRAINDICATED</span>
                      {x.contraindications.join("; ")}
                    </div>
                  )}
                  {num(x.mechanistic_score) !== null && <span>mech {x.mechanistic_score.toFixed(2)}</span>}
                  {(x.n_challenges || 0) > 0 && <span className="chip" title={(x.challenges || []).join("; ")}>{x.n_challenges} caution{x.n_challenges > 1 ? "s" : ""}</span>}
                </td>
              </tr>
            );
            return (
              <div key={k} className="drug-tier-block">
                {(printMode || allTiers.length === 1) && <div className="muted small" style={{ margin: "6px 0 4px", fontWeight: 600 }}>{label}</div>}
                {(clean.length + contra.length) === 0 ? (
                  <Unavailable>No eligible drugs in {label} passed model reliability and coverage checks for this patient.</Unavailable>
                ) : (
                  <table className="drugs">
                    <thead><tr><th>Drug</th><th>Utility</th><th title="Full-cohort P(top-20% ex-vivo sensitivity)">P(top-20% sens)</th><th title="BeatAML2 out-of-fold tail AUROC (top-20% vs bottom-20% sensitive; ~10 pp higher than full-cohort AUROC)">OOF tail AUROC</th><th>Flags / Model C</th></tr></thead>
                    <tbody>
                      {clean.map((x, i) => renderRow(x, i, false))}
                      {contra.length > 0 && (
                        <tr><td colSpan={5} className="small" style={{ color: "#dc2626", fontWeight: 600, paddingTop: 8 }}>Mechanistically contraindicated for this genotype (shown separately for safety):</td></tr>
                      )}
                      {contra.map((x, i) => renderRow(x, i, true))}
                    </tbody>
                  </table>
                )}
              </div>
            );
          }) : <Unavailable>No drug passed the model's reliability checks for this sample.</Unavailable>}
        </>
      ) : <Unavailable>{d.reason}</Unavailable>}
      {d.available && d.note && <p className="muted small">{d.note}</p>}
      {d.available && <p className="muted small">{d.caveat}</p>}
    </section>
  );
}

export function Survival({ report }) {
  const s = report.survival || {};
  const pts = survivalCurve(report);
  if (s.available === false || !pts.length) return <section className="card"><h2>Survival</h2><Unavailable>{s.reason || "Survival was not estimated for this sample."}</Unavailable></section>;
  const acc = s.model_accuracy || {};
  const rmst = s.rmst_years || {};
  const spread = s.observed_spread_in_this_risk_group || null;
  const p10p90 = spread && Array.isArray(spread.survival_years_p10_p90) ? spread.survival_years_p10_p90 : null;
  const ext = acc.external_validation || null;
  const strat = acc.treatment_stratum || null;
  return (
    <section className="card">
      <h2>Survival</h2>
      {s.gene_coverage_warning && <div className="warn-box"><AlertTriangle size={15} /><span>{s.gene_coverage_warning}</span></div>}
      <div className="surv">
        <div className="surv-stats">
          <div><span className="muted small">Risk group</span><div className={`big risk-${s.risk_group}`}>{s.risk_group}</div></div>
          <div><span className="muted small">Risk percentile</span><div className="mid">{pct(s.risk_percentile)}</div></div>
          {(num(rmst["2y"]) !== null || num(rmst["5y"]) !== null) && (
            <div>
              <span className="muted small" title={s.rmst_note || ""}>Restricted mean survival (RMST, primary)</span>
              <div className="mid">
                {num(rmst["1y"]) !== null && <span>1y: <b>{rmst["1y"].toFixed(2)}y</b> · </span>}
                {num(rmst["2y"]) !== null && <span>2y: <b>{rmst["2y"].toFixed(2)}y</b></span>}
                {num(rmst["5y"]) !== null && <span> · 5y: <b>{rmst["5y"].toFixed(2)}y</b></span>}
              </div>
            </div>
          )}
          <div>
            <span className="muted small">Median survival (point estimate)</span>
            <div className="small">{num(s.median_survival_years) !== null ? `${s.median_survival_years.toFixed(1)} years` : "not reached"}</div>
            {num(s.median_survival_years) !== null && Array.isArray(p10p90) && p10p90.length >= 2 && num(p10p90[0]) !== null && num(p10p90[1]) !== null && (
              <div className="muted small">Observed 10th–90th pct in {s.risk_group}-risk deaths: {p10p90[0].toFixed(2)}–{p10p90[1].toFixed(2)} yrs (n={spread.n_deaths})</div>
            )}
          </div>
        </div>
        <SurvivalChart points={pts} />
      </div>
      <p className="muted small">
        {s.arm_note}.
        {strat
          ? ` Active stratum: ${strat.stratum} (n=${strat.n_train} train, CV C-index ${strat.cv_c_index ?? "–"}${strat.holdout_c_index ? `, hold-out ${strat.holdout_c_index}` : ""}).`
          : ` Active model: BeatAML hold-out C-index ${acc.c_index_holdout ?? "–"}${acc.c_index_cv ? ` (CV ${acc.c_index_cv})` : ""}, n=${acc.n_train ?? "–"} train` +
            (ext && num(ext.c_index) !== null
              ? `; external TCGA-LAML C-index ${ext.c_index.toFixed(3)} (n=${ext.n}${num(ext.true_n1_zero_refit_c_index) !== null ? `, true n=1 frozen-ref ${ext.true_n1_zero_refit_c_index.toFixed(3)}` : ""}${num(ext.gain_over_age_cytogenetics) !== null ? `, ΔC vs Age+ELN ${ext.gain_over_age_cytogenetics >= 0 ? "+" : ""}${ext.gain_over_age_cytogenetics.toFixed(3)}, p=${num(ext.gain_over_age_cytogenetics_p_one_sided) !== null ? ext.gain_over_age_cytogenetics_p_one_sided.toFixed(3) : "n/a"}` : ""}).`
              : ".")}
      </p>
      {s.assumes_aml && <p className="muted small">{s.assumes_aml}</p>}
      {report.cohort_survival && report.cohort_survival.available && (
        <p className="muted small">
          Secondary cross-check — universal 3-cohort OS ({report.cohort_survival.cohort || "BeatAML2 + 32266596 + GSE106291"}): risk group <b>{report.cohort_survival.risk_group}</b>
          {report.cohort_survival.survival_probability && num(report.cohort_survival.survival_probability["2y"]) !== null
            ? ` (2y survival ${pct(report.cohort_survival.survival_probability["2y"])})` : ""}
          {num(report.cohort_survival.held_out_c_index) !== null ? ` · LOCO C-index ${report.cohort_survival.held_out_c_index.toFixed(3)}` : ""}.
        </p>
      )}
      {s.caveat && <p className="muted small">{s.caveat}</p>}
    </section>
  );
}

export function Evidence({ report }) {
  const comp = compositionOf(report);
  const coarse = report.coarse_composition && report.coarse_composition.available ? report.coarse_composition : null;
  const gateRaw = report.control_gate;
  const gate = gateRaw && gateRaw.available !== false ? gateRaw : null;
  const ing = report.ingest || {};
  const gateLabel = gate
    ? (gate.call === "control" ? "looks like healthy marrow"
      : gate.call === "indeterminate" ? "indeterminate (borderline)" : "AML not ruled out")
    : "";
  const gateAuc = gate ? num(gate.cv_auc ?? gate.cv_auroc) : null;
  const gateText = gate ? (gate.interpretation || gate.note || "") : "";
  const gateProgWarn = gate && gate.progenitor_enriched_warning
    ? (typeof gate.progenitor_enriched_warning === "string"
      ? gate.progenitor_enriched_warning
      : "Profile resembles CD34+/progenitor-enriched marrow; sorted healthy CD34+ cannot be separated from AML blasts by this gate.")
    : null;
  const mil = gate && gate.mil_multiplatform && gate.mil_multiplatform.available ? gate.mil_multiplatform : null;
  return (
    <section className="card">
      <h2>Evidence</h2>
      {ing.bulk_multi_sample_warning && (
        <div className="warn-box"><AlertTriangle size={15} /><span>{ing.bulk_multi_sample_warning}</span></div>
      )}
      <h3>Sample check</h3>
      {gate ? (<>
        <p>Healthy-vs-AML check: <b>{gateLabel}</b> (score {pct(gate.p_diseased)}{gateAuc !== null ? `, AUROC ${gateAuc.toFixed(2)}` : ""}). {gateText}</p>
        {mil && (
          <p className="muted small">
            Multi-platform Attention-MIL check (10x + Seq-Well): <b>{mil.call}</b> · P(AML) {pct(mil.p_diseased)}
            {num(mil.estimated_malignant_cell_fraction) !== null ? ` · est. malignant cell fraction ${pct(mil.estimated_malignant_cell_fraction)}` : ""}
            {num(mil.top5pct_cell_malignancy_score) !== null ? ` · top-5% cell score ${pct(mil.top5pct_cell_malignancy_score)}` : ""}
            {mil.gate3_pass === false ? " · advisory only (cross-chemistry zero-shot gate below promotion floor)" : ""}.
          </p>
        )}
        {gateProgWarn && (
          <div className="warn-box" role="alert"><AlertTriangle size={15} /><span>{gateProgWarn}</span></div>
        )}
      </>) : (
        <div className="warn-box"><AlertTriangle size={15} /><span>{(gateRaw && gateRaw.reason) || "Healthy-vs-diseased control gate was not available for this sample; results assume a clinically confirmed AML sample."}</span></div>
      )}
      <h3>Cell makeup</h3>
      {comp ? (<>
        <p>Closest subtype by cell makeup: <b>{comp.subtype}</b> ({pct(comp.probability)}), from {comp.nCells ?? "–"} cells. The classifier knows {comp.classes.join(", ")}.</p>
        <FractionBars items={comp.states.map((s) => ({ label: s.state, value: s.fraction }))} />
      </>) : coarse ? (<>
        <p>Estimated 9-lineage composition from bulk expression (dominant lineage: <b>{String(coarse.dominant_lineage || "").replace(/_/g, " ")}</b>
          {coarse.stemness && num(coarse.stemness.lsc17_rank_score) !== null ? ` · LSC17 index ${coarse.stemness.lsc17_rank_score.toFixed(2)}` : ""}
          {coarse.stemness && num(coarse.stemness.bcl2_vs_mcl1_index) !== null ? ` · BCL2/MCL1 ${coarse.stemness.bcl2_vs_mcl1_index.toFixed(2)}` : ""}).</p>
        <FractionBars items={Object.entries(coarse.lineages || {}).sort((a, b) => b[1] - a[1]).map(([k, v]) => ({ label: k.replace(/_/g, " "), value: v }))} />
      </>) : <Unavailable>Cell makeup needs a single-cell sample (or a bulk sample with enough matched genes for 9-lineage deconvolution).</Unavailable>}
      <h3>Input</h3>
      <dl className="kv">
        <dt>Source</dt><dd><code>{ing.source || (report.provenance || {}).source || "–"}</code></dd>
        <dt>Type</dt><dd>{ing.input_kind || report.mode}</dd>
        {ing.bulk_column && (<><dt>Sample column</dt><dd><code>{ing.bulk_column}</code></dd></>)}
        {ing.n_genes && (<><dt>Genes read</dt><dd>{ing.n_genes}</dd></>)}
        {ing.bulk_scale_detected && (<><dt>Scale detected</dt><dd>{ing.bulk_scale_detected}</dd></>)}
        <dt>Mutation caller</dt><dd>{[(report.mutation_caller || {}).caller, ((report.mutation_caller || {}).predictor || {}).trained_on].filter(Boolean).join(" · ") || "–"}</dd>
      </dl>
    </section>
  );
}
