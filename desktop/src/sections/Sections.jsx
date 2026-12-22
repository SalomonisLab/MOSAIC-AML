import React, { useState } from "react";
import { CheckCircle2, CircleAlert, FlaskConical, Info, AlertTriangle } from "lucide-react";
import { mutationRows, summaryLines, remission, drugsOf, drugCautions, survivalCurve, compositionOf, compositionUnavailableOf, referenceMismatchOf, consensusOf, sequencingOf, isUnusedVariant, UNUSED_LABEL, NOT_ASSESSED_LABEL, bulkFusionsOf, aplReadsOf, fusionVerdictOf, cappedAtPossible, LIKELY_AT, POSSIBLE_AT, urgentConfirmOf, inputQcOf, gateExternalOf, describeFailure, baseName, stripPaths, pct, pctReads, andList, readsUsedSentence, num, splitCategory } from "../lib/report.js";
import { VALIDATION } from "../lib/validation.js";
import { READS_EVIDENCE } from "../lib/readsEvidence.js";
import { LikelihoodBar, SurvivalChart, FractionBars } from "../components/Charts.jsx";
import { ReportBanners } from "../components/ReportMeta.jsx";

// A short note. `details` is the raw text of a failure, kept apart behind a collapsible so no traceback is shown by default.
export function Unavailable({ children, details }) {
  return (
    <div className="unavail"><Info size={15} />
      <span>{children}
        {details && <details className="fail-details"><summary>details</summary><pre>{details}</pre></details>}
      </span>
    </div>
  );
}

// How many "confirm first" tests the screen lists before a button reveals the rest. The PDF lists them all.
export const TESTS_SHOWN = 4;

// When the input check failed, a section that reads a model's output as if the input were trustworthy is folded away behind one
// click on screen, and left out of the PDF with a line saying so. Nothing is removed from the saved report.
// `nested`: the gate sits inside another section's card (Evidence), so the folded notice is a block with a small heading
// rather than a card of its own.
export function QcGate({ report, title, printMode = false, initiallyOpen = false, nested = false, children }) {
  const [open, setOpen] = useState(initiallyOpen);
  const qc = inputQcOf(report);
  if (!qc || qc.status !== "fail") return children;
  const lower = title.toLowerCase();
  const Box = nested ? "div" : "section";
  const boxClass = nested ? undefined : "card";
  const Head = nested ? "h3" : "h2";
  if (printMode) {
    return (
      <Box className={boxClass} data-qc-gate="omitted">
        <Head>{title}</Head>
        <Unavailable>Left out of this PDF because the input check failed: the {lower} numbers would not be reliable. They are still in the report saved on this computer.</Unavailable>
      </Box>
    );
  }
  if (!open) {
    return (
      <Box className={boxClass} data-qc-gate="hidden">
        <Head>{title}</Head>
        <Unavailable>Hidden because the input check failed. {qc.notes[0] ? `${qc.notes[0]} ` : ""}The {lower} numbers would not be reliable.{" "}
          <button type="button" className="btn ghost small" onClick={() => setOpen(true)}>Show anyway</button></Unavailable>
      </Box>
    );
  }
  return (<>
    <div className="warn-box bad" role="alert" data-qc-gate="shown"><AlertTriangle size={15} /><span><b>Shown anyway.</b> The input check failed, so treat the {lower} numbers below as unreliable.</span></div>
    {children}
  </>);
}

export function Summary({ report, showQc = true, printMode = false }) {
  const [moreTests, setMoreTests] = useState(false);
  // The input check and the urgent APL alerts are drawn as banners, so they are not repeated as bullets.
  const f = summaryLines(report).filter((l) => l.kind !== "qc" && l.kind !== "urgent").map((l) => l.text);
  const qc = inputQcOf(report);
  const qcFail = Boolean(qc && qc.status === "fail");
  const cons = qcFail ? null : consensusOf(report);
  const seq = sequencingOf(report);
  const bf = bulkFusionsOf(report);
  const aplReads = aplReadsOf(bf);
  const urgentConfirm = urgentConfirmOf(report);
  const allTests = qcFail ? [] : (Array.isArray(report.tests_panel) ? report.tests_panel : []).filter((t) => t && t.priority === "confirm");
  const tests = printMode || moreTests ? allTests : allTests.slice(0, TESTS_SHOWN);
  const hiddenTests = allTests.length - tests.length;
  return (
    <section className="card">
      <h2>Summary</h2>
      <ReportBanners report={report} showLegacy={false} showIgnored={false} showQc={showQc} />
      {seq && seq.emergencyApl && (
        <div className="warn-box" role="alert" style={{ borderColor: "#dc2626", background: "rgba(220, 38, 38, 0.12)", marginBottom: 12 }}>
          <AlertTriangle size={16} color="#dc2626" />
          <span><b style={{ color: "#dc2626" }}>CLINICAL EMERGENCY (APL):</b> {seq.emergencyAlert}</span>
        </div>
      )}
      {urgentConfirm && (
        <div className="warn-box" role="alert" data-banner="urgent-confirm" style={{ borderColor: "#d97706", background: "rgba(217, 119, 6, 0.12)", marginBottom: 12 }}>
          <AlertTriangle size={16} color="#d97706" />
          <span><b style={{ color: "#b45309" }}>POSSIBLE APL, CONFIRM SAME DAY:</b> {urgentConfirm}</span>
        </div>
      )}
      {bf && bf.suspectedApl && !(seq && seq.emergencyApl) && (
        <div className="warn-box" role="alert" style={{ borderColor: "#d97706", background: "rgba(217, 119, 6, 0.12)", marginBottom: 12 }}>
          <AlertTriangle size={16} color="#d97706" />
          {aplReads ? (
            <span data-apl-reads><b style={{ color: "#b45309" }}>SUSPECTED APL (RNA signature and RNA reads):</b> Bulk RNA fusion caller flags PML::RARA (t(15;17)), and {aplReads.sentence}. An RNA read is not a clinical confirmation — order SAME-DAY PML::RARA FISH / RT-PCR.</span>
          ) : (
            <span><b style={{ color: "#b45309" }}>SUSPECTED APL (RNA signature):</b> Bulk RNA fusion caller flags PML::RARA (t(15;17)). Predicted from expression, NOT sequenced — order SAME-DAY PML::RARA FISH / RT-PCR.</span>
          )}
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
        <ul className="tests">{tests.map((t, i) => (
          <li key={i}><FlaskConical size={14} /> <b>{t.test}</b> <span className="muted">{t.why}</span>
            {t.reason && <span className="test-reason">Reason: {stripPaths(t.reason)}</span>}</li>
        ))}</ul>
        {hiddenTests > 0 && (
          <button type="button" className="btn ghost small" onClick={() => setMoreTests(true)}>Show {hiddenTests} more test{hiddenTests > 1 ? "s" : ""} to confirm</button>
        )}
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
      {seq.warnings.map((w, i) => (
        <div className="warn-box" role="alert" key={`w${i}`}><AlertTriangle size={15} /><span>{w}</span></div>
      ))}
      {(seq.vcf || seq.maf || seq.fusionsFile) && (
        <div className="muted small">Read from {[seq.vcf && `VCF ${seq.vcf}`, seq.maf && `MAF ${seq.maf}`, seq.fusionsFile && `fusions ${seq.fusionsFile}`].filter(Boolean).join(", ")}.</div>
      )}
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
                <tr key={i} className={isUnusedVariant(v) ? "muted" : "present"}>
                  <td><b>{v.gene}</b></td>
                  <td>
                    <span className="chip seq">{v.token}</span>
                    {isUnusedVariant(v) && <span className="chip warn" style={{ marginLeft: 6 }} title="Recorded, but not used for the ELN hint or the healthy-marrow check">not used: {UNUSED_LABEL[v.pathogenicity]}</span>}
                    {NOT_ASSESSED_LABEL[v.pathogenicity] && <span className="chip" style={{ marginLeft: 6 }} title="The engine has no rule for this gene, or the input gave no protein change, so it could not judge whether the variant is pathogenic. It is used as supplied.">{NOT_ASSESSED_LABEL[v.pathogenicity]}</span>}
                  </td>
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

// The Assessment cell: the likelihood in words. The model's own cut-off call stays in the hover text, where it cannot be read as the finding.
function Verdict({ r }) {
  const v = r.verdict;
  const cut = r.threshold !== null && r.score !== null ? ` Model cut-off call: ${r.call} (score ${pct(r.score)} against a cut-off of ${pct(r.threshold)}).` : "";
  if (v.level === "unrated") return <span className="call no" title={`${r.confidence || "This model is too weak to rate."} No likelihood is given for it.`}>not rated</span>;
  if (v.level === "flag") return <span className="call yes"><CheckCircle2 size={14} /> present</span>;
  if (v.level === "none" && r.calibrated === null) return <span className="call no">absent</span>;
  const sentence = stripPaths(String(r.basis || "The expression model cannot rate this gene; the likelihood comes from the patient's RNA reads alone."));
  const title = r.readsAlone
    ? `Likelihood ${pctReads(r.calibrated, true)}. ${sentence.charAt(0).toUpperCase()}${sentence.slice(1)}`
    : `Likelihood ${pct(r.calibrated)}: of reference patients whose score was this high, about ${pct(r.calibrated)} truly carried it.${cut}`;
  return <VerdictBadge v={v} title={title} />;
}

// The row's RNA-read evidence: seen, not seen, or too thin to say. The hover text is the sentence the engine wrote, and what expression alone said.
function ReadsChip({ r }) {
  const e = r.reads;
  if (!e) return null;
  const text = e.status === "positive" ? (e.support === "missense" ? "reads show a missense change" : e.support === "weak" ? "reads weakly show it" : "reads show it") : e.status === "negative" ? "reads do not" : "reads too thin";
  const alone = r.expressionProbability !== null ? ` Expression alone gave ${pct(r.expressionProbability)}.` : "";
  const unchanged = e.log_likelihood_ratio === 0 ? " This did not change the likelihood." : "";
  return <span className={`chip ${e.status === "positive" ? "ok" : (e.status === "low_coverage" ? "warn" : "")}`} data-reads-chip title={`${stripPaths(String(e.sentence || ""))}.${alone}${unchanged}`}>{text}</span>;
}

// The cross-validated AUROC of the reads alone, for a gene the expression model cannot rate: with the range the few carriers leave and what stands behind it.
// No expression model is involved, so it says "reads alone", and a range that reaches 0.5 is said to be chance.
function ReadsAloneChip({ a }) {
  const range = a.ci95 ? ` (${a.ci95[0].toFixed(2)} to ${a.ci95[1].toFixed(2)})` : "";
  const plural = (n, w) => `${n} ${w}${n === 1 ? "" : "s"}`;
  const behind = a.carrierSpecimens !== null ? ` on ${plural(a.carrierSpecimens, "carrier specimen")}${a.carrierDonors !== null ? ` from ${plural(a.carrierDonors, "donor")}` : ""}` : "";
  const thin = a.ci95 && a.ci95[0] <= 0.5 ? " The range reaches 0.5, which is chance: the evidence for this gene is thin." : "";
  return <span className="chip" data-reads-alone-chip title={`Cross-validated on BeatAML specimens with RNA reads: how well the reads alone tell the carriers of this mutation from the others${behind}; the expression model is not used for this gene.${a.ci95 ? " The range is the 95% range over donor-bootstrap resamples." : ""}${thin}`}>reads alone CV {a.auroc.toFixed(2)}{range}</span>;
}

// A fusion row's RNA-read evidence: reads that join the two genes of the fusion. Only a finding is shown (reads that show no junction say little about a fusion).
function FusionReadsChip({ p }) {
  const e = p && p.read_evidence;
  if (!e || e.status !== "positive") return null;
  const alone = num(p.expression_probability) !== null ? ` The signature alone gave ${pct(p.expression_probability)}.` : "";
  return <span className="chip ok" data-reads-chip data-fusion-reads-chip style={{ marginLeft: 6 }} title={`${stripPaths(String(e.sentence || ""))}.${alone}`}>reads show it</span>;
}

// One line above the Mutations table: were the patient's RNA reads used, on what profile, and what did they change.
export function ReadsNote({ report }) {
  const rr = report && report.rna_reads;
  if (!rr || typeof rr !== "object") return null;
  if (!rr.available) {
    return <div className="warn-box" role="alert" data-reads-note><AlertTriangle size={15} /><span><b>The RNA reads were not used.</b> {stripPaths(String(rr.reason || "They could not be read."))} The likelihoods below are from expression alone.</span></div>;
  }
  const p = rr.profile || {};
  const changed = num(rr.probabilities_changed) ?? 0, n = num(rr.categories_with_reads) ?? 0;
  const scan = rr.missense && rr.missense.scanned && num(rr.missense.ceiling) !== null ? rr.missense : null;
  const alone = rr.reads_alone && Array.isArray(rr.reads_alone.rated) && rr.reads_alone.rated.length && num(rr.reads_alone.ceiling) !== null ? rr.reads_alone : null;
  const aloneNames = alone ? andList([...new Set(alone.rated.map((c) => splitCategory(c).gene))]) : "";
  const many = alone ? alone.rated.length > 1 : false;
  const lower = alone && scan && scan.ceiling < alone.ceiling ? ` (${Math.round(100 * scan.ceiling)}% for a missense or in-frame change alone)` : "";
  return (
    <p className="muted small" data-reads-note>
      <b>RNA reads checked</b>{rr.source ? ` (${stripPaths(String(rr.source))})` : ""}: they changed {changed} of the {n} likelihoods they can speak to.
      {p.validated
        ? " These reads match the profile the method was measured on, so reads that do not show a mutation also lower its likelihood."
        : ` These reads are not on the profile the method was measured on (${p.validated_profile || "hg38, STAR, 100-base paired reads"}), so only reads that show a mutation raise a likelihood; reads that do not show one change nothing.`}
      {(Array.isArray(rr.notes) ? rr.notes : []).map((t, i) => <span key={i}> {stripPaths(String(t))}</span>)}
      {" "}A likelihood the reads raise is shown as at most 95%.
      {scan && ` The coding sequence of the loss-of-function genes was also searched for missense and in-frame changes; one of these on its own raises a likelihood to at most ${Math.round(100 * scan.ceiling)}%, which is short of likely and short of what starts a treatment suggestion, because the reads show the change but not whether it does harm.`}
      {" "}The reads are taken to come from the same specimen as the expression file; the app cannot check that.
      The Model accuracy column is for expression alone; the table at the end of this section shows what the reads add.
      {" "}The treatment, drug-response and survival sections use these likelihoods too, so they can differ from a run without reads; their accuracy records were measured without reads.
      {alone && ` ${aloneNames} cannot be rated from expression (${many ? "their expression models are" : "its expression model is"} too weak), so the reads alone rate ${many ? "them" : "it"}, starting from the share of BeatAML patients who carry the mutation; the likelihood is shown as at most ${Math.round(100 * alone.ceiling)}%${lower}, short of likely, and those sections leave ${many ? "them" : "it"} out.`}
    </p>
  );
}

function VerdictBadge({ v, title }) {
  if (v.level === "medium") return <span className="call yes" title={title}><CheckCircle2 size={14} /> {v.text}</span>;
  if (v.level === "low") return <span className="call weak" title={title}><CircleAlert size={14} /> {v.text}</span>;
  return <span className="call no" title={title}>{v.text}</span>;
}

// The fusion screen's Assessment cell: the same words as the Mutations table. The signature's own cut-off call stays in the hover text.
function FusionVerdict({ p }) {
  const v = fusionVerdictOf(p);
  const prob = num(p.calibrated_probability);
  if (v.level === "flag") return <span className="call yes"><CheckCircle2 size={14} /> present</span>;
  if (prob === null) return <span className="call no">absent</span>;
  const cut = ` The signature's own screening call: ${p.call === "present" ? "flagged" : "not flagged"}${p.urgent_apl_screen ? " (the APL screen is set sensitive on purpose, so a lower score is still flagged for same-day confirmation)" : ""}.`;
  return <VerdictBadge v={v} title={`Likelihood ${pct(prob)}: of reference patients whose score was this high, about ${pct(prob)} truly had it.${cut}${cappedAtPossible(p) ? ` ${ceilingNote(p.fusion)}` : ""}`} />;
}

// Why a signature never reads "likely": what it did on the cohorts it was checked on (the same counts as the Model accuracy column).
function ceilingNote(fusion) {
  const ev = VALIDATION.fusions && VALIDATION.fusions[fusion];
  const seen = (ev ? fusionCohorts(ev) : []).filter(([, c]) => c && c.positives > 0);
  const parts = seen.map(([name, c]) => `${name}: found ${c.found} of ${c.positives}, ${alarms(c.false_alarms)}`);
  // most patients do not have it, so "no" for everyone is right most of the time: say how often, so a high percentage is not read as skill
  const never = seen.filter(([, c]) => Number.isFinite(c.accuracy_if_never_present)).map(([name, c, unit]) => `${(100 * c.accuracy_if_never_present).toFixed(0)}% of ${name} ${unit}`);
  return `It is never rated above possible: it is only partly visible in expression${parts.length ? ` (${parts.join("; ")})` : ""}.${never.length ? ` Answering no for everyone would already be right for ${andList(never)}, and would find none of the cases.` : ""}`;
}

// The row is drawn from the word it carries (an older report may still say "present" for a signature that now tops out at "possible");
// the urgent APL screen keeps its emphasis from the lowest score at which it flags.
function fusionRowClass(p) {
  const l = fusionVerdictOf(p).level;
  return p.urgent_apl_screen || l === "medium" || l === "flag" ? "present" : l === "low" ? "weak-present" : "";
}

const alarms = (n) => `${n} false alarm${n === 1 ? "" : "s"}`;

// Every cohort a fusion signature was checked on, its record there and what its rows count (Leucegene's are specimens, not patients).
function fusionCohorts(ev) {
  const V = VALIDATION;
  return [[V.external.name, ev.tcga, "patients"]]
    .concat(V.children ? [[V.children.name, ev.target, "patients"]] : [])
    .concat(V.external2 ? [[V.external2.name, ev.amlcg, "patients"]] : [])
    .concat(V.leucegene ? [[V.leucegene.name, ev.leucegene, "specimens"]] : [])
    .concat(V.shanghai ? [[V.shanghai.name, ev.shanghai, "patients"]] : []);
}

// The hover text of one cohort's line: the counts behind it, how many of the patients it flagged really had it, and what a model that
// always answered no would have scored (it is right for everyone without the signature, so its plain accuracy is high and it finds nothing).
// `direct`: no signature was built on this cohort, so the counts are the shipped signature's own; otherwise a copy built without it was scored.
// `note`: what kind of patients the cohort is, where that limits what its counts say.
function recordTitle(name, c, unit, direct, note) {
  const flagged = c.found + c.false_alarms;
  const never = Number.isFinite(c.accuracy_if_never_present) ? ` A model that always answered no would be right for ${(100 * c.accuracy_if_never_present).toFixed(1)}% of these ${unit} and find none of the cases.` : "";
  const how = direct ? `${unit}, a cohort no signature was built on` : `${unit} with a copy of the signature built without that cohort`;
  return `Checked on ${c.patients} ${name} ${how}: it found ${c.found} of the ${c.positives} who have it and raised ${alarms(c.false_alarms)} among the ${c.patients - c.positives} who do not${flagged ? `; ${c.found} of the ${flagged} it flagged really had it` : ""}.${never}${note ? ` ${note}` : ""}`;
}

// What a fusion signature did on patients it was never built on: how many real cases it found and how many false alarms it raised.
// A cohort the shipped signature was trained on is scored by a copy built without it; AMLCG and Shanghai trained nothing, so the shipped
// signature scored them directly. Every cohort is listed (adults and children); a cohort with no cases says so rather than leaving a gap.
// APL also has a much larger series made of APL patients only: it shows how many are missed and nothing about false alarms.
function FusionRecord({ ev }) {
  const apl = ev.aplSeries;
  return (
    <div className="small" data-fusion-evidence>
      {fusionCohorts(ev).map(([name, c, unit]) => c
        ? <div key={name} title={recordTitle(name, c, unit, c === ev.amlcg || c === ev.shanghai, c === ev.shanghai ? VALIDATION.shanghai.note : "")}>{name}: found {c.found} of {c.positives}, {alarms(c.false_alarms)}</div>
        : <div key={name}>{name}: no cases</div>)}
      {apl && (
        <>
          <div title={`Checked on ${apl.patients} APL patients of the ${apl.name} series (adults aged 18 to 65; bone-marrow cells, over 80% blasts by the series' protocol), a set no signature was built on: it found ${apl.found}. Every patient in it has APL, so it says nothing about false alarms, nor how often APL is missed in samples with fewer blasts.`}>
            {apl.name} (APL patients only): found {apl.found} of {apl.patients}
          </div>
          <div>About 1 in {Math.round(apl.patients / Math.max(apl.patients - apl.found, 1))} APL patients is not flagged: this screen does not rule APL out.</div>
        </>
      )}
    </div>
  );
}

const BAND_TEXT = { likely: `${pct(LIKELY_AT)} or more`, possible: `${pct(POSSIBLE_AT)} to ${pct(LIKELY_AT)}`, unlikely: `under ${pct(POSSIBLE_AT)}` };
const outOf = (k, n) => `${n ? Math.round((100 * k) / n) : 0}% (${k.toLocaleString("en-US")} of ${n.toLocaleString("en-US")})`;

// What each word is worth: how often the mutation was really there for rows given that word, and how many of all the real mutations
// got that word (what it catches), measured against known answers, in cross-validation on the training cohort and in a cohort no
// model was fitted to. Measured on past data, not a promise for new data.
export function WordAccuracy() {
  const V = VALIDATION;
  const WORDS = ["likely", "possible", "unlikely"];
  const total = (tag, key) => WORDS.reduce((s, w) => s + V.mutationWords[tag][w][key], 0);
  const never = (tag) => `${(100 * (1 - total(tag, "mutated") / total(tag, "rows"))).toFixed(1)}%`;     // right for every row if it always said "no mutation"
  const tagName = (tag) => (tag === "cv" ? V.cv.name : tag === "external2" ? V.external2.name : V.external.name);
  const baselines = [`${never("cv")} of the ${V.cv.name} rows`, `${never("external")} of the ${V.external.name} rows`]
    .concat(V.external2 ? [`${never("external2")} of the ${V.external2.name} rows (one row per patient and gene, scored by the highest likelihood among the gene's categories)`] : []);
  const cell = (tag, w) => {
    const t = V.mutationWords[tag][w], real = total(tag, "mutated");
    return (
      <td key={tag}>
        {outOf(t.mutated, t.rows)}
        <div className="muted small" title={`${tagName(tag)} has ${real.toLocaleString("en-US")} real mutations among these rows; this word was given to ${t.mutated.toLocaleString("en-US")} of them`}>holds {outOf(t.mutated, real)} of all real mutations</div>
      </td>
    );
  };
  return (
    <div className="word-accuracy" data-word-accuracy>
      <table className="mut">
        <thead><tr><th>Rated</th><th>Mutation really there, {V.cv.name}</th><th>Mutation really there, {V.external.name} (independent)</th>{V.external2 && <th>Mutation really there, {V.external2.name} (independent, {V.external2.genes} genes)</th>}</tr></thead>
        <tbody>
          {WORDS.map((w) => (
            <tr key={w}>
              <td><b>{w}</b> <span className="muted small">{BAND_TEXT[w]}</span></td>
              {cell("cv", w)}
              {cell("external", w)}
              {V.external2 && cell("external2", w)}
            </tr>
          ))}
        </tbody>
      </table>
      <p className="muted small" data-word-baseline>
        Checked against known answers (each specimen or patient and mutation counted once; {V.cv.name}: {V.cv.specimens.toLocaleString("en-US")} specimens from {V.cv.donors.toLocaleString("en-US")} donors), not a promise for new data.
        Most rows have no mutation, so a model that always answered no would be right for {andList(baselines)} and find none of the real mutations: the second line of each cell is what the word catches.
      </p>
    </div>
  );
}

// What the RNA reads add, measured: the same words on the BeatAML specimens that have an RNA BAM (cross-validated) and on TCGA-LAML (a cohort
// with another aligner and shorter reads, where only a finding that shows a mutation counts), expression alone beside expression with reads.
export function ReadsAccuracy() {
  const E = READS_EVIDENCE;
  const WORDS = ["likely", "possible", "unlikely"];
  const cohorts = [E.beataml, E.tcga].filter(Boolean);
  const unit = (c) => (c.specimens ? `${c.specimens.toLocaleString("en-US")} specimens` : `${c.cases.toLocaleString("en-US")} patients`);
  const never = (w) => `${(100 * (1 - w.carriers / w.rows)).toFixed(1)}%`;
  const falseLikely = (w) => w.likely.rows - w.likely.mutated;
  const share = (k, n) => `${n ? Math.round((100 * k) / n) : 0}%`;
  const ratio = (f) => share(f.real, f.real + f.not_mutated);
  const strongText = E.tcga ? `${ratio(E.beataml.findings.strong)} of the BeatAML findings and ${ratio(E.tcga.findings.strong)} of the TCGA-LAML ones` : `${ratio(E.beataml.findings.strong)} of the BeatAML findings`;
  const weakText = E.tcga ? `${ratio(E.beataml.findings.weak)} and ${ratio(E.tcga.findings.weak)}` : ratio(E.beataml.findings.weak);
  const cell = (key, w, word) => {
    const t = w[word];
    return (
      <td key={key}>
        {outOf(t.mutated, t.rows)}
        <div className="muted small" title={`${w.carriers.toLocaleString("en-US")} real mutations among these rows; this word was given to ${t.mutated.toLocaleString("en-US")} of them`}>holds {outOf(t.mutated, w.carriers)} of all real mutations</div>
      </td>
    );
  };
  return (
    <div className="word-accuracy" data-reads-accuracy>
      <table className="mut">
        <thead>
          <tr><th rowSpan={2}>Rated</th>{cohorts.map((c) => <th key={c.name} colSpan={2}>Mutation really there, {c.name} ({unit(c)}{c === E.tcga ? ", independent; hotspot categories only; positive findings only" : ""})</th>)}</tr>
          <tr>{cohorts.map((c) => [<th key={`${c.name}-e`}>expression alone</th>, <th key={`${c.name}-r`}>with RNA reads</th>])}</tr>
        </thead>
        <tbody>
          {WORDS.map((word) => (
            <tr key={word}>
              <td><b>{word}</b> <span className="muted small">{BAND_TEXT[word]}</span></td>
              {cohorts.map((c) => [cell(`${c.name}-e`, c.expression, word), cell(`${c.name}-r`, c.reads, word)])}
            </tr>
          ))}
        </tbody>
      </table>
      <p className="muted small" data-reads-baseline>
        Rows rated likely that were not mutated: {cohorts.map((c) => `${c.name} ${falseLikely(c.expression)} with expression alone, ${falseLikely(c.reads)} with reads`).join("; ")}.
        A model that always answered no would be right for {cohorts.map((c) => `${never(c.expression)} of the ${c.name} rows`).join(" and ")} and find none of the real mutations.
        {readsUsedSentence(E.beataml)}
        A finding with at least {E.grade.alt_reads} reads that are at least {Math.round(100 * E.grade.share)}% of the reads at the site (strong) was right for {strongText}; any other finding (weak) for {weakText}, and it moves a likelihood less.
        {E.beataml.missense && ` A missense or in-frame change on its own, with no truncating finding in the category, was right for ${ratio(E.beataml.missense.only)} of the BeatAML findings (${E.beataml.missense.only.real} real, ${E.beataml.missense.only.not_mutated} not mutated) and is shown as at most ${Math.round(100 * E.beataml.missense.ceiling)}%.`}
        Which donors are held out moves the BeatAML counts a little: real mutations rated likely {E.beataml.donor_folds.likely_real[0]}-{E.beataml.donor_folds.likely_real[1]}, unlikely {E.beataml.donor_folds.unlikely_real[0]}-{E.beataml.donor_folds.unlikely_real[1]}, rated likely that were not mutated {E.beataml.donor_folds.false_likely[0]}-{E.beataml.donor_folds.false_likely[1]}.
        Measured on past data, not a promise for new data; a mutation that the patient's reads do not show can still be there.
      </p>
      <p className="muted small" data-reads-like-for-like>
        Like for like: TCGA-LAML can only be read at the hotspot sites. On the {E.beataml.hotspot.categories} hotspot categories alone, BeatAML reads rate {share(E.beataml.hotspot.reads.likely.mutated, E.beataml.hotspot.reads.carriers)} of the real mutations likely (expression alone {share(E.beataml.hotspot.expression.likely.mutated, E.beataml.hotspot.expression.carriers)}) and {share(E.beataml.hotspot.reads.unlikely.mutated, E.beataml.hotspot.reads.carriers)} unlikely ({share(E.beataml.hotspot.expression.unlikely.mutated, E.beataml.hotspot.expression.carriers)}), and {share(E.beataml.hotspot.reads.likely.mutated, E.beataml.hotspot.reads.likely.rows)} of the likely ratings are real ({share(E.beataml.hotspot.expression.likely.mutated, E.beataml.hotspot.expression.likely.rows)}).
        On all {E.beataml.panel.categories} categories of the panel on the same specimens ({E.beataml.panel.without_reads} have no read evidence and stay as they were): {share(E.beataml.panel.reads.likely.mutated, E.beataml.panel.reads.carriers)} of the real mutations rated likely (expression alone {share(E.beataml.panel.expression.likely.mutated, E.beataml.panel.expression.carriers)}), {share(E.beataml.panel.reads.unlikely.mutated, E.beataml.panel.reads.carriers)} rated unlikely ({share(E.beataml.panel.expression.unlikely.mutated, E.beataml.panel.expression.carriers)}), {share(E.beataml.panel.reads.likely.mutated, E.beataml.panel.reads.likely.rows)} of the likely ratings real ({share(E.beataml.panel.expression.likely.mutated, E.beataml.panel.expression.likely.rows)}).
      </p>
    </div>
  );
}

// What reads that cross a fusion junction add to the fusion screen, measured on the BeatAML specimens that have an RNA BAM: each signature's own out-of-fold score
// alone beside the score with reads, at the screen's own call cut-off, and how often the reads alone found the fusion.
export function FusionReadsAccuracy() {
  const F = READS_EVIDENCE.fusions;
  if (!F) return null;
  const n = F.specimens;
  const row = (c) => (
    <tr key={c.category}>
      <td><b>{c.label}</b></td>
      <td>{c.cases}</td>
      <td>{c.signature.found} / {alarms(c.signature.false_alarms)}</td>
      <td>{c.reads.found} / {alarms(c.reads.false_alarms)}</td>
      <td>{c.reads_only.found_carriers} of {c.cases} cases; {c.reads_only.found_non_carriers} of the {n - c.cases} others</td>
    </tr>
  );
  const never = (c) => `${(100 * (1 - c.cases / n)).toFixed(0)}%`;
  const m = F.mutation_row;
  return (
    <div className="word-accuracy" data-fusion-reads-accuracy>
      <table className="mut">
        <thead><tr><th>Fusion</th><th>Real cases</th><th title="Found: real cases the signature rated at its own call cut-off or higher (45% for the urgent APL screen, 50% for the others)">Signature alone</th><th>With junction reads</th><th>Junction reads alone ({F.found_min_fragments} or more reads)</th></tr></thead>
        <tbody>{F.categories.map(row)}</tbody>
      </table>
      <p className="muted small" data-fusion-reads-baseline>
        {n} BeatAML specimens with an RNA BAM, the signature scores made without each donor (out-of-fold). A junction counts when {F.found_min_fragments} or more reads cross it and it is not background in this cohort; it raises a likelihood, and finding none changes nothing.
        Answering no for everyone would be right for {F.categories.map((c) => `${never(c)} (${c.label.split(" (")[0]})`).join(", ")} and find none of the cases.
        {m ? ` The mutation table's KMT2A fusion row uses the same reads: ${m.expression.found} of ${m.cases} cases rated likely with expression alone, ${m.reads.found} with reads; ${alarms(m.expression.false_alarms)} before, ${m.reads.false_alarms} after.` : ""}
        {F.not_listed ? ` ${F.not_listed}` : ""}
        Measured on past data in one cohort, not a promise for new data.
      </p>
    </div>
  );
}

export function Mutations({ report, showAll = false }) {
  const [all, setAll] = useState(false);
  const [allFusions, setAllFusions] = useState(false);
  const rows = mutationRows(report);
  const notable = rows.filter((r) => r.notable);
  const shown = showAll || all ? rows : (notable.length ? notable : rows.slice(0, 14));
  const cal = report.calibration;
  const mismatch = referenceMismatchOf(report);
  const bf = bulkFusionsOf(report);
  // The fusion screen scores a fixed list of signatures. A table of them is a screen result, not a list of predicted fusions: say how many
  // were rated likely (the same words and bands as the mutations above), and show the others only when asked (or when they are close).
  const fusionRows = bf ? bf.predictions : [];
  const fusionShown = showAll || allFusions ? fusionRows : fusionRows.filter((p) => p.call === "present" || (num(p.calibrated_probability) ?? 0) >= POSSIBLE_AT);
  const fusionLikely = fusionRows.filter((p) => { const l = fusionVerdictOf(p).level; return l === "medium" || l === "flag"; }).length;
  // The measured counts come from bulk RNA-seq (TCGA-LAML, AMLCG and Leucegene adults, TARGET-AML children), so they are not quoted for a single-cell pseudobulk report or a re-referenced call.
  const bulkRows = rows.some((r) => r.source.startsWith("bulk_rna (BeatAML-trained") && !r.source.includes("re-referenced"));
  const showWordAccuracy = Boolean(cal) && bulkRows && rows.some((r) => r.calibrated !== null);
  const fusionEvidence = bf && !bf.experimentalOnScRNA ? VALIDATION.fusions : {};
  const callerReason = report.mutation_caller && report.mutation_caller.reason;
  const noRows = describeFailure(callerReason, callerReason ? "The mutation caller did not run for this sample." : "No mutation predictions in this report.");
  return (
    <section className="card">
      <h2>{report.rna_reads && report.rna_reads.available ? "Mutations predicted from expression and RNA reads" : "Mutations predicted from expression"}</h2>
      <p className="muted small">{cal
        ? (cal.method === "hybrid_external_plus_oof_platt"
          ? "Likelihood = chance the gene is mutated. Externally validated categories use TCGA-LAML + 32266596 Platt calibration (showing Ext. AUROC); categories without external carriers use BeatAML2 internal CV Platt (marked internal only). Every call needs sequencing before it guides treatment."
          : cal.method === "oof_platt"
            ? "Likelihood = chance the gene is mutated, calibrated from BeatAML2 internal out-of-fold Platt scaling. Every call needs sequencing before it guides treatment."
            : "Likelihood = chance the gene is mutated, calibrated on external cohorts (TCGA-LAML + 32266596). Every call needs sequencing before it guides treatment.")
        : "This report has no calibrated likelihoods (it was made before calibration was added); the score shown is the model's rank against its reference cohort, not a chance. Run the patient again to get likelihoods."}
        {cal && ` The Assessment column puts that likelihood in words: likely 50% or more, possible 20% to 50%, unlikely under 20%. A model too weak to rate is marked not rated.${showAll ? "" : " Rows under 20% are hidden until you press Show all."}`}</p>
      <ReadsNote report={report} />
      {mismatch && (
        <div className="warn-box" role="alert">
          <AlertTriangle size={15} />
          <span><b>Reference mismatch ({mismatch.ratio ? `${mismatch.ratio}x` : `mean |z| = ${mismatch.mean_abs_z}`}).</b> {mismatch.detail || "This specimen differs substantially from the reference cohort; treat call thresholds as unreliable."}</span>
        </div>
      )}
      {!rows.length ? <Unavailable details={noRows.details}>{noRows.text}</Unavailable> : (
        <table className="mut">
          <thead><tr><th>Gene</th><th>Variant</th><th title="The likelihood to the right, in words: likely 50% or more, possible 20% to 50%, unlikely under 20%">Assessment</th><th>Likelihood</th><th title="External cohort AUROC when validated, otherwise BeatAML2 internal donor-grouped CV AUROC">Model accuracy</th></tr></thead>
          <tbody>
            {shown.map((r) => (
              <tr key={r.category} className={r.verdict.level === "medium" || r.verdict.level === "flag" ? "present" : (r.verdict.level === "low" ? "weak-present" : "")}>
                <td><b>{r.gene}</b>{r.supplied && <span className="chip seq" title="You entered this mutation as sequenced">sequenced</span>}<ReadsChip r={r} /></td>
                <td className="muted">{r.variant}</td>
                <td><Verdict r={r} /></td>
                <td><LikelihoodBar value={r.calibrated} label={r.basis || ""} alone={r.readsAlone} /> {r.calibrated == null && r.present && <span className="muted small" title={r.basis || ""}>(score {pct(r.score)})</span>}</td>
                <td className="muted">
                  {r.readsAlone
                    ? <span title="The expression model cannot rate this gene (its cross-validated AUROC is below 0.65), so the likelihood comes from the patient's RNA reads alone">reads only</span>
                    : num(r.externalAuroc) !== null
                    ? <>Ext {r.externalAuroc.toFixed(2)}{num(r.cvAuroc) !== null ? ` (CV ${r.cvAuroc.toFixed(2)})` : ""}</>
                    : num(r.externalGeneAuroc) !== null
                      ? <span title="Gene-level external AUROC (TCGA+32266596); variant-specific probability uses BeatAML OOF Platt">Gene Ext {r.externalGeneAuroc.toFixed(2)}{num(r.cvAuroc) !== null ? ` (CV ${r.cvAuroc.toFixed(2)})` : ""}</span>
                      : num(r.cvAuroc ?? r.auroc) !== null
                        ? <>CV {(r.cvAuroc ?? r.auroc).toFixed(2)} <span className="chip" title="No external cohort validation yet">internal only</span></>
                        : "–"}
                  {r.reads && r.reads.status !== "low_coverage" && r.readsAuroc !== null && <span className="chip" title="Cross-validated on BeatAML specimens with RNA reads (the same category, reads and expression together)">with reads CV {r.readsAuroc.toFixed(2)}</span>}
                  {r.readsAloneAuroc && <ReadsAloneChip a={r.readsAloneAuroc} />}
                  {r.weak && <span className="chip warn" title={r.confidence || ""}>abstain</span>}
                </td>
              </tr>))}
          </tbody>
        </table>)}
      {!showAll && rows.length > shown.length && <button className="btn ghost small" onClick={() => setAll(true)}>Show all {rows.length} categories</button>}
      {showWordAccuracy && <WordAccuracy />}
      {report.rna_reads && report.rna_reads.available && <ReadsAccuracy />}
      {bf && bf.predictions.length > 0 && (
        <>
          <h3 style={{ marginTop: 16 }}>
            {bf.experimentalOnScRNA
              ? "Experimental cytogenetic fusion screen (scRNA pseudobulk — unvalidated on single-cell)"
              : "Cytogenetic fusion screen (bulk RNA signature · confirm by FISH/karyotype)"}
          </h3>
          <p className="muted small" data-fusion-summary>
            {fusionLikely === 0
              ? `No fusion signature was rated likely (${fusionRows.length} screened).`
              : `${fusionLikely} of ${fusionRows.length} fusion signatures screened ${fusionLikely === 1 ? "was" : "were"} rated likely.`}
            {" Other rearrangements are not screened."}
            {fusionShown.length < fusionRows.length ? ` Signatures rated unlikely (under ${pct(POSSIBLE_AT)}) are hidden.` : ""}
            {bf.reads && bf.reads.scanned && (
              <span data-fusion-reads-note>
                {" The RNA reads were searched for the exon junctions of these fusions: "}
                {(bf.reads.found || []).length
                  ? `reads cross the junction of ${(bf.reads.found || []).map((k) => (fusionRows.find((p) => p.fusion === k) || {}).label || k).join(", ")}, which raises ${(bf.reads.found || []).length === 1 ? "its likelihood" : "their likelihoods"}.`
                  : "none was found, which does not rule a fusion out."}
              </span>
            )}
          </p>
          {fusionShown.length > 0 && (
          <table className="mut">
            <thead><tr><th>Fusion / karyotype</th><th title="The likelihood to the right, in words: likely 50% or more, possible 20% to 50%, unlikely under 20%">Assessment</th><th>Likelihood</th><th title="AUROC (FIMM: patients of a cohort the signature was never built on, a patient's specimens averaged; CV: cross-validated on the training cohorts), and how many real cases the signature found and how many false alarms it raised in adults (TCGA-LAML and Leucegene, scored by a copy of the signature built without that cohort; AMLCG and Shanghai, which no signature was built on, by the signature itself) and in children (TARGET-AML, by a copy built without it). Hover a line for the share of flagged patients that were right and for what always answering no would score">Model accuracy</th><th>Confirmatory test</th></tr></thead>
            <tbody>
              {fusionShown.map((p) => {
                const ev = fusionEvidence[p.fusion];
                return (
                <tr key={p.fusion} className={fusionRowClass(p)}>
                  <td>
                    <b>{p.label}</b>
                    <FusionReadsChip p={p} />
                    {p.urgent_apl_screen && <span className="chip warn" style={{ marginLeft: 6 }}>URGENT FISH</span>}
                  </td>
                  <td><FusionVerdict p={p} /></td>
                  <td><LikelihoodBar value={num(p.calibrated_probability)} /></td>
                  <td className="muted">
                    {num(p.external_fimm_auroc) !== null
                      ? <>FIMM {p.external_fimm_auroc.toFixed(2)}{num(p.cv_auroc) !== null ? ` (CV ${p.cv_auroc.toFixed(2)})` : ""}</>
                      : num(p.cv_auroc) !== null
                        ? <>CV {p.cv_auroc.toFixed(2)} <span className="chip">internal</span></>
                        : "–"}
                    {ev && <FusionRecord ev={ev} />}
                  </td>
                  <td className="muted small">{p.confirmatory_test}</td>
                </tr>
                );
              })}
            </tbody>
          </table>
          )}
          {!showAll && fusionRows.length > fusionShown.length && <button className="btn ghost small" onClick={() => setAllFusions(true)}>Show all {fusionRows.length} fusions screened</button>}
          {bf.reads && bf.reads.scanned && <FusionReadsAccuracy />}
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

// The out-of-distribution caveat, repeated where survival, remission and drug numbers are read.
function OodNote({ report }) {
  const mm = referenceMismatchOf(report);
  if (!mm) return null;
  return (
    <div className="warn-box" role="alert" data-ood-note>
      <AlertTriangle size={15} />
      <span><b>Out-of-distribution sample.</b> Expression differs strongly from the {mm.reference || "reference"} cohort; treat the numbers below as unreliable.</span>
    </div>
  );
}

// One drug row. Its cautions (the skeptic's challenges) sit under the drug: collapsed behind a count badge on screen,
// expanded in the PDF.
function DrugRow({ x, isContra, printMode }) {
  const [open, setOpen] = useState(false);
  const c = drugCautions(x);
  const expanded = printMode || open;
  const rowStyle = isContra ? { background: "rgba(220, 38, 38, 0.08)" } : undefined;
  return (
    <>
      <tr style={rowStyle}>
        <td>
          <b>{x.inhibitor}</b>
          {c.count > 0 && (printMode
            ? <span className="chip caution-badge">{c.count} caution{c.count > 1 ? "s" : ""}</span>
            : <button type="button" className="chip caution-badge" aria-expanded={open} onClick={() => setOpen(!open)}>{c.count} caution{c.count > 1 ? "s" : ""} {open ? "▾" : "▸"}</button>)}
        </td>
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
        </td>
      </tr>
      {expanded && c.count > 0 && (
        <tr className="caution-row" style={rowStyle}>
          <td colSpan={5} className="small">
            {c.items.length ? (
              <ul className="cautions">{c.items.map((t, i) => <li key={i}>{t}</li>)}</ul>
            ) : <span className="muted">The report counts {c.count} caution{c.count > 1 ? "s" : ""} for this drug but did not store the text. Run the patient again to read {c.count > 1 ? "them" : "it"}.</span>}
            {c.count > c.items.length && c.items.length > 0 && <div className="muted">Showing {c.items.length} of {c.count}; the rest were not stored in the report.</div>}
          </td>
        </tr>
      )}
    </>
  );
}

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
      <OodNote report={report} />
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
      ) : <Unavailable details={rem.reasonDetails}>{rem.reason}</Unavailable>}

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
            const renderRow = (x, i, isContra) => <DrugRow key={`${isContra ? "c" : "ok"}-${i}`} x={x} isContra={isContra} printMode={printMode} />;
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
      ) : <Unavailable details={d.reasonDetails}>{d.reason}</Unavailable>}
      {d.available && d.note && <p className="muted small">{d.note}</p>}
      {d.available && <p className="muted small">{d.caveat}</p>}
    </section>
  );
}

export function Survival({ report }) {
  const s = report.survival || {};
  const pts = survivalCurve(report);
  if (s.available === false || !pts.length) {
    const why = describeFailure(s.reason, s.reason ? "The survival model did not run for this sample." : "Survival was not estimated for this sample.");
    return <section className="card"><h2>Survival</h2><Unavailable details={why.details}>{why.text}</Unavailable></section>;
  }
  const acc = s.model_accuracy || {};
  const rmst = s.rmst_years || {};
  const spread = s.observed_spread_in_this_risk_group || null;
  const p10p90 = spread && Array.isArray(spread.survival_years_p10_p90) ? spread.survival_years_p10_p90 : null;
  const ext = acc.external_validation || null;
  const strat = acc.treatment_stratum || null;
  return (
    <section className="card">
      <h2>Survival</h2>
      <OodNote report={report} />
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
              ? `; external TCGA-LAML C-index ${ext.c_index.toFixed(3)} (n=${ext.n}${num(ext.true_n1_zero_refit_c_index) !== null ? `, true n=1 frozen-ref ${ext.true_n1_zero_refit_c_index.toFixed(3)}` : ""}${num(ext.gain_over_age_cytogenetics) !== null ? `, ΔC vs Age+ELN ${ext.gain_over_age_cytogenetics >= 0 ? "+" : ""}${ext.gain_over_age_cytogenetics.toFixed(3)}, p=${num(ext.gain_over_age_cytogenetics_p_one_sided) !== null ? ext.gain_over_age_cytogenetics_p_one_sided.toFixed(3) : "n/a"}` : ""})${ext.amlcg && num(ext.amlcg.c_index) !== null ? `; AMLCG (n=${ext.amlcg.n}, ${ext.amlcg.deaths} deaths) C-index ${ext.amlcg.c_index.toFixed(3)}${num(ext.amlcg.age_eln_c_index) !== null ? `, age + ELN alone ${ext.amlcg.age_eln_c_index.toFixed(3)}` : ""}` : ""}.`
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

// What is known about how well the healthy-vs-AML check works on samples it was not trained on. The internal
// cross-validation AUROC is shown only as such; a figure the report does not carry is left out.
function GateValidation({ gate }) {
  const x = gateExternalOf(gate);
  return (
    <div className="gate-validation small" data-gate-validation>
      {x.hasExternal ? (
        <div>
          <b>External check</b> (GSE114868: the model was not fit on this set, but its settings were chosen while looking at it, so read these figures as optimistic):
          {x.auroc !== null ? ` AUROC ${x.auroc.toFixed(2)}` : ""}
          {x.healthySpecificity !== null ? `${x.auroc !== null ? ";" : ""} healthy specificity ${pct(x.healthySpecificity)}` : ""}
          {x.falseAmlRate !== null ? `${x.auroc !== null || x.healthySpecificity !== null ? ";" : ""} ${pct(x.falseAmlRate)} of the healthy samples were called AML` : ""}
          {x.nHealthy !== null ? ` (${x.nHealthy} healthy samples)` : ""}.
        </div>
      ) : <div className="muted">This report carries no external validation figure for the healthy-vs-AML check.</div>}
      {x.rnaseq && (
        <div data-gate-rnaseq>
          <b>On RNA-seq bone marrow</b> ({x.rnaseq.nCohorts !== null ? `${x.rnaseq.nCohorts} public cohorts of healthy marrow` : "public cohorts"}, never used to fit or tune it): of {x.rnaseq.nHealthy} healthy marrows {x.rnaseq.healthyControl} were called healthy
          {x.rnaseq.healthyIndeterminate !== null && x.rnaseq.healthyNotExcluded !== null ? ` (${x.rnaseq.healthyIndeterminate} indeterminate, ${x.rnaseq.healthyNotExcluded} AML not excluded)` : ""}
          {x.rnaseq.nAml !== null && x.rnaseq.amlNotExcluded !== null ? `; of ${x.rnaseq.nAml} AML samples ${x.rnaseq.amlNotExcluded} were AML not excluded` : ""}. So for RNA-seq, "AML not excluded" does not show that a marrow is leukaemic.
        </div>
      )}
      {x.sortedCd34Auroc !== null && <div>On sorted healthy CD34+ cells versus AML (FIMM) the check scored AUROC {x.sortedCd34Auroc.toFixed(2)}.</div>}
      <div className="muted">This check can be wrong on sorted CD34+ cells, which it cannot reliably tell apart from AML blasts.</div>
      {x.internalAuroc !== null && <div className="muted">Internal cross-validation AUROC {x.internalAuroc.toFixed(2)} (internal only).</div>}
    </div>
  );
}

// `printMode`: the PDF. When the input check failed, the sample check and the cell makeup are folded away on screen and left
// out of the PDF (QcGate), like Mutations, Treatment and Survival; the Input block below stays, because it says what failed.
export function Evidence({ report, printMode = false }) {
  const comp = compositionOf(report);
  const compWhy = compositionUnavailableOf(report);
  const coarse = report.coarse_composition && report.coarse_composition.available ? report.coarse_composition : null;
  const gateRaw = report.control_gate;
  const gate = gateRaw && gateRaw.available !== false ? gateRaw : null;
  const ing = report.ingest || {};
  const gateLabel = gate
    ? (gate.call === "control" ? "looks like healthy marrow"
      : gate.call === "indeterminate" ? "indeterminate (borderline)" : "AML not ruled out")
    : "";
  const gateText = gate ? stripPaths(gate.interpretation || gate.note || "") : "";
  const gateWhy = describeFailure(gateRaw && gateRaw.reason, "The healthy-vs-AML check did not run for this sample; results assume a clinically confirmed AML sample.");
  const qc = inputQcOf(report);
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
        <div className="warn-box"><AlertTriangle size={15} /><span>{stripPaths(ing.bulk_multi_sample_warning)}</span></div>
      )}
      <QcGate report={report} title="Sample check and cell makeup" printMode={printMode} nested><>
      <h3>Sample check</h3>
      {gate ? (<>
        <p>Healthy-vs-AML check: <b>{gateLabel}</b> (score {pct(gate.p_diseased)}). {gateText}</p>
        <GateValidation gate={gate} />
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
        <div className="warn-box" role="alert"><AlertTriangle size={15} /><span>{gateRaw ? gateWhy.text : "The healthy-vs-AML check was not available for this sample; results assume a clinically confirmed AML sample."}
          {gateRaw && gateWhy.details && <details className="fail-details"><summary>details</summary><pre>{gateWhy.details}</pre></details>}</span></div>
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
      </>) : compWhy ? <Unavailable>{compWhy}</Unavailable>
        : <Unavailable>Cell makeup needs a single-cell sample (or a bulk sample with enough matched genes for 9-lineage deconvolution).</Unavailable>}
      </></QcGate>
      <h3>Input</h3>
      <dl className="kv">
        <dt>Source</dt><dd><code>{baseName(ing.source || (report.provenance || {}).source) || "–"}</code></dd>
        {qc && (<><dt>Input check</dt><dd data-input-check>{qc.status === "ok" ? "passed" : qc.status === "warn" ? "warning" : "failed"}
          {qc.geneOverlap !== null ? ` · gene overlap ${pct(qc.geneOverlap)}` : ""}
          {qc.profileCorrelation !== null ? ` · profile correlation ${qc.profileCorrelation.toFixed(2)}` : ""}
          {qc.notes.length > 0 && <div className="muted small">{qc.notes.join(" ")}</div>}</dd></>)}
        <dt>Type</dt><dd>{ing.input_kind || report.mode}</dd>
        {ing.bulk_column && (<><dt>Sample column</dt><dd><code>{ing.bulk_column}</code></dd></>)}
        {ing.n_genes && (<><dt>Genes read</dt><dd>{ing.n_genes}</dd></>)}
        {ing.bulk_scale_detected && (<><dt>Scale detected</dt><dd>{ing.bulk_scale_detected}</dd></>)}
        <dt>Mutation caller</dt><dd>{[(report.mutation_caller || {}).caller, ((report.mutation_caller || {}).predictor || {}).trained_on].filter(Boolean).join(" · ") || "–"}</dd>
      </dl>
    </section>
  );
}
