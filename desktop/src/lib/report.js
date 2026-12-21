// Pure helpers that turn a pipeline report (patient_report.json) into what the screens show.
// Every helper tolerates a missing section and returns an "unavailable" shape instead of throwing.

export const num = (v) => (typeof v === "number" && Number.isFinite(v) ? v : null);
export const pct = (v, d = 0) => (num(v) === null ? "–" : `${(v * 100).toFixed(d)}%`);

// ---- display safety: no directories, no Python tracebacks -----------------------------------------------------------

// The last path segment of a Windows or POSIX path. A report must never show where a file lived on disk.
export const baseName = (p) => String(p == null ? "" : p).split(/[\\/]/).filter(Boolean).pop() || "";

// Replace any absolute path inside free text with its file name (engine messages sometimes quote paths).
export function stripPaths(text) {
  return String(text == null ? "" : text)
    .replace(/(?<!\w)[A-Za-z]:[\\/](?:[^\\/\s"'<>|,;]+(?: [^\\/\s"'<>|,;]+)?[\\/])*[^\\/\s"'<>|,;]+/g, (m) => baseName(m) || m)
    .replace(/(?<![\w.:/])\/(?:[\w.@+~-]+\/)+[\w.@+~-]*/g, (m) => baseName(m) || m);
}

const EXCEPTION_TEXT = /Traceback \(most recent call last\)|\bFile "[^"]*", line \d+|(?:[A-Za-z_][\w.]*)?(?:Error|Exception)\s*[:(]|\bat [\w.$<>]+\([^)]*:\d+\)/;
export const looksLikeException = (text) => EXCEPTION_TEXT.test(String(text == null ? "" : text));

// An error thrown across the Electron bridge arrives as "Error invoking remote method 'x:y': Error: <message>"; the reader needs only <message>.
export function bridgeMessage(e) {
  const raw = e && typeof e === "object" && "message" in e ? e.message : e;
  return String(raw == null ? "" : raw).replace(/^Error invoking remote method '[^']*':\s*(?:[A-Za-z]*Error:\s*)?/, "").trim();
}

// A layer failure as one readable sentence, with the raw text kept apart for a collapsible "details".
export function describeFailure(raw, fallback) {
  const text = String(raw == null ? "" : raw).trim();
  if (!text) return { text: fallback, details: null };
  if (!looksLikeException(text)) return { text: stripPaths(text), details: null };
  return { text: fallback, details: stripPaths(text) };
}

// ---- report version, input check, and what the engine accepted ------------------------------------------------------

export const MIN_SCHEMA_VERSION = 2;
export const LEGACY_REPORT_TEXT = "This report was made by an older version of MOSAIC-AML. Re-run the patient to get the current analysis.";
export const QC_FAIL_TEXT = "This input does not look like bone marrow RNA; results below are not reliable.";
export const QC_WARN_TEXT = "The input check found problems with this sample; read the results below with caution.";

// The failed-check sentence for THIS report. The engine says why the check failed (input_qc.fail_cause); a table that
// fails only because it lacks too many of the genes the models need is not blamed on the sample. A report without the
// field (saved by an older build) and every other cause keep the original wording.
export function qcFailText(qc) {
  if (qc && qc.failCause === "coverage") {
    const n = qc.nGenesMissing, m = qc.nModelGenes;
    const count = n !== null && m ? ` (${n.toLocaleString("en-US")} of ${m.toLocaleString("en-US")})` : "";
    return `This table is missing too many of the genes the models need${count}; results below are not reliable.`;
  }
  return QC_FAIL_TEXT;
}

export function schemaInfo(report) {
  const version = num(report && report.schema_version);
  return { version, legacy: version === null || version < MIN_SCHEMA_VERSION };
}

export function inputQcOf(report) {
  const q = report && report.input_qc;
  if (!q || typeof q !== "object" || !["ok", "warn", "fail"].includes(q.status)) return null;
  const modelGenes = num(q.n_model_genes), matched = num(q.n_genes_matched);
  return {
    status: q.status,
    geneOverlap: num(q.gene_overlap),
    profileCorrelation: num(q.profile_correlation),
    notes: (Array.isArray(q.notes) ? q.notes : []).map((n) => stripPaths(n)).filter(Boolean),
    // why a failed check failed (engine field; null in a report saved by an older build) and how many model genes
    // the table lacks
    failCause: typeof q.fail_cause === "string" ? q.fail_cause : null,
    nModelGenes: modelGenes,
    nGenesMissing: modelGenes !== null && matched !== null && modelGenes >= matched ? modelGenes - matched : null,
  };
}

// What the header may say was sequenced: only what the engine accepted, never the raw text that was typed.
export function headerMutations(meta, report) {
  const ing = report && report.ingest;
  const list = (v) => (Array.isArray(v) ? v.map(String).filter(Boolean) : []);
  if (ing && Array.isArray(ing.mutations_supplied)) {
    return { checked: true, accepted: list(ing.mutations_supplied), ignored: list(ing.unrecognized_mutations), entered: "" };
  }
  return { checked: false, accepted: [], ignored: [], entered: meta && meta.mutations ? String(meta.mutations).trim() : "" };
}

// Why each typed mutation that was not used was left out: {token: reason}, in the engine's own plain words (empty for a report
// made before the engine wrote reasons). A token can be understood and still unused (a variant of uncertain significance, a
// gene the model has no category for), so "not recognized" is not always the reason.
export function ignoredMutationReasons(report) {
  const r = report && report.ingest && report.ingest.unrecognized_mutation_reasons;
  if (!r || typeof r !== "object" || Array.isArray(r)) return {};
  const out = {};
  for (const [token, why] of Object.entries(r)) {
    if (typeof why === "string" && why.trim()) out[String(token)] = stripPaths(why).trim();
  }
  return out;
}

// The version line names the build that MADE the report (the engine records it); the build that is showing it is added
// only when it differs, so an older report is never labelled with today's version.
export function versionLine(report, appVersion) {
  const s = schemaInfo(report);
  const made = report && typeof report.app_version === "string" && report.app_version.trim() ? report.app_version.trim().replace(/^v/i, "") : "";
  const schema = s.version === null ? "report version not recorded" : `report schema ${s.version}`;
  if (made) {
    const viewed = appVersion && String(appVersion) !== made ? ` · shown by v${appVersion}` : "";
    return `Made by MOSAIC-AML desktop v${made} · ${schema}${viewed}`;
  }
  return `${appVersion ? `Shown by MOSAIC-AML desktop v${appVersion}` : "MOSAIC-AML desktop"} · ${schema} · version that made it not recorded`;
}

export const FORCE_AML_CONFIRM = "Re-run this patient as confirmed AML?\n\n"
  + "This overrides the healthy-marrow check: the AML mutation, remission, survival and drug models will run even though "
  + "the check called this sample healthy marrow. Only do this if the diagnosis of AML is already confirmed.\n\n"
  + "The current report for this patient will be replaced.";

export function confirmForceAml(confirmFn) {
  return Boolean(confirmFn(FORCE_AML_CONFIRM));
}

// External validation of the healthy-vs-AML gate. Reads whichever of these fields the engine wrote; absent ones stay null.
export function gateExternalOf(gate) {
  const g = gate || {};
  const obj = (v) => (v && typeof v === "object" ? v : {});
  const e = obj(g.external_gse114868);
  const f = obj(g.external_fimm);
  const first = (...vs) => { for (const v of vs) if (num(v) !== null) return v; return null; };
  const out = {
    auroc: first(g.external_gse114868_auroc, e.auroc),
    healthySpecificity: first(g.external_gse114868_healthy_specificity, g.external_gse114868_healthy_spec, e["healthy_spec_at_0.35"], e.healthy_specificity),
    falseAmlRate: first(g.external_gse114868_false_aml_rate, g.external_gse114868_healthy_false_aml, e["healthy_false_aml_ge_0.65"], e.healthy_false_aml_rate),
    nHealthy: first(g.external_gse114868_n_healthy, e.n_healthy),
    sortedCd34Auroc: first(g.external_fimm_auroc, g.external_sorted_cd34_auroc, f.auroc),
    internalAuroc: first(g.cv_auc, g.cv_auroc),
  };
  out.hasExternal = out.auroc !== null || out.healthySpecificity !== null || out.falseAmlRate !== null;
  // healthy and AML bone marrow from public RNA-seq cohorts the check was never fitted on (deliverables/validation_amlcg.json); the microarray figures above are the only others
  const r = obj(g.external_rnaseq);
  out.rnaseq = num(r.n_healthy) !== null && num(r.healthy_control) !== null
    ? { nHealthy: r.n_healthy, healthyControl: r.healthy_control, healthyIndeterminate: num(r.healthy_indeterminate) !== null ? r.healthy_indeterminate : null,
        healthyNotExcluded: num(r.healthy_not_excluded) !== null ? r.healthy_not_excluded : null,
        nAml: num(r.n_aml) !== null ? r.n_aml : null, amlNotExcluded: num(r.aml_not_excluded) !== null ? r.aml_not_excluded : null,
        nCohorts: Array.isArray(r.healthy_cohorts) ? r.healthy_cohorts.length : null }
    : null;
  return out;
}

export const gateDidNotRun = (report) => Boolean(report && report.control_gate && report.control_gate.available === false);

const NICE = {
  "exon12_frameshift": "exon 12 frameshift", "LOF": "loss of function", "hotspot_DBD": "hotspot (DNA-binding)",
  "LOF/splice/frameshift": "truncating", "other_TKD_or_JM": "other kinase/JM", "TKD_D835/I836": "TKD D835/I836",
  "biallelic_or_double": "biallelic", "Nterminal_frameshift/nonsense": "N-terminal truncating", "nonR882": "non-R882",
};

export function splitCategory(cat) {
  const s = String(cat || "");
  if (s.startsWith("FLT3_ITD")) return { gene: "FLT3", variant: "ITD" };
  const i = s.indexOf("_");
  if (i < 0) return { gene: s, variant: "" };
  const v = s.slice(i + 1);
  return { gene: s.slice(0, i), variant: NICE[v] || v.replace(/_/g, " ") };
}

export function strength(r) {
  return num(r && r.calibrated_probability) ?? null;
}

// Plain-language label for how likely a call is. Calibrated values carry their meaning; uncalibrated ones say so.
// There is deliberately no word above "likely": checked on the public TCGA-LAML cohort (151 patients, never used to train the
// mutation models), rows rated 50% or more were truly mutated about half the time (60 of 118) and rows rated 90% or more only 19 of 31,
// so a word that means "nearly certain" would say more than the evidence does. The number beside the word carries the rest.
export function likelihoodLabel(r) {
  const p = strength(r);
  if (p === null) return { level: "unrated", text: "not calibrated" };
  if (p >= LIKELY_AT) return { level: "medium", text: "likely" };
  if (p >= POSSIBLE_AT) return { level: "low", text: "possible" };
  return { level: "none", text: "unlikely" };
}

export function isWeakCall(r) {
  return Boolean(r && typeof r.confidence === "string" && r.confidence.startsWith("abstain") && !ratedByReads(r));
}

// A category the expression model cannot rate that the patient's RNA reads rate alone: the engine gives it a likelihood and the scope "reads_only", and leaves the
// "abstain" confidence on it so that the treatment, drug-response and survival sections go on ignoring it. Here it is a rated row like any other.
export function ratedByReads(r) {
  return Boolean(r && r.calibration_scope === "reads_only" && num(r.calibrated_probability) !== null);
}

// What the engine says about the cross-validated AUROC of the reads alone for a category they rate alone (`read_evidence.reads_alone`): the AUROC, its 95% range over
// donor-bootstrap resamples and the carrier specimens and donors behind it. Null when it is missing or malformed.
export function readsAloneOf(e) {
  const a = e && typeof e === "object" ? e.reads_alone : null;
  if (!a || typeof a !== "object" || num(a.auroc) === null) return null;
  const ci = Array.isArray(a.ci95) && a.ci95.length === 2 && num(a.ci95[0]) !== null && num(a.ci95[1]) !== null ? [a.ci95[0], a.ci95[1]] : null;
  return { auroc: a.auroc, ci95: ci, carrierSpecimens: num(a.carrier_specimens), carrierDonors: num(a.carrier_donors) };
}

// "A, B and C"
export const andList = (xs) => (xs.length > 1 ? `${xs.slice(0, -1).join(", ")} and ${xs[xs.length - 1]}` : (xs[0] || ""));

// Where the reads are used, in words, from the measured counts (`READS_EVIDENCE.beataml`): they refine the likelihood of the categories the expression model rates, rate the ones
// it cannot from the reads alone, and the rest have too few carriers.
export function readsUsedSentence(b) {
  const alone = Array.isArray(b.reads_alone) ? b.reads_alone : [];
  const genes = [...new Set(alone.map((c) => splitCategory(c).gene))];
  const left = b.categories - b.categories_with_reads;
  return [
    `The reads refine the likelihood of ${b.categories_with_reads - alone.length} of the ${b.categories} categories checked${alone.length ? ` and rate ${andList(genes)} from the reads alone, which the expression model cannot rate` : ""}`,
    ...(left > 0 ? [`${left === 1 ? "the other category has" : `the other ${left} categories have`} too few carriers`] : []),
    "no category was left out for looking worse",
  ].join("; ") + ".";
}

// A likelihood the reads alone give starts from a carrier rate under 2%, and a clean specimen ends far below 1%: "under 1%", not "0%", which reads as certainty.
export const pctReads = (v, alone = false) => (alone && num(v) !== null && v < 0.01 ? "under 1%" : pct(v));

// What the Mutations table says in its first column: the likelihood in words, never the model's raw present/absent cut-off call
// (that call is made at a score cut-off tuned to catch carriers, so for a rare mutation it fires when only 1 patient in 5, or fewer,
// with such a score truly carries it; the likelihood is the number a reader should act on). A model too weak to rate says so. A report
// made before calibration has no likelihood, so it keeps the model's own present/absent wording.
export function verdictOf(r) {
  if (isWeakCall(r)) return { level: "unrated", text: "not rated" };
  if (strength(r) === null) return r && r.call === "present" ? { level: "flag", text: "present" } : { level: "none", text: "absent" };
  return likelihoodLabel(r);
}

// The fusion screen's Assessment column: the same words on the same bands as the Mutations table, read from the signature's likelihood.
// The signature's own cut-off call (45% for the urgent APL screen, 50% to 55% for the others) stays in the hover text, so a row can no
// longer say "absent" beside 51% or "present" beside 50%. A report without a likelihood keeps the model's present/absent wording.
export function fusionVerdictOf(p) {
  const prob = num(p && p.calibrated_probability);
  if (prob === null) return p && p.call === "present" ? { level: "flag", text: "present" } : { level: "none", text: "absent" };
  const v = likelihoodLabel({ calibrated_probability: prob });
  return v.text === "likely" && cappedAtPossible(p) ? { level: "low", text: "possible" } : v;
}

// Signatures that never carry the word "likely". Complex karyotype / -7 / del(7q) is only partly visible in expression: scored by copies
// built without the cohort, the signature found 25 of 34 adults (TCGA-LAML) and 143 of 323 children (TARGET-AML) with 4 and 119 false
// alarms, so it tops out at "possible". (The version before this one stated a likelihood twice the real share, 51% where 22% were real,
// and its flagged rows were real 44% and 38% of the time.) The engine writes the ceiling into each row (word_ceiling); this list
// covers reports made before it did.
export const FUSION_WORD_CEILING = { complex_or_del7: "possible" };
export function cappedAtPossible(p) {
  const c = (p && p.word_ceiling) || (p && FUSION_WORD_CEILING[p.fusion]);
  return c === "possible";
}

// The likelihood at which a call is listed as a finding (Summary line, sidebar): "likely" or better.
export const LIKELY_AT = 0.5;
// The likelihood below which a row is hidden from the Mutations table until "Show all" is pressed.
export const POSSIBLE_AT = 0.2;

// The out-of-distribution flag: on a mutation call, or (when the engine writes it there) on the whole report,
// the survival model, the drug model or a remission model.
export function referenceMismatchOf(report) {
  const preds = (report && report.mutation_predictions) || [];
  const hit = preds.find((r) => r && r.reference_mismatch);
  if (hit) return hit.reference_mismatch;
  const tr = report && report.treatment_response;
  const layers = [report, report && report.survival, report && report.drug_response, ...(Array.isArray(tr) ? tr : tr ? [tr] : [])];
  const other = layers.find((l) => l && typeof l === "object" && l.reference_mismatch && typeof l.reference_mismatch === "object");
  return other ? other.reference_mismatch : null;
}

// A variant the engine classified as a benign polymorphism or a variant of uncertain significance.
export const isUnusedVariant = (v) => Boolean(v && (v.pathogenicity === "benign_polymorphism" || v.pathogenicity === "vus"));
export const UNUSED_LABEL = { benign_polymorphism: "benign polymorphism", vus: "uncertain significance" };
// Variants the engine used but could not judge: it had no rule for the gene, or the input gave no protein change.
export const NOT_ASSESSED_LABEL = { not_assessed: "pathogenicity not assessed", unannotated: "no protein change given" };

const isObj = (x) => Boolean(x) && typeof x === "object";

export function sequencingOf(report) {
  const s = report && report.sequencing_ingest;
  const emerg = Boolean(
    (s && (s.emergency_apl || (s.eln_2022_hint && s.eln_2022_hint.emergency)))
    || (report && report.consensus && report.consensus.emergency_alert)
  );
  if (!s && !emerg) return null;
  // A malformed entry (null, a bare string) is skipped, never allowed to break the whole section.
  const variants = (s && Array.isArray(s.variants)) ? s.variants.filter(isObj) : [];
  return {
    available: Boolean(s),
    // The engine records benign polymorphisms and variants of uncertain significance but does not use them for ELN
    // or the healthy-marrow check; the screens must not present them as findings.
    usedVariants: variants.filter((v) => !isUnusedVariant(v)),
    unusedVariants: variants.filter(isUnusedVariant),
    vcf: s && s.vcf ? baseName(s.vcf) : null,
    maf: s && s.maf ? baseName(s.maf) : null,
    fusionsFile: s && s.fusions_file ? baseName(s.fusions_file) : null,
    warnings: (s && Array.isArray(s.warnings)) ? s.warnings.map((w) => stripPaths(w)).filter(Boolean) : [],
    variants,
    fusions: (s && Array.isArray(s.fusions)) ? s.fusions.filter(isObj) : [],
    elnHint: (s && s.eln_2022_hint) ? s.eln_2022_hint : null,
    emergencyApl: emerg,
    emergencyAlert: (report && report.consensus && report.consensus.emergency_alert)
      || (emerg ? "CLINICAL EMERGENCY: PML::RARA fusion detected — initiate ATRA immediately and confirm by same-day FISH/RT-PCR." : null),
  };
}

// ---- the sequenced findings, as the Summary reads them ----------------------------------------------------------------

// Most items the one-line Summary names before it says how many more there are.
export const SEQ_LINE_MAX = 8;

// The engine's ELN-2022 reasons name the genes and lesions that set the category, except the two reasons that list variants
// it did NOT use. A variant in a gene those reasons name drives the call, so it is listed before the others.
const ELN_NOT_DRIVER = /^(Not used for ELN-2022|Accepted as asserted)/;
function elnDriverWords(seq) {
  const words = new Set();
  const reasons = seq.elnHint && Array.isArray(seq.elnHint.reasons) ? seq.elnHint.reasons : [];
  for (const r of reasons) {
    if (typeof r !== "string" || ELN_NOT_DRIVER.test(r)) continue;
    for (const w of r.toUpperCase().split(/[^A-Z0-9]+/)) if (w) words.add(w);
  }
  return words;
}

// "TP53 p.R175H" when the engine's token is only the gene (or a catch-all such as TP53_other); the token itself when it names the lesion.
const GENERIC_TOKEN = /_(other|SNV)$/;
function variantText(v) {
  const gene = String(v.gene || "");
  const token = String(v.token || "");
  const name = v.hgvsp && (!token || token === gene || GENERIC_TOKEN.test(token)) ? `${gene} ${v.hgvsp}`.trim() : (token || gene || "variant");
  const bits = [];
  if (num(v.vaf) !== null) bits.push(`VAF ${pct(v.vaf)}`);
  if (NOT_ASSESSED_LABEL[v.pathogenicity]) bits.push(NOT_ASSESSED_LABEL[v.pathogenicity]);
  return bits.length ? `${name} (${bits.join(", ")})` : name;
}

const fusionText = (f) => {
  const name = String(f.fusion || f.cyto_flag || "fusion");
  return f.low_confidence_urgent_confirm ? `${name} (low support, confirm)` : name;
};

// Every fusion and every variant the engine used, in the order a reader needs: fusions (emergencies first), then the variants that
// set the ELN category, then the rest by VAF. Nothing is dropped here; whoever shows only some of them must count the rest.
export function sequencedFindings(seq) {
  const words = elnDriverWords(seq);
  const vaf = (v) => (num(v.vaf) === null ? -1 : v.vaf);
  const variants = seq.usedVariants
    .map((v, i) => ({ v, i, drives: words.has(String(v.gene || "").toUpperCase()) }))
    .sort((a, b) => (Number(b.drives) - Number(a.drives)) || (vaf(b.v) - vaf(a.v)) || (a.i - b.i));
  const fusions = seq.fusions
    .map((f, i) => ({ f, i }))
    .sort((a, b) => (Number(Boolean(b.f.emergency)) - Number(Boolean(a.f.emergency))) || (a.i - b.i));
  return [...fusions.map(({ f }) => fusionText(f)), ...variants.map(({ v }) => variantText(v))];
}

export function bulkFusionsOf(report) {
  const bf = report && report.bulk_fusion_predictions;
  if (!bf || !bf.available) return null;
  const preds = Array.isArray(bf.predictions) ? bf.predictions : [];
  const called = preds.filter((p) => p && p.call === "present");
  return {
    available: true,
    suspectedApl: Boolean(bf.suspected_apl),
    called,
    predictions: preds,
    geneOverlap: num(bf.gene_overlap),
    experimentalOnScRNA: Boolean(bf.experimental_unvalidated_on_scrna),
    note: bf.note || "",
    reads: isObj(bf.rna_reads) ? bf.rna_reads : null,         // what the patient's RNA reads did to the screen (junction reads), when a BAM was given
  };
}

// The junction reads behind a suspected-APL call: the read evidence of the PML::RARA row when reads join the two genes, else null.
// An RNA read is evidence from sequencing, but it is not a clinical confirmation, so the same-day FISH / RT-PCR is still asked for.
export function aplReadsOf(bf) {
  const apl = bf && Array.isArray(bf.predictions) ? bf.predictions.find((p) => p && p.fusion === "t15_17") : null;
  const ev = apl && isObj(apl.read_evidence) ? apl.read_evidence : null;
  return ev && ev.status === "positive" && ev.sentence ? ev : null;
}

export function consensusOf(report) {
  const c = report && report.consensus;
  if (!c || !c.leading_hypothesis) return null;
  return {
    hypothesis: String(c.leading_hypothesis),
    confidence: c.overall_confidence ? String(c.overall_confidence) : "",
    confirmed: Boolean(c.leading_confirmed_by_genetics),
    rationale: c.rationale ? String(c.rationale) : "",
    emergencyAlert: c.emergency_alert ? String(c.emergency_alert) : null,
  };
}

export function mutationRows(report) {
  const preds = (report && report.mutation_predictions) || [];
  const rows = preds.map((r) => {
    const { gene, variant } = splitCategory(r.mutation);
    const routed = Boolean(r.cohort_adapter && r.cohort_adapter.applied);
    const weak = isWeakCall(r);
    const verdict = verdictOf(r);
    const calibrated = strength(r);
    const supplied = r.supplied_truth === "present";
    return {
      category: r.mutation, gene, variant, call: r.call, present: r.call === "present",
      weak, confidentPresent: r.call === "present" && !weak, readsAlone: ratedByReads(r),
      // what the table says, and whether the row is listed without "Show all": sequenced, or rated possible or better
      // (an unrated row of an old report is listed when the model flagged it)
      verdict,
      notable: supplied || (weak ? r.call === "present" : calibrated === null ? r.call === "present" : calibrated >= POSSIBLE_AT),
      confidence: r.confidence || null,
      calibrated, score: num(r.probability), threshold: num(r.threshold),
      auroc: num(r.external_auroc ?? r.external_gene_auroc ?? r.heldout_auc ?? r.cv_auroc),
      cvAuroc: num(r.cv_auroc),
      externalAuroc: num(r.external_auroc),
      externalGeneAuroc: num(r.external_gene_auroc),
      calibrationScope: r.calibration_scope || null,
      nTrain: r.n_pos_train ?? null,
      basis: r.calibration_basis || null, source: r.source || "", routed,
      supplied, likelihood: likelihoodLabel(r),
      // what the patient's own RNA reads showed for this category (null when no BAM was given or none of its sites was read)
      reads: r.read_evidence && typeof r.read_evidence === "object" ? r.read_evidence : null,
      // the cross-validated AUROC beside the row: expression and reads together for a category the model rates, the reads alone (with its range) for one it cannot
      readsAuroc: ratedByReads(r) ? null : num(r.read_evidence && r.read_evidence.auroc_with_reads),
      readsAloneAuroc: ratedByReads(r) ? readsAloneOf(r.read_evidence) : null,
      expressionProbability: num(r.expression_probability),
    };
  });
  // Listed rows first (rated ones, then the weak models' flags), then the rest with the unrated weak models last; each group by likelihood.
  const tier = (r) => (r.notable ? (r.weak ? 2 : 3) : (r.weak ? 0 : 1));
  const key = (r) => (r.calibrated ?? (r.score ?? 0) * 0.5);
  return rows.sort((a, b) => (tier(b) - tier(a)) || (key(b) - key(a)));
}

export function compositionOf(report) {
  const panel = (report && report.panel) || [];
  const c = panel.find((p) => p.witness === "composition");
  const ev = c && c.evidence;
  if (!ev || ev.status !== "ok") return null;
  return {
    subtype: ev.patient_prediction, probability: num(ev.patient_probability), accuracy: num(ev.cohort_balanced_accuracy),
    states: Object.entries(ev.patient_top_cellstates || {}).map(([state, f]) => ({ state, fraction: f })),
    nCells: ev.n_cells ?? null, classes: ev.trained_classes || [],
  };
}

// Why a single-cell sample has no cell makeup, in the engine's words (a matrix with nothing in it gets "no result", not a
// subtype); null when the report carries no such reason.
export function compositionUnavailableOf(report) {
  const panel = (report && report.panel) || [];
  const c = panel.find((p) => p.witness === "composition");
  const ev = c && c.evidence;
  if (!ev || ev.status === "ok" || !ev.reason) return null;
  return stripPaths(String(ev.reason));
}

export function remission(report) {
  const tr = report && report.treatment_response;
  const list = Array.isArray(tr) ? tr : tr ? [tr] : [];
  const induction =
    (report && report.clinical_supplied && report.clinical_supplied.induction) ||
    (report && report.survival && report.survival.clinical_supplied && report.survival.clinical_supplied.induction) ||
    null;
  const avail = list.filter((x) => x && x.available !== false && num(x.probability) !== null);
  const isNonInt = typeof induction === "string" && /non[_-]?intensive|palliat|hma|ven|ldac/i.test(induction);
  if (isNonInt) {
    const niEntry = list.find((x) => x && /non[_-]?intensive|venetoclax|hma/i.test(String(x.name || "")));
    if (niEntry && niEntry.available !== false && num(niEntry.probability) !== null) {
      const others = avail.filter((x) => x !== niEntry);
      return { available: true, ...niEntry, others };
    }
    // NEVER silently substitute intensive (7+3 chemo) CR when a non-intensive patient's CR model abstains!
    const ni = describeFailure(niEntry && niEntry.reason,
      "Non-intensive CR model abstained (insufficient multi-cohort reliability); refusing to substitute intensive 7+3 chemotherapy CR.");
    return {
      available: false,
      abstained: true,
      name: "non_intensive_cr",
      reason: ni.text,
      reasonDetails: ni.details,
    };
  }
  const preferred = avail.find((x) => /intensive_cr|^intensive$/i.test(String(x.name || ""))) || avail[0];
  if (preferred) {
    const others = avail.filter((x) => x !== preferred);
    const age = num((report && report.clinical_supplied && report.clinical_supplied.age) ?? null);
    const isIntensive = /intensive/i.test(String(preferred.name || ""));
    const flagged = typeof preferred.age_caution === "string" && preferred.age_caution.trim() ? preferred.age_caution.trim() : null;
    let ageCaution = null;
    if (isIntensive && age !== null && age >= 70) {
      ageCaution = !induction
        ? `Patient is ${age} years old and induction intensity was not specified. This estimate applies ONLY to intensive 7+3 chemotherapy (and excludes age from the score); non-intensive / HMA+Venetoclax CR is abstained due to poor multi-cohort reliability.`
        : `Patient is ${age} years old. This estimate applies ONLY to intensive 7+3 chemotherapy and excludes age from the score.`;
    }
    return { ...preferred, available: true, others, age, age_caution: ageCaution || flagged };
  }
  const refused = list.find((x) => x && x.available === false);
  const m2 = refused && /correlates ([\d.]+) .*limit ([\d.]+)/.exec(refused.reason || "");
  if (m2) return { available: false, reason: `This sample's expression profile differs too strongly from the remission model's training distribution (similarity ${m2[1]}; requires ${m2[2]}), so no estimate is given.` };
  const f = describeFailure(refused ? (refused.reason || "the remission model declined this sample") : "",
    "the universal clinical remission model did not run for this sample");
  return { available: false, reason: f.text, reasonDetails: f.details };
}

export function survivalCurve(report) {
  const s = (report && report.survival) || {};
  if (s.available === false || !s.survival_probability) return [];
  const sp = s.survival_probability;
  const pts = [{ years: 0, p: 1 }];
  for (const [k, y] of [["1y", 1], ["2y", 2], ["5y", 5]]) if (num(sp[k]) !== null) pts.push({ years: y, p: sp[k] });
  return pts;
}

export function drugsOf(report) {
  const d = (report && report.drug_response) || {};
  if (!d.available) {
    const f = describeFailure(d.reason, "The drug-response model did not run for this sample.");
    return { available: false, reason: f.text, reasonDetails: f.details };
  }
  const t = d.top_by_tier || {};
  const mechanismAvailable = d.mechanism_available !== undefined ? Boolean(d.mechanism_available)
    : (d.reference_bundle ? d.reference_bundle === "present" : null);
  return { available: true, approved: t.approved_AML || [], other: t.approved_other || [], trial: t.trial || [],
           research: t.research || [], caveat: d.caveat || "", note: d.note || "",
           modelBCalibrated: d.model_b_calibrated ?? null, modelBWarning: d.model_b_warning || null,
           mechanismAvailable, referenceBundle: d.reference_bundle || null };
}

export const SUMMARY_MAX_LINES = 8;

// Keep every pinned line, then fill the remaining room with ordinary lines in their original order.
// When ordinary lines are dropped, one extra line says how many, so nothing disappears silently.
function capSummary(lines, max = SUMMARY_MAX_LINES) {
  const pinned = lines.filter((l) => l.pinned).length;
  const ordinary = lines.length - pinned;
  const slots = Math.max(max, pinned) - pinned;
  if (ordinary <= slots) return lines;
  let room = slots;
  const kept = lines.filter((l) => l.pinned || room-- > 0);
  const dropped = ordinary - slots;
  kept.push({ text: `${dropped} more finding${dropped > 1 ? "s" : ""} not shown here: see the sections below.`, pinned: true, kind: "more" });
  return kept;
}

export const URGENT_CONFIRM_FALLBACK = "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL.";

// The same-day APL confirmation alert, from the consensus or from a low-support PML::RARA fusion read.
export function urgentConfirmOf(report) {
  const seq = sequencingOf(report);
  if (seq && seq.emergencyApl) return null;
  const c = report && report.consensus && report.consensus.urgent_confirm_alert;
  if (c) return String(c);
  return seq && seq.fusions.some((f) => f && f.low_confidence_urgent_confirm) ? URGENT_CONFIRM_FALLBACK : null;
}

// Drug cautions (the skeptic agent's challenges): how many there are and which ones the report kept.
export function drugCautions(x) {
  const items = (Array.isArray(x && x.challenges) ? x.challenges : []).map((c) => stripPaths(c)).filter(Boolean);
  const n = num(x && x.n_challenges);
  return { count: Math.max(n === null ? 0 : n, items.length), items };
}

function ageCautionLine(rem) {
  if (!rem.age_caution) return "";
  return num(rem.age) !== null && rem.age >= 70
    ? ` Caution: patient is ${rem.age} years old; this estimate applies only to intensive 7+3 chemotherapy and does not use age.`
    : ` Caution: ${rem.age_caution}`;
}

// The headline lines of the Summary. Some lines are pinned (urgent alerts, the input check, the healthy-vs-AML check,
// out-of-distribution and contraindication cautions): the length cap never drops them. A failed input check removes every
// line that reads a model's output as if the input were trustworthy.
export const summaryFindings = (report) => summaryLines(report).map((l) => l.text);

// The same lines with their kind: the screens draw the input-check line as a banner, not as a bullet.
export function summaryLines(report) {
  const lines = [];
  const add = (text, pinned = false, kind = "") => { if (text) lines.push({ text: String(text), pinned, kind }); };
  const seq = sequencingOf(report);
  const qc = inputQcOf(report);
  const qcFail = Boolean(qc && qc.status === "fail");
  if (seq && seq.emergencyApl) add(seq.emergencyAlert, true, "urgent");
  add(urgentConfirmOf(report), true, "urgent");
  const bf = bulkFusionsOf(report);
  if (bf && bf.suspectedApl && !(seq && seq.emergencyApl)) {
    const apl = bf.predictions.find((p) => p.fusion === "t15_17");
    const reads = aplReadsOf(bf);
    add(reads
      ? `Suspected PML::RARA (t(15;17) APL) from bulk RNA signature and RNA reads${apl ? ` (${pct(apl.calibrated_probability)})` : ""} — ${reads.sentence}; an RNA read is not a clinical confirmation, so order SAME-DAY FISH / RT-PCR.`
      : `Suspected PML::RARA (t(15;17) APL) from bulk RNA signature${apl ? ` (${pct(apl.calibrated_probability)})` : ""} — order SAME-DAY FISH / RT-PCR (predicted from RNA, not sequenced).`, true, "urgent");
  }
  if (qc && qc.status === "fail") add(`Input check failed: ${qcFailText(qc)}${qc.notes.length ? ` ${qc.notes[0]}` : ""}`, true, "qc");
  else if (qc && qc.status === "warn") add(`Input check warning: ${QC_WARN_TEXT}${qc.notes.length ? ` ${qc.notes[0]}` : ""}`, true, "qc");
  const gate = report && report.control_gate;
  if (gateDidNotRun(report)) {
    add("The healthy-vs-AML check did not run, so this sample was not screened for healthy marrow; confirm the diagnosis before reading the AML results below.", true);
  }
  if (seq && seq.warnings.length) {
    add(`Sequencing input warning: ${seq.warnings[0]}${seq.warnings.length > 1 ? ` (+${seq.warnings.length - 1} more, see Sequencing)` : ""}`);
  }
  const hasSequencedFindings = Boolean(seq && (seq.usedVariants.length || seq.fusions.length));
  const hasTextMutations = Boolean(report && report.ingest && Array.isArray(report.ingest.mutations_supplied) && report.ingest.mutations_supplied.length > 0);
  const forceAml = Boolean(report && report.clinical_supplied && report.clinical_supplied.force_aml);
  const modelsGated = Boolean(report && report.mutation_caller && report.mutation_caller.gated);
  if ((gate && gate.call === "control" && !hasSequencedFindings && !hasTextMutations && !forceAml) || (modelsGated && !forceAml)) {
    add("The healthy-vs-AML check calls this sample healthy marrow; AML-specific mutation, drug, remission, and survival models were suppressed. Verify the specimen before reading further.", true);
    if (gate && gate.chip_warning) add(String(gate.chip_warning), true);
    return capSummary(lines);
  }
  if (gate && gate.call === "control" && forceAml) {
    add("Control gate called this sample healthy marrow, but AML models were run because --force-aml was enabled.", true);
  }
  if (!qcFail && bf && bf.called.length) {
    const nonApl = bf.called.filter((p) => !(p.fusion === "t15_17" && bf.suspectedApl));
    if (nonApl.length) {
      add(`Predicted cytogenetic fusion signature: ${nonApl.map((p) => `${p.label} (${pct(p.calibrated_probability)})`).join(", ")} — confirm by FISH/karyotype.`);
    }
  }
  if (hasSequencedFindings) {
    // Observed in the supplied files, so it is pinned: the length cap never drops it. Every item is named, or counted.
    const found = sequencedFindings(seq);
    const more = found.length - SEQ_LINE_MAX;
    const elnStr = seq.elnHint && seq.elnHint.eln_2022 ? ` · ELN-2022: ${seq.elnHint.eln_2022}` : "";
    add(`Found in the supplied sequencing files: ${found.slice(0, SEQ_LINE_MAX).join(", ")}${more > 0 ? ` (+${more} more, see Sequencing)` : ""}${elnStr}.`, true);
  }
  if (seq && seq.unusedVariants.length) {
    const u = seq.unusedVariants.slice(0, 3).map((v) => `${v.gene} ${v.hgvsp || v.token}${v.vaf != null ? ` (VAF ${pct(v.vaf)})` : ""}, ${UNUSED_LABEL[v.pathogenicity] || "not used"}`);
    add(`Recorded but not used for ELN risk or the healthy-marrow check: ${u.join("; ")}${seq.unusedVariants.length > 3 ? ` (+${seq.unusedVariants.length - 3} more)` : ""}.`, true);
  }
  if (!qcFail) {
    // The same bands the Mutations table uses: likely = 50% or more, possible = 20% to 50%, below that the row is "unlikely".
    const allRows = mutationRows(report);
    const readsUsed = Boolean(report.rna_reads && report.rna_reads.available);          // the patient's RNA reads were counted and folded in
    const rated = allRows.filter((r) => !r.weak && r.calibrated !== null);
    const likely = rated.filter((r) => r.calibrated >= LIKELY_AT);
    const possible = rated.filter((r) => r.calibrated >= POSSIBLE_AT && r.calibrated < LIKELY_AT);
    const flagged = allRows.filter((r) => !r.weak && r.calibrated === null && r.present);   // a report made before calibration
    const weak = allRows.filter((r) => r.present && r.weak);
    if (likely.length) {
      const extra = likely.length - 3;
      add(`Likely mutation${likely.length > 1 ? "s" : ""}: ${likely.slice(0, 3).map((r) => `${r.gene}${r.variant ? " " + r.variant : ""} (${pct(r.calibrated)})`).join(", ")}${extra > 0 ? `, and ${extra} more (see Mutations)` : ""}. Confirm by sequencing before acting.`);
    } else if (possible.length) {
      add(`${possible.length} possible mutation${possible.length > 1 ? "s" : ""} (${pct(POSSIBLE_AT)} to ${pct(LIKELY_AT)} likelihood), none above ${pct(LIKELY_AT)}; treat as leads for sequencing.`);
    } else if (flagged.length) {
      add(`${flagged.length} mutation signal${flagged.length > 1 ? "s" : ""} flagged, none rated above ${pct(LIKELY_AT)} likelihood; treat as leads for sequencing.`);
    } else if (weak.length) {
      add(`Only ${weak.length} weak (low-accuracy) mutation signal${weak.length > 1 ? "s" : ""} flagged; no confident expression-based call.`);
    } else if (rated.length) {
      add(`No mutation reached ${pct(POSSIBLE_AT)} likelihood from ${readsUsed ? "expression and RNA reads" : "expression"}.`);
    } else {
      add(`No mutation was called from ${readsUsed ? "expression and RNA reads" : "expression"}.`);
    }
  }
  const mm = referenceMismatchOf(report);
  if (mm) add(`Out-of-distribution warning: sample expression differs strongly from the ${mm.reference || "reference"} cohort (mean |z| = ${mm.mean_abs_z}, expected ~${mm.expected}); treat call thresholds, survival, remission and drug results as unreliable.`, true);
  const mil = gate && gate.mil_multiplatform && gate.mil_multiplatform.available ? gate.mil_multiplatform : null;
  if (gate && (gate.call === "not_excluded" || gate.call === "diseased") && mil && (mil.call === "indeterminate" || mil.call === "control")) {
    add(`Caution: the healthy-vs-AML check says AML is not excluded, but the multi-platform single-cell check says ${mil.call}; the two checks disagree, so confirm the diagnosis clinically before trusting the results.`, true);
  }
  if (gate && gate.call === "indeterminate") add("The healthy-vs-AML check placed this sample in the indeterminate zone (could be low-blast disease, remission, or healthy marrow); confirm diagnosis clinically.", true);
  if (gate && gate.progenitor_enriched_warning) add("Warning: composition looks like sorted CD34+/progenitor cells rather than unsorted marrow.");
  if (!qcFail) {
    const comp = compositionOf(report);
    if (comp && comp.subtype) add(`Cell makeup most resembles ${comp.subtype} AML (${pct(comp.probability)}; this classifier is right ${pct(comp.accuracy)} of the time on average).`);
    const rem = remission(report);
    if (rem.available) {
      const reg = /non[_-]?intensive/i.test(String(rem.name || "")) ? "non-intensive induction" : "intensive induction";
      add(`Estimated chance of complete remission after ${reg}: ${pct(rem.probability)}.${ageCautionLine(rem)}`);
    }
    const s = (report && report.survival) || {};
    if (s.available && s.risk_group) {
      const two = num(s.survival_probability && s.survival_probability["2y"]);
      const nonIntensive = /non[-_ ]?intensive/i.test(String(s.arm_note || ""))
        || /non[-_ ]?intensive/i.test(String((report && report.clinical_supplied && report.clinical_supplied.induction) || ""));
      add(`Survival risk group: ${s.risk_group}${two !== null ? ` (estimated 2-year survival ${pct(two)})` : ""}.${nonIntensive ? " Caution: for non-intensive treatment this model ranks patients barely better than chance (C-index about 0.51-0.54 in validation); treat it as unreliable." : ""}`, nonIntensive);
      const cs = report && report.cohort_survival;
      const groupRank = { low: 0, intermediate: 1, high: 2 };
      const a = groupRank[String(s.risk_group).toLowerCase()], b = cs && cs.available ? groupRank[String(cs.risk_group).toLowerCase()] : undefined;
      if (a !== undefined && b !== undefined && Math.abs(a - b) >= 2) {
        add(`Caution: the two survival models disagree for this patient (${s.risk_group} vs ${cs.risk_group} risk); neither survival estimate should be relied on.`, true);
      }
    }
    const d = drugsOf(report);
    const isContra = (x) => Boolean(x.contraindications && x.contraindications.length);
    const approved = [...(d.approved || []), ...(d.other || [])];
    const contra = approved.filter(isContra);
    if (d.available && contra.length) {
      add(`Do not use: ${contra.length} approved drug${contra.length > 1 ? "s are" : " is"} contraindicated for the genotype called here; see Treatment, where ${contra.length > 1 ? "they are" : "it is"} listed separately.`, true);
    }
    const safeApproved = (d.approved || []).filter((x) => !isContra(x));
    if (d.available && safeApproved.length) {
      add(`Strongest predicted ex-vivo response among approved AML drugs: ${safeApproved[0].inhibitor}.`);
    }
  }
  return capSummary(lines);
}

// The one-line label under a patient's name in the sidebar. An urgent APL alert always outranks "healthy marrow (gated)".
export function headlineLabel(h) {
  if (!h) return null;
  if (h.emergencyApl) return { text: "APL emergency (PML::RARA)", tone: "bad" };
  if (h.possibleApl) return { text: "possible APL: confirm PML::RARA same day", tone: "warn" };
  if (h.inputQc === "fail") return { text: h.inputQcCause === "coverage" ? "table is missing too many genes" : "input is not bone marrow RNA", tone: "bad" };
  if (h.gated) return { text: "healthy marrow (gated)", tone: "" };
  const plus = (n) => (n > 3 ? ` +${n - 3}` : "");          // the sidebar has room for three names; the rest are counted
  if (h.mutations && h.mutations.length) return { text: `${h.mutations.slice(0, 3).map((c) => splitCategory(c).gene).join(" · ")}${plus(h.mutations.length)}`, tone: "" };
  if (h.sequenced && h.sequenced.length) return { text: `sequenced: ${h.sequenced.slice(0, 3).join(" · ")}${plus(h.sequenced.length)}`, tone: "" };
  return { text: "no mutation calls", tone: "" };
}
