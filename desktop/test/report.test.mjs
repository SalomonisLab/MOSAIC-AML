import { test } from "node:test";
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { mutationRows, summaryFindings, survivalCurve, splitCategory, remission, drugsOf, likelihoodLabel, referenceMismatchOf, consensusOf, sequencingOf, bulkFusionsOf } from "../src/lib/report.js";
import * as R from "../src/lib/report.js";            // Round 8 tests read new helpers through the namespace so a missing one fails that test alone
import { loadUi, html, text } from "./render-helper.mjs";
const store = createRequire(import.meta.url)("../electron/store.js");

const bulk = {
  mutation_predictions: [
    { mutation: "JAK2_V617F", call: "absent", probability: 0.97, calibrated_probability: 0.03, source: "bulk_rna (BeatAML-trained, variant-level)" },
    { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.99, calibrated_probability: 0.93, source: "bulk_rna (BeatAML-trained, variant-level)" },
    { mutation: "NRAS_G13", call: "present", probability: 0.98, calibrated_probability: 0.21, source: "bulk_rna (BeatAML-trained, variant-level)" },
  ],
  survival: { available: true, risk_group: "high", survival_probability: { "1y": 0.5, "2y": 0.3, "5y": 0.1 } },
  drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Venetoclax", prob_sensitive: 0.8 }] } },
};
const sc = { ...bulk, control_gate: { call: "not_excluded", p_diseased: 0.97 },
  panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "Inv16", patient_probability: 0.7, cohort_balanced_accuracy: 0.63, patient_top_cellstates: { "Mono-1": 0.2 } } }] };

test("mutationRows puts calibrated present calls first", () => {
  const r = mutationRows(bulk);
  assert.deepEqual(r.map((x) => x.category), ["NPM1_exon12_frameshift", "NRAS_G13", "JAK2_V617F"]);
  assert.equal(r[0].gene, "NPM1"); assert.equal(r[0].variant, "exon 12 frameshift");
});

test("summaryFindings returns 3 to 5 findings for bulk and single-cell reports", () => {
  for (const rep of [bulk, sc]) {
    const f = summaryFindings(rep);
    assert.ok(f.length >= 3 && f.length <= 5, f.join(" | "));
    assert.match(f[0], /NPM1/);
  }
  assert.ok(summaryFindings(sc).some((s) => /Inv16/.test(s)));
});

test("summaryFindings warns about healthy marrow only on a control call and suppresses AML findings", () => {
  const healthy = /healthy marrow/;
  assert.ok(!summaryFindings(sc).some((s) => healthy.test(s)));
  assert.ok(!summaryFindings({ ...sc, control_gate: { call: "diseased", p_diseased: 0.9 } }).some((s) => healthy.test(s)));
  const ctrlF = summaryFindings({ ...sc, control_gate: { call: "control", p_diseased: 0.1 } });
  assert.equal(ctrlF.length, 1);
  assert.match(ctrlF[0], healthy);
  assert.doesNotMatch(ctrlF[0], /NPM1/);
});

test("summaryFindings survives an empty report", () => {
  const f = summaryFindings({});
  assert.equal(f[0], "No mutation was called from expression.");
});

test("survivalCurve starts at 1 and keeps the reported points", () => {
  assert.deepEqual(survivalCurve(bulk).map((p) => p.years), [0, 1, 2, 5]);
  assert.deepEqual(survivalCurve({ survival: { available: false } }), []);
});

test("splitCategory names FLT3-ITD and plain genes", () => {
  assert.deepEqual(splitCategory("FLT3_ITD"), { gene: "FLT3", variant: "ITD" });
  assert.deepEqual(splitCategory("SRSF2"), { gene: "SRSF2", variant: "" });
});

test("remission and drugs report why they are unavailable", () => {
  assert.equal(remission({}).available, false);
  assert.match(remission({ treatment_response: [{ available: false, reason: "platform guard" }] }).reason, /platform guard/);
  assert.equal(drugsOf({ drug_response: { available: false, reason: "FileNotFoundError: bundle" } }).available, false);
});

test("likelihoodLabel bands", () => {
  assert.equal(likelihoodLabel({ calibrated_probability: 0.95 }).level, "medium");     // no word above "likely" (see likelihoodLabel)
  assert.equal(likelihoodLabel({ calibrated_probability: 0.6 }).level, "medium");
  assert.equal(likelihoodLabel({}).level, "unrated");
});

test("mutationRows and summaryFindings distinguish weak (abstain) calls from confident calls", () => {
  const rep = {
    mutation_predictions: [
      { mutation: "SRSF2_P95", call: "present", probability: 0.99, calibrated_probability: 0.9, confidence: "abstain: weak (CV AUROC 0.58)" },
      { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.92, calibrated_probability: 0.85, confidence: "ok" },
      { mutation: "TP53_LOF", call: "absent", probability: 0.2, confidence: "ok" },
    ],
  };
  const rows = mutationRows(rep);
  assert.equal(rows[0].category, "NPM1_exon12_frameshift");
  assert.equal(rows[0].confidentPresent, true);
  assert.equal(rows[0].weak, false);
  assert.equal(rows[1].category, "SRSF2_P95");
  assert.equal(rows[1].confidentPresent, false);
  assert.equal(rows[1].weak, true);

  const weakOnly = {
    mutation_predictions: [
      { mutation: "SRSF2_P95", call: "present", probability: 0.99, calibrated_probability: 0.9, confidence: "abstain: weak (CV AUROC 0.58)" },
    ],
  };
  const f = summaryFindings(weakOnly);
  assert.match(f[0], /weak/i);
  assert.doesNotMatch(f[0], /Likely mutation/);
});

test("referenceMismatchOf, consensusOf, and drugsOf mechanism flag", () => {
  const rep = {
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.9, confidence: "ok",
        reference_mismatch: { flag: "reference does not describe this specimen", mean_abs_z: 21.25, expected: 0.798, reference: "sc", ratio: 26.6 } },
    ],
    consensus: { leading_hypothesis: "Inv16", overall_confidence: "moderate", leading_confirmed_by_genetics: true },
    drug_response: { available: true, reference_bundle: "missing: mechanism evidence", mechanism_available: false, top_by_tier: { approved_AML: [], trial: [{ inhibitor: "Entospletinib", prob_sensitive: 0.7 }] } },
  };
  assert.equal(referenceMismatchOf(rep).mean_abs_z, 21.25);
  assert.ok(summaryFindings(rep).some((s) => /Out-of-distribution/i.test(s)));
  assert.equal(consensusOf(rep).hypothesis, "Inv16");
  assert.equal(drugsOf(rep).mechanismAvailable, false);
  assert.equal(drugsOf(rep).trial.length, 1);
});

test("sequencingOf surfaces PML::RARA APL emergency and non-intensive CR reads clinical_supplied.induction & never falls back to intensive_cr when abstained", () => {
  const rep = {
    control_gate: { call: "control", p_diseased: 0.1 },
    clinical_supplied: { induction: "non_intensive" },
    sequencing_ingest: {
      vcf: "p.vcf", fusions_file: "f.tsv", emergency_apl: true,
      variants: [{ gene: "FLT3", token: "FLT3_ITD", vaf: 0.35, dp: 200, clonality: "dominant" }],
      fusions: [{ fusion: "PML::RARA", cyto_flag: "t15_17", emergency: true, support_reads: 30 }],
      eln_2022_hint: { eln_2022: "Favorable (APL — Urgent ATRA/ATO)", emergency: true, definite: true, reasons: ["PML::RARA"] },
    },
    survival: { available: true },
    treatment_response: [
      { name: "intensive_cr", available: true, probability: 0.72 },
      { name: "non_intensive_cr", available: true, probability: 0.58 },
    ],
  };
  const seq = sequencingOf(rep);
  assert.equal(seq.emergencyApl, true);
  assert.equal(seq.variants.length, 1);
  assert.equal(seq.fusions.length, 1);
  const findings = summaryFindings(rep);
  assert.match(findings[0], /CLINICAL EMERGENCY/i);
  assert.ok(!findings.some((s) => /healthy marrow/.test(s)));
  const rem = remission(rep);
  assert.equal(rem.name, "non_intensive_cr");
  assert.equal(rem.probability, 0.58);
  assert.equal(rem.others.length, 1);

  // Critical C4 regression test: when non_intensive_cr abstains, NEVER fall back to intensive_cr!
  const repAbstain = {
    clinical_supplied: { induction: "non_intensive" },
    treatment_response: [
      { name: "intensive_cr", available: true, probability: 0.72 },
      { name: "non_intensive_cr", available: false, abstained: true, reason: "Abstained: LOCO 0.543 < 0.60" },
    ],
  };
  const remAb = remission(repAbstain);
  assert.equal(remAb.available, false);
  assert.equal(remAb.abstained, true);
  assert.equal(remAb.name, "non_intensive_cr");
  assert.match(remAb.reason, /0\.543/);

  // Round 4 H6: elderly patient (>=70) with blank induction gets explicit age_caution on intensive_cr
  const repOld = {
    clinical_supplied: { age: 78, induction: null },
    treatment_response: [{ name: "intensive_cr", available: true, probability: 0.68 }],
  };
  const remOld = remission(repOld);
  assert.equal(remOld.available, true);
  assert.match(remOld.age_caution || "", /78 years old.*intensive 7\+3/i);

  // Round 5 H5: CHIP-gated healthy marrow shows gated summary + chip_warning (never "No mutation was called")
  const repChip = {
    control_gate: { call: "control", p_diseased: 0.10, chip_warning: "Supplied variant(s) (DNMT3A) are CHIP-ambiguous" },
    mutation_caller: { gated: true },
    ingest: { mutations_supplied: ["DNMT3A"] },
    mutation_predictions: [],
  };
  const chipFindings = summaryFindings(repChip);
  assert.ok(chipFindings.some((s) => /healthy marrow/i.test(s)));
  assert.ok(chipFindings.some((s) => /CHIP-ambiguous/i.test(s)));
  assert.ok(!chipFindings.some((s) => /No mutation was called/i.test(s)));
});

test("bulkFusionsOf surfaces suspected APL warning and predicted fusion signatures without overriding sequenced truth", () => {
  const rep = {
    bulk_fusion_predictions: {
      available: true,
      suspected_apl: true,
      gene_overlap: 0.99,
      predictions: [
        { fusion: "t15_17", label: "PML::RARA (t(15;17) APL)", call: "present", calibrated_probability: 0.91, urgent_apl_screen: true, confirmatory_test: "PML::RARA FISH / RT-PCR — SAME DAY" },
        { fusion: "inv16", label: "CBFB::MYH11 (inv(16))", call: "absent", calibrated_probability: 0.01, urgent_apl_screen: false, confirmatory_test: "CBFB::MYH11 FISH / RT-PCR" },
      ],
    },
    mutation_predictions: [],
  };
  const bf = bulkFusionsOf(rep);
  assert.equal(bf.available, true);
  assert.equal(bf.suspectedApl, true);
  assert.equal(bf.called.length, 1);
  const findings = summaryFindings(rep);
  assert.match(findings[0], /Suspected PML::RARA/i);
  assert.match(findings[0], /not sequenced/i);
});

test("summaryFindings does not hide AML findings when --force-aml or text --mutations override control gate", () => {
  const forced = {
    control_gate: { call: "control", p_diseased: 0.12 },
    clinical_supplied: { force_aml: true },
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.91, confidence: "ok" },
    ],
    survival: { available: true, risk_group: "intermediate", survival_probability: { "2y": 0.55 } },
  };
  const f1 = summaryFindings(forced);
  assert.ok(f1.some((s) => /--force-aml/i.test(s)));
  assert.ok(f1.some((s) => /NPM1/i.test(s)));
  assert.ok(!f1.some((s) => /suppressed/i.test(s)));

  const textMut = {
    control_gate: { call: "control", p_diseased: 0.12 },
    ingest: { mutations_supplied: ["NPM1"] },
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.91, confidence: "ok" },
    ],
  };
  const f2 = summaryFindings(textMut);
  assert.ok(f2.some((s) => /NPM1/i.test(s)));
  assert.ok(!f2.some((s) => /suppressed/i.test(s)));
});

test("Round 6 C4 & H1: low-conf PML::RARA surfaces even when gated, and contraindicated drugs never headline", () => {
  const hypocellularApl = {
    control_gate: { call: "control", p_diseased: 0.08 },
    mutation_caller: { gated: true },
    sequencing_ingest: {
      emergency_apl: false,
      variants: [],
      fusions: [{ fusion: "PML::RARA", cyto_flag: "t15_17", low_confidence_urgent_confirm: true, support_reads: 1 }],
    },
    consensus: {
      urgent_confirm_alert: "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL.",
    },
  };
  const fApl = summaryFindings(hypocellularApl);
  assert.ok(fApl.some((s) => /URGENT CONFIRMATION.*PML::RARA/i.test(s)));
  assert.ok(fApl.some((s) => /healthy marrow/i.test(s)));

  const contraRep = {
    mutation_predictions: [],
    drug_response: {
      available: true,
      top_by_tier: {
        approved_AML: [
          { inhibitor: "Quizartinib", prob_sensitive: 0.88, contraindications: ["Type-II FLT3i inactive on FLT3-TKD"] },
          { inhibitor: "Gilteritinib", prob_sensitive: 0.75, contraindications: [] },
        ],
      },
    },
  };
  const fDrug = summaryFindings(contraRep);
  assert.ok(fDrug.some((s) => /Gilteritinib/.test(s)));
  assert.ok(!fDrug.some((s) => /Quizartinib/.test(s)));
});

// ---------------------------------------------------------------------------------------------------------------------
// Round 8 (B2-B16 and credits). Fixtures are synthetic reports; every test below fails against the Round 7 code.
// ---------------------------------------------------------------------------------------------------------------------

const v2 = (extra = {}) => ({ schema_version: 2, ...extra });
const NPM1_ROW = { mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.93, confidence: "ok" };
const modelReport = (extra = {}) => v2({
  mutation_predictions: [{ mutation: "FLT3_TKD_D835/I836", call: "present", calibrated_probability: 0.77, confidence: "ok" }],
  survival: { available: true, risk_group: "high", survival_probability: { "1y": 0.4, "2y": 0.2, "5y": 0.05 } },
  treatment_response: [{ name: "intensive_cr", available: true, probability: 0.7 }],
  drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Midostaurin", prob_sensitive: 0.8 }] } },
  ...extra,
});
const noiseQc = { status: "fail", gene_overlap: 0.05, profile_correlation: 0.01, notes: ["only 5% of the genes the models use were found"] };
const render = async (component, props) => { const ui = await loadUi(); return html(ui, ui.createElement(ui[component], props)); };
const outsideDetails = (markup) => markup.replace(/<details[\s\S]*?<\/details>/g, "");

test("B4: a failed input check drops the mutation, survival, remission and drug lines and keeps the check and gate lines", () => {
  const f = R.summaryFindings(modelReport({
    input_qc: noiseQc,
    control_gate: { call: "not_excluded", p_diseased: 0.9995, mil_multiplatform: { available: true, call: "indeterminate", p_diseased: 0.5 } },
  }));
  assert.ok(f.some((s) => /does not look like bone marrow RNA; results below are not reliable/i.test(s)), f.join(" | "));
  assert.ok(!f.some((s) => /FLT3|Likely mutation|mutation signal|No mutation|remission|Survival risk|Midostaurin/i.test(s)), f.join(" | "));
  assert.ok(f.some((s) => /disagree/i.test(s)), "the gate and the multi-platform check disagree, and the Summary says so");
});

test("B4: a warn input check keeps every model line and adds an amber line; ok adds nothing", () => {
  const warn = R.summaryFindings(modelReport({ input_qc: { status: "warn", notes: ["gene overlap is 61%"] } }));
  assert.ok(warn.some((s) => /Input check warning/.test(s)));
  assert.ok(warn.some((s) => /FLT3/.test(s)) && warn.some((s) => /Survival risk/.test(s)) && warn.some((s) => /remission/.test(s)));
  assert.ok(!R.summaryFindings(modelReport({ input_qc: { status: "ok", notes: [] } })).some((s) => /Input check/.test(s)));
});

test("B4: the out-of-distribution flag counts when it sits on the survival layer, not only on a mutation call", () => {
  const rep = modelReport({ survival: { available: true, risk_group: "high", survival_probability: { "2y": 0.2 },
    reference_mismatch: { reference: "beataml", mean_abs_z: 9.1, expected: 0.8 } } });
  assert.ok(R.referenceMismatchOf(rep));
  assert.ok(R.summaryFindings(rep).some((s) => /Out-of-distribution/.test(s)));
});

test("B4: a gate that says AML is not excluded while the multi-platform check says control or indeterminate gets one caution line", () => {
  const agree = R.summaryFindings(modelReport({ control_gate: { call: "not_excluded", mil_multiplatform: { available: true, call: "diseased" } } }));
  assert.ok(!agree.some((s) => /disagree/.test(s)));
  for (const milCall of ["indeterminate", "control"]) {
    const f = R.summaryFindings(modelReport({ control_gate: { call: "not_excluded", mil_multiplatform: { available: true, call: milCall } } }));
    assert.equal(f.filter((s) => /disagree/.test(s)).length, 1);
  }
});

test("B4: the age caution joins the Summary remission line at age 70 or more, with or without an induction type", () => {
  const old = R.summaryFindings(modelReport({ clinical_supplied: { age: 78 } })).find((s) => /complete remission/.test(s));
  assert.match(old, /Caution: patient is 78 years old/);
  const intensive = R.summaryFindings(modelReport({ clinical_supplied: { age: 78, induction: "intensive" } })).find((s) => /complete remission/.test(s));
  assert.match(intensive, /Caution: patient is 78 years old/);
  const young = R.summaryFindings(modelReport({ clinical_supplied: { age: 45 } })).find((s) => /complete remission/.test(s));
  assert.doesNotMatch(young, /Caution/);
  const flagged = R.summaryFindings(modelReport({ treatment_response: [{ name: "intensive_cr", available: true, probability: 0.7, age_caution: "engine says: older patient" }] })).find((s) => /complete remission/.test(s));
  assert.match(flagged, /engine says: older patient/);
});

test("B4: the Summary and the page draw a red banner for a failed input check and an amber one for a warning", async () => {
  const fail = await render("Summary", { report: modelReport({ input_qc: noiseQc }) });
  assert.match(fail, /data-banner="qc-fail"/);
  assert.match(text(fail), /does not look like bone marrow RNA; results below are not reliable/);
  assert.doesNotMatch(text(fail), /FLT3|Survival risk|complete remission|Midostaurin/);
  const warn = await render("Summary", { report: modelReport({ input_qc: { status: "warn", notes: [] } }) });
  assert.match(warn, /data-banner="qc-warn"/);
  assert.match(text(warn), /Survival risk group/);
  assert.doesNotMatch(await render("Summary", { report: modelReport({ input_qc: { status: "ok", notes: [] } }) }), /data-banner="qc/);
  const page = await render("ReportBanners", { report: modelReport({ input_qc: noiseQc }) });
  assert.match(page, /data-banner="qc-fail"/);
});

test("B3: the header lists only what the engine accepted and warns about every token it ignored", async () => {
  const meta = { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z", mutations: "NPM1, FOO1, FLT3-ITD" };
  const report = modelReport({ ingest: { mutations_supplied: ["NPM1", "FLT3_ITD"], unrecognized_mutations: ["FOO1"] } });
  assert.deepEqual(R.headerMutations(meta, report), { checked: true, accepted: ["NPM1", "FLT3_ITD"], ignored: ["FOO1"], entered: "" });
  const line = text(await render("MetaLine", { meta, report, whenLabel: "added", when: meta.created }));
  assert.match(line, /sequenced: NPM1, FLT3_ITD/);
  assert.doesNotMatch(line, /FOO1|FLT3-ITD/);
  const banner = text(await render("ReportBanners", { meta, report }));
  assert.match(banner, /Entered, but not used in the analysis:\s*FOO1 \(not recognized\)/);
  // before there is a report the typed text is shown as typed, never as "sequenced"
  const early = text(await render("MetaLine", { meta, report: null, whenLabel: "added", when: meta.created }));
  assert.match(early, /entered, not yet checked: NPM1, FOO1, FLT3-ITD/);
  assert.doesNotMatch(early, /sequenced:/);
});

test("typed mutations: the banner says WHY each one was not used, in the engine's words, and never calls an understood one 'not recognized'", async () => {
  const meta = { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z" };
  const why = {
    "TP53 P72R": "recorded but not used (known polymorphism): TP53 P72R is a common germline polymorphism",
    "PTPN11 E76K": "gene recognised (PTPN11) but the engine has no model category (anchor) for it: recorded only",
    "foo": "not recognised as an AML gene, a fusion name or a karyotype",
  };
  const report = modelReport({ ingest: { mutations_supplied: ["TP53"], unrecognized_mutations: ["TP53 P72R", "PTPN11 E76K", "foo", "bar"], unrecognized_mutation_reasons: why } });
  assert.deepEqual(R.ignoredMutationReasons(report), why);
  const banner = text(await render("ReportBanners", { meta, report }));
  assert.match(banner, /Entered, but not used in the analysis:/);
  assert.match(banner, /TP53 P72R\s*: recorded but not used \(known polymorphism\)/);
  assert.match(banner, /PTPN11 E76K\s*: gene recognised \(PTPN11\) but the engine has no model category/);
  assert.match(banner, /foo\s*: not recognised as an AML gene/);
  assert.match(banner, /bar \(not recognized\)/, "a token with no reason (an older report) is still listed");
  assert.doesNotMatch(banner, /Not recognized, ignored/);
  // the Summary card and the PDF repeat nothing the page banner already says (showIgnored is off there), and a clean report shows no banner
  assert.doesNotMatch(text(await render("ReportBanners", { meta, report, showIgnored: false })), /Entered, but not used/);
  assert.doesNotMatch(text(await render("ReportBanners", { meta, report: modelReport({ ingest: { mutations_supplied: ["NPM1"], unrecognized_mutations: [] } }) })), /Entered, but not used/);
  for (const bad of [null, [], "x", 5, { a: 1 }, { a: "" }, { a: null }]) {
    assert.deepEqual(R.ignoredMutationReasons({ ingest: { unrecognized_mutation_reasons: bad } }), {}, JSON.stringify(bad));
  }
  assert.deepEqual(R.ignoredMutationReasons(null), {});
});

test("B5: an old or unversioned report gets the re-run banner; a current one does not; the PDF footer carries both versions", async () => {
  assert.deepEqual(R.schemaInfo({}), { version: null, legacy: true });
  assert.deepEqual(R.schemaInfo({ schema_version: 1 }), { version: 1, legacy: true });
  assert.deepEqual(R.schemaInfo({ schema_version: 2 }), { version: 2, legacy: false });
  const meta = { name: "P", kind: "sc", created: "2026-12-01T10:00:00Z" };
  const oldPage = text(await render("ReportBanners", { meta, report: { survival: {} } }));
  assert.match(oldPage, /made by an older version of MOSAIC-AML\. Re-run the patient to get the current analysis/);
  assert.doesNotMatch(text(await render("ReportBanners", { meta, report: v2() })), /older version/);
  const ui = await loadUi();
  const pdf = text(html(ui, ui.createElement(ui.PrintDocument, { meta, report: v2({ survival: {} }), appVersion: "0.2.0" })));
  assert.match(pdf, /MOSAIC-AML desktop v0\.2\.0 · report schema 2/);
  const pdfOld = text(html(ui, ui.createElement(ui.PrintDocument, { meta, report: { survival: {} }, appVersion: "0.2.0" })));
  assert.match(pdfOld, /report version not recorded/);
  assert.match(pdfOld, /made by an older version of MOSAIC-AML/);
});

test("B5: no directory reaches the page or the PDF", async () => {
  const meta = { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z", finished: "2026-12-01T10:05:00Z",
    vcf: "C:\\Users\\Jane Doe\\JD-1234\\calls.vcf", fusions: "/home/jd1234/fus.tsv" };
  const report = v2({
    ingest: { source: "C:\\Users\\Jane Doe\\patients\\JD-1234\\marrow.tsv", input_kind: "bulk_rna", bulk_multi_sample_warning: "picked column 2 of C:\\Users\\Jane Doe\\JD-1234\\marrow.tsv" },
    sequencing_ingest: { vcf: "D:\\jd1234\\calls.vcf", fusions_file: "/data/jd1234/fus.tsv", variants: [], fusions: [], warnings: ["used sample TUMOR in /data/jd1234/calls.vcf"] },
  });
  assert.equal(R.baseName("C:\\a\\b\\c.tsv"), "c.tsv");
  assert.equal(R.baseName("/a/b/c.tsv"), "c.tsv");
  const ui = await loadUi();
  const pdf = html(ui, ui.createElement(ui.PrintDocument, { meta, report, appVersion: "0.2.0" }));
  assert.match(text(pdf), /marrow\.tsv/);
  for (const leak of ["Jane Doe", "JD-1234", "jd1234", "patients\\", "C:\\", "D:\\", "/home/", "/data/"]) assert.ok(!pdf.includes(leak), `leaked ${leak}`);
});

test("B5: sequencing warnings (VCF sample choice and similar) are shown", async () => {
  const rep = v2({ sequencing_ingest: { vcf: "x.vcf", variants: [], fusions: [], warnings: ["No sample named tumor; used column 2 (TUMOR)."] } });
  assert.deepEqual(sequencingOf(rep).warnings, ["No sample named tumor; used column 2 (TUMOR)."]);
  assert.match(text(await render("Sequencing", { report: rep })), /used column 2 \(TUMOR\)/);
  assert.ok(R.summaryFindings(rep).some((s) => /Sequencing input warning: No sample named tumor/.test(s)));
});

test("B6: the gate card shows the external validation, labels the internal AUROC as internal, and omits absent figures", async () => {
  const gate = { call: "not_excluded", p_diseased: 0.9, cv_auc: 0.99, external_gse114868_auroc: 0.933,
    external_gse114868_healthy_specificity: 0.55, external_gse114868_false_aml_rate: 0.2 };
  const card = text(await render("Evidence", { report: v2({ control_gate: gate }) }));
  assert.match(card, /External check \(GSE114868: the model was not fit on this set, but its settings were chosen while looking at it, so read these figures as optimistic\): AUROC 0\.93; healthy specificity 55%; 20% of the healthy samples were called AML/);
  assert.doesNotMatch(card, /not used for training|unseen healthy/, "the card must not claim a clean hold-out: the gate's settings were tuned on this set");
  assert.match(card, /can be wrong on sorted CD34\+ cells/);
  assert.match(card, /Internal cross-validation AUROC 0\.99 \(internal only\)/);
  assert.doesNotMatch(card, /score 90%, AUROC 0\.99/);
  // the nested form the validation file uses
  const nested = R.gateExternalOf({ external_gse114868: { auroc: 0.933, "healthy_spec_at_0.35": 0.55, "healthy_false_aml_ge_0.65": 0.2, n_healthy: 20 } });
  assert.deepEqual([nested.auroc, nested.healthySpecificity, nested.falseAmlRate, nested.nHealthy], [0.933, 0.55, 0.2, 20]);
  // nothing external in the report: no invented numbers, and the internal figure is still labelled
  const bare = text(await render("Evidence", { report: v2({ control_gate: { call: "not_excluded", p_diseased: 0.9, cv_auc: 0.99 } }) }));
  assert.match(bare, /no external validation figure/);
  assert.doesNotMatch(bare, /healthy specificity|called AML/);
  assert.match(bare, /\(internal only\)/);
});

test("v0.2.11: the check card says what the healthy-vs-AML check did on RNA-seq bone marrow, in counts, and says nothing when the report has none", async () => {
  const rn = { n_healthy: 83, healthy_control: 0, healthy_indeterminate: 5, healthy_not_excluded: 78, n_aml: 329, aml_not_excluded: 325, healthy_cohorts: ["a", "b"] };
  assert.deepEqual(R.gateExternalOf({ external_rnaseq: rn }).rnaseq, { nHealthy: 83, healthyControl: 0, healthyIndeterminate: 5, healthyNotExcluded: 78, nAml: 329, amlNotExcluded: 325, nCohorts: 2 });
  const gate = { call: "not_excluded", p_diseased: 0.9, cv_auc: 0.99, external_gse114868_auroc: 0.933, external_gse114868_healthy_specificity: 0.55, external_gse114868_false_aml_rate: 0.2, external_rnaseq: rn };
  const card = text(await render("Evidence", { report: v2({ control_gate: gate }) }));
  assert.match(card, /On RNA-seq bone marrow \(2 public cohorts of healthy marrow, never used to fit or tune it\): of 83 healthy marrows 0 were called healthy \(5 indeterminate, 78 AML not excluded\); of 329 AML samples 325 were AML not excluded\. So for RNA-seq, "AML not excluded" does not show that a marrow is leukaemic\./);
  assert.match(card, /External check \(GSE114868/, "the microarray figures stay beside it");
  // a report without the figures (an older one, or the file missing): no RNA-seq sentence and no invented numbers
  for (const odd of [undefined, null, {}, { n_healthy: "x", healthy_control: 0 }, { n_healthy: 83 }]) {
    assert.equal(R.gateExternalOf({ external_rnaseq: odd }).rnaseq, null, JSON.stringify(odd));
  }
  assert.doesNotMatch(text(await render("Evidence", { report: v2({ control_gate: { call: "not_excluded", p_diseased: 0.9, cv_auc: 0.99 } }) })), /RNA-seq bone marrow/);
  // counts that are missing are left out of the sentence, not printed as 0
  const part = text(await render("Evidence", { report: v2({ control_gate: { ...gate, external_rnaseq: { n_healthy: 83, healthy_control: 0 } } }) }));
  assert.match(part, /of 83 healthy marrows 0 were called healthy\. So for RNA-seq/);
  assert.doesNotMatch(part, /indeterminate, |of undefined|NaN|null/);
});

test("v0.2.11: the survival line quotes AMLCG beside TCGA-LAML, with what age + ELN alone scored, and only when the report carries it", async () => {
  const mk = (ext) => modelReport({ survival: { available: true, risk_group: "high", survival_probability: { "1y": 0.4, "2y": 0.2, "5y": 0.05 }, arm_note: "arm", model_accuracy: { c_index_holdout: 0.7, c_index_cv: 0.68, n_train: 400, external_validation: ext } } });
  const page = text(await render("Survival", { report: mk({ c_index: 0.73, n: 150, amlcg: { cohort: "AMLCG", n: 246, deaths: 149, c_index: 0.662, age_eln_c_index: 0.66 } }) }));
  assert.match(page, /external TCGA-LAML C-index 0\.730 \(n=150\); AMLCG \(n=246, 149 deaths\) C-index 0\.662, age \+ ELN alone 0\.660\./);
  const none = text(await render("Survival", { report: mk({ c_index: 0.73, n: 150 }) }));
  assert.match(none, /external TCGA-LAML C-index 0\.730 \(n=150\)\./);
  assert.doesNotMatch(none, /AMLCG/);
  const bad = text(await render("Survival", { report: mk({ c_index: 0.73, n: 150, amlcg: { n: 246, deaths: 149, c_index: "x" } }) }));
  assert.doesNotMatch(bad, /AMLCG/);
});

test("B13: a gate that did not run is said in the Summary, and layer failures are one sentence with the raw text folded away", async () => {
  const trace = "Traceback (most recent call last):\n  File \"C:\\Users\\me\\mosaic\\gate.py\", line 12, in score\nValueError: shapes (3,) and (4,) not aligned";
  const rep = modelReport({ control_gate: { available: false, reason: trace }, drug_response: { available: false, reason: "KeyError: 'bundle'" },
    survival: { available: false, reason: "FileNotFoundError: C:\\models\\survival.pkl" } });
  assert.ok(R.summaryFindings(rep).some((s) => /healthy-vs-AML check did not run/.test(s)));
  const drugs = R.drugsOf(rep);
  assert.equal(drugs.available, false);
  assert.doesNotMatch(drugs.reason, /KeyError|Traceback/);
  assert.match(drugs.reasonDetails, /KeyError/);
  const ev = await render("Evidence", { report: rep });
  assert.doesNotMatch(outsideDetails(ev), /Traceback|ValueError/);
  assert.match(ev, /<details[^>]*>[\s\S]*ValueError[\s\S]*<\/details>/);
  assert.doesNotMatch(ev, /C:\\Users|Users\\me/);
  const surv = await render("Survival", { report: rep });
  assert.doesNotMatch(outsideDetails(surv), /FileNotFoundError|survival\.pkl/);
  assert.match(surv, /FileNotFoundError: survival\.pkl/);
  const treat = await render("Treatment", { report: rep });
  assert.doesNotMatch(outsideDetails(treat), /KeyError/);
  // text that is not an exception stays as written
  assert.match(R.remission({ treatment_response: [{ available: false, reason: "platform guard" }] }).reason, /platform guard/);
});

test("B14: drug cautions sit under the drug, collapsed with a count on screen and expanded in the PDF; test reasons are shown", async () => {
  const rep = v2({
    drug_response: { available: true, top_by_tier: { approved_AML: [
      { inhibitor: "Venetoclax", utility: 0.8, prob_sensitive: 0.95, n_challenges: 22, challenges: ["out_of_distribution: extrapolation beyond the training range", "second caution"] },
      { inhibitor: "Midostaurin", utility: 0.2, prob_sensitive: 0.17, n_challenges: 1 },
    ] } },
    tests_panel: [{ test: "FLT3 TKD sequencing", why: "type-II inhibitors are not active", driver: "FLT3_TKD", priority: "confirm", reason: "weak prediction (held-out AUROC 0.72): test before considering gilteritinib" }],
  });
  assert.deepEqual(R.drugCautions(rep.drug_response.top_by_tier.approved_AML[0]), { count: 22, items: ["out_of_distribution: extrapolation beyond the training range", "second caution"] });
  const screen = await render("Treatment", { report: rep });
  assert.match(text(screen), /22 cautions/);
  assert.match(screen, /aria-expanded="false"/);
  assert.doesNotMatch(screen, /extrapolation beyond the training range/);
  const pdf = text(await render("Treatment", { report: rep, printMode: true }));
  assert.match(pdf, /extrapolation beyond the training range/);
  assert.match(pdf, /Showing 2 of 22/);
  assert.match(pdf, /did not store the text\. Run the patient again to read it/);          // Midostaurin: counted, text not kept by an older engine
  assert.match(text(await render("Summary", { report: rep })), /Reason: weak prediction \(held-out AUROC 0\.72\): test before considering gilteritinib/);
});

test("B15: re-running as confirmed AML asks first and says it overrides the healthy-marrow check", () => {
  let shown = "";
  assert.equal(R.confirmForceAml((m) => { shown = m; return false; }), false);
  assert.match(shown, /overrides the healthy-marrow check/);
  assert.match(shown, /replaced/);
  assert.equal(R.confirmForceAml(() => true), true);
});

test("B16: the cap is 8, pinned lines are never dropped, and sequenced variants read as VAF", () => {
  const seqRep = modelReport({
    mutation_predictions: [NPM1_ROW],
    sequencing_ingest: { emergency_apl: true, variants: [{ gene: "FLT3", token: "FLT3_ITD", vaf: 0.3 }], fusions: [{ fusion: "PML::RARA", emergency: true }] },
    control_gate: { call: "indeterminate", p_diseased: 0.5, progenitor_enriched_warning: true },
    panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "Inv16", patient_probability: 0.7, cohort_balanced_accuracy: 0.63, patient_top_cellstates: {} } }],
  });
  const f = R.summaryFindings(seqRep);
  assert.match(f[0], /CLINICAL EMERGENCY/);
  assert.ok(f.some((s) => /indeterminate zone/.test(s)) && f.some((s) => /complete remission/.test(s)) && f.some((s) => /Survival risk group/.test(s)), f.join(" | "));
  assert.ok(f.some((s) => /FLT3_ITD \(VAF 30%\)/.test(s)));
  assert.ok(!f.some((s) => /\(30%\)/.test(s)));
  assert.equal(f.length, 9, f.join(" | "));                       // 8 findings, and one line that says how many were left out
  assert.match(f[8], /^1 more finding not shown here/);

  const crowded = modelReport({
    mutation_predictions: [NPM1_ROW, { ...NPM1_ROW, mutation: "FLT3_TKD_D835/I836", reference_mismatch: { reference: "beataml", mean_abs_z: 9, expected: 0.8 } }],
    input_qc: { status: "warn", notes: [] },
    sequencing_ingest: { emergency_apl: true, variants: [{ gene: "FLT3", token: "FLT3_ITD", vaf: 0.3 }], fusions: [] },
    control_gate: { call: "indeterminate", p_diseased: 0.5, progenitor_enriched_warning: true },
    drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Quizartinib", prob_sensitive: 0.8, contraindications: ["inactive on TKD"] }, { inhibitor: "Midostaurin", prob_sensitive: 0.5 }] } },
    panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "Inv16", patient_probability: 0.7, cohort_balanced_accuracy: 0.63, patient_top_cellstates: {} } }],
  });
  const g = R.summaryFindings(crowded);
  for (const pinned of [/CLINICAL EMERGENCY/, /Input check warning/, /Out-of-distribution/, /indeterminate zone/, /Do not use: 1 approved drug is contraindicated/]) {
    assert.ok(g.some((s) => pinned.test(s)), `${pinned} was dropped: ${g.join(" | ")}`);
  }
  assert.equal(g.length, 9, g.join(" | "));
  assert.match(g[8], /more finding.* not shown here/, "dropped lines are announced, never silent");
  assert.ok(!g.some((s) => /Quizartinib/.test(s)), "the contraindicated drug is counted, never headlined");
});

test("B16: a healthy-marrow report keeps every gate line however many urgent lines come first", () => {
  const rep = v2({ control_gate: { call: "control", p_diseased: 0.05, chip_warning: "CHIP-ambiguous variant" }, mutation_caller: { gated: true },
    consensus: { urgent_confirm_alert: "URGENT CONFIRMATION: low-support PML::RARA" }, input_qc: { status: "warn", notes: [] } });
  const f = R.summaryFindings(rep);
  assert.equal(f.length, 4);
  assert.match(f[0], /URGENT CONFIRMATION/);
});

test("B2: the sidebar label puts a possible-APL alert before 'healthy marrow (gated)'", async () => {
  const rep = v2({ control_gate: { call: "control", p_diseased: 0.08 }, mutation_caller: { gated: true },
    consensus: { urgent_confirm_alert: "URGENT CONFIRMATION: low-support PML::RARA read" } });
  const headline = store.summaryFromReport(rep);
  assert.equal(headline.gated, true);
  assert.equal(R.headlineLabel(headline).text, "possible APL: confirm PML::RARA same day");
  assert.equal(R.headlineLabel(headline).tone, "warn");
  const ui = await loadUi();
  const list = text(html(ui, ui.createElement(ui.PatientList, { patients: [{ id: "p-1", name: "P", kind: "sc", state: "done", pct: 100, headline }], live: {}, selected: null })));
  assert.match(list, /possible APL: confirm PML::RARA same day/);
  assert.doesNotMatch(list, /healthy marrow/);
  const calm = R.headlineLabel(store.summaryFromReport(v2({ mutation_caller: { gated: true } })));
  assert.equal(calm.text, "healthy marrow (gated)");
  assert.equal(R.headlineLabel({ emergencyApl: true, possibleApl: true, gated: true }).text, "APL emergency (PML::RARA)");
  assert.match(R.headlineLabel({ inputQc: "fail", gated: true }).text, /not bone marrow RNA/);
});

test("L10: the sidebar label for a table that fails only on gene coverage does not blame the sample", () => {
  const cov = R.headlineLabel(store.summaryFromReport(v2({ input_qc: { status: "fail", fail_cause: "coverage", notes: [] } })));
  assert.equal(cov.text, "table is missing too many genes");
  assert.equal(cov.tone, "bad");
  // every other cause, and a report saved without the field, keeps the original wording
  for (const cause of ["profile", "degenerate", "unmatched", "both", undefined]) {
    const other = R.headlineLabel(store.summaryFromReport(v2({ input_qc: { status: "fail", fail_cause: cause, notes: [] } })));
    assert.match(other.text, /not bone marrow RNA/, `cause ${cause}`);
  }
  // the label itself keys on the one cause only
  assert.match(R.headlineLabel({ inputQc: "fail", inputQcCause: "profile" }).text, /not bone marrow RNA/);
  assert.match(R.headlineLabel({ inputQc: "fail", inputQcCause: "" }).text, /not bone marrow RNA/);
  // an APL alert still outranks it
  assert.equal(R.headlineLabel({ emergencyApl: true, inputQc: "fail", inputQcCause: "coverage" }).text, "APL emergency (PML::RARA)");
});

test("credits: the About view and the PDF footer name the three data sources and the standing disclaimer, claim no licence and no 'public' status", async () => {
  const about = text(await render("AboutView", {}));
  for (const need of ["BeatAML 2.0", "Bottomly et al., Cancer Cell 2022", "biodev.github.io/BeatAML2", "TCGA-LAML", "TCGA Research Network, NEJM 2013",
    "GDC / cBioPortal", "AML single-cell cohort", "figshare item 32266596",
    "Terms of use are those of the original data providers",
    "not a medical device or medical advice; the analysis runs on this computer"]) {
    assert.ok(about.includes(need), `About is missing: ${need}`);
  }
  // Part of the BeatAML 2.0 data is controlled-access patient data, and nobody has confirmed the licence of the single-cell item,
  // so the app must not describe either as public or as under a named licence.
  assert.doesNotMatch(about, /CC BY|public data|licen[sc]e/i);
  const ui = await loadUi();
  const pdf = text(html(ui, ui.createElement(ui.PrintDocument, { meta: { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z" }, report: v2({ survival: {} }), appVersion: "0.2.0" })));
  assert.match(pdf, /Data: BeatAML 2\.0 \(Bottomly et al\., Cancer Cell 2022\), TCGA-LAML \(TCGA Research Network, NEJM 2013\), AML single-cell cohort \(figshare item 32266596\)\. Terms of use are those of the original data providers\./);
  assert.doesNotMatch(pdf, /CC BY/);
  assert.match(pdf, /not a medical device or medical advice/);
});

test("credits: exactly the three sources the project has named, and no invented citation", async () => {
  const { CREDITS, CREDITS_FOOTER } = await import("../src/lib/credits.js");
  assert.deepEqual(CREDITS.map((c) => [c.name, c.citation]), [
    ["BeatAML 2.0", "Bottomly et al., Cancer Cell 2022"],
    ["TCGA-LAML", "TCGA Research Network, NEJM 2013"],
    ["AML single-cell cohort", "figshare item 32266596"],
  ]);
  assert.equal(CREDITS.length, 3);
  assert.equal((CREDITS_FOOTER.match(/\(/g) || []).length, 3, "the footer names each source once, in brackets");
});

test("the sidebar shows the MOSAIC-AML logo (the app icon's 3 x 3 mosaic), not a lettered placeholder", async () => {
  const ui = await loadUi();
  const side = html(ui, ui.createElement(ui.App));
  const brand = side.slice(side.indexOf('class="brand"'), side.indexOf("runs on this computer"));
  assert.match(brand, /<svg class="logo" data-logo="true" viewBox="0 0 512 512"/, "the brand row draws the logo");
  assert.doesNotMatch(brand, /class="logo"[^>]*>\s*M\s*</, "the old lettered 'M' placeholder is gone");
  assert.match(brand, /MOSAIC-AML/);
  const logo = html(ui, ui.createElement(ui.Logo, { size: 34 }));
  assert.equal((logo.match(/<rect/g) || []).length, 10, "a rounded square and nine tiles");
  assert.equal((logo.match(/fill-opacity="0\.98"/g) || []).length, 4, "four solid tiles");
  assert.equal((logo.match(/fill-opacity="0\.36"/g) || []).length, 5, "five faded tiles");
  assert.match(logo, /stop-color="#257de0"/);
  assert.match(logo, /stop-color="#6a4ce2"/);
  assert.match(logo, /aria-hidden="true"/, "decorative next to the name unless given a title");
  const named = html(ui, ui.createElement(ui.Logo, { title: "MOSAIC-AML" }));
  assert.match(named, /role="img"/);
  assert.match(named, /aria-label="MOSAIC-AML"/);
  assert.doesNotMatch(named, /aria-hidden/);
});

test("PDF: the print page says when it is ready or when the report is missing or corrupt, never a silent blank page", async () => {
  const ui = await loadUi();
  const fake = (meta, report) => ({ getMeta: async () => meta, getReport: async () => report, appInfo: async () => ({ version: "0.2.0" }) });
  const ok = await ui.loadPrintData(fake({ name: "P" }, v2({ survival: {} })), "p-1");
  assert.equal(ok.phase, "ok");
  assert.equal(ok.appVersion, "0.2.0");
  for (const bad of [null, undefined, {}, [], "garbage", 42]) assert.equal((await ui.loadPrintData(fake({ name: "P" }, bad), "p-1")).phase, "error", String(bad));
  assert.equal((await ui.loadPrintData(fake(null, v2({ survival: {} })), "p-1")).phase, "error");
  assert.equal((await ui.loadPrintData({ getMeta: async () => { throw new Error("ipc"); }, getReport: async () => ({}), appInfo: async () => null }, "p-1")).phase, "error");
  const doc = { documentElement: { dataset: {} } };
  ui.setPrintReady(doc, "1");
  assert.equal(doc.documentElement.dataset.printReady, "1");
  ui.setPrintReady(doc, "error");
  assert.equal(doc.documentElement.dataset.printReady, "error");
});

// ---- Round 9 ---------------------------------------------------------------------------------------------------------

test("Round 9: a benign polymorphism or a variant of uncertain significance is never listed as a confirmed finding", () => {
  const rep = modelReport({
    mutation_predictions: [NPM1_ROW],
    sequencing_ingest: {
      variants: [
        { gene: "NPM1", token: "NPM1_exon12_frameshift", pathogenicity: "pathogenic_like", vaf: 0.34, hgvsp: "p.W288Cfs*12" },
        { gene: "TP53", token: "TP53_other", pathogenicity: "benign_polymorphism", vaf: 0.5, hgvsp: "p.P72R" },
        { gene: "ASXL1", token: "ASXL1_other", pathogenicity: "vus", vaf: 0.2, hgvsp: "p.A100T" },
      ],
      fusions: [],
    },
  });
  const seq = sequencingOf(rep);
  assert.equal(seq.variants.length, 3);                       // the table still lists all three
  assert.deepEqual(seq.usedVariants.map((v) => v.gene), ["NPM1"]);
  assert.deepEqual(seq.unusedVariants.map((v) => v.gene), ["TP53", "ASXL1"]);
  const f = summaryFindings(rep);
  const confirmed = f.find((s) => /^Found in the supplied sequencing files/.test(s));
  assert.ok(confirmed && /NPM1_exon12_frameshift/.test(confirmed) && !/TP53|ASXL1/.test(confirmed), confirmed);
  const unused = f.find((s) => /^Recorded but not used/.test(s));
  assert.ok(unused && /TP53 p\.P72R \(VAF 50%\), benign polymorphism/.test(unused) && /ASXL1 p\.A100T.*uncertain significance/.test(unused), unused);
  // a report from before the classification existed (no pathogenicity field) lists every variant as before
  const old = sequencingOf(modelReport({ sequencing_ingest: { variants: [{ gene: "TP53", token: "TP53", vaf: 0.5 }], fusions: [] } }));
  assert.equal(old.usedVariants.length, 1);
  assert.equal(old.unusedVariants.length, 0);
});

test("Round 9: the version line names the build that made the report, and the viewing build only when it differs", () => {
  assert.equal(R.versionLine({ schema_version: 2, app_version: "0.2.0" }, "0.2.0"), "Made by MOSAIC-AML desktop v0.2.0 · report schema 2");
  assert.equal(R.versionLine({ schema_version: 2, app_version: "v0.2.0" }, "0.3.1"), "Made by MOSAIC-AML desktop v0.2.0 · report schema 2 · shown by v0.3.1");
  assert.match(R.versionLine({ schema_version: 2 }, "0.3.1"), /Shown by MOSAIC-AML desktop v0\.3\.1 · report schema 2 · version that made it not recorded/);
  assert.match(R.versionLine({}, ""), /report version not recorded/);
});

test("Round 9: left-out summary lines are announced with a count, never dropped silently", () => {
  const many = modelReport({
    mutation_predictions: [NPM1_ROW],
    input_qc: { status: "warn", notes: [] },
    sequencing_ingest: { variants: [{ gene: "FLT3", token: "FLT3_ITD", vaf: 0.3 }], fusions: [] },
    control_gate: { call: "indeterminate", p_diseased: 0.5, progenitor_enriched_warning: true },
    panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "Inv16", patient_probability: 0.7, cohort_balanced_accuracy: 0.63, patient_top_cellstates: {} } }],
    drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Midostaurin", prob_sensitive: 0.5 }] } },
  });
  const lines = R.summaryLines(many);
  const more = lines.filter((l) => l.kind === "more");
  const content = lines.filter((l) => l.kind !== "more");
  if (more.length) {
    assert.equal(more.length, 1);
    assert.match(more[0].text, /^\d+ more findings? not shown here/);
    assert.equal(lines[lines.length - 1], more[0]);
  } else {
    assert.ok(content.length <= R.SUMMARY_MAX_LINES);
  }
});

test("Round 9: the survival line carries a caution for non-intensive treatment, and a pinned line when the two survival models disagree", () => {
  const base = { available: true, risk_group: "high", survival_probability: { "2y": 0.13 } };
  const ni = modelReport({ survival: { ...base, arm_note: "dedicated non_intensive stratum declined by quality gate (verified non-intensive OS C-index is 0.506)" } });
  const line = summaryFindings(ni).find((s) => /^Survival risk group/.test(s));
  assert.ok(line && /non-intensive treatment this model ranks patients barely better than chance/.test(line), line);
  const plain = summaryFindings(modelReport({ survival: base })).find((s) => /^Survival risk group/.test(s));
  assert.ok(plain && !/non-intensive/.test(plain), plain);
  const typed = summaryFindings(modelReport({ survival: base, clinical_supplied: { induction: "non_intensive" } })).find((s) => /^Survival risk group/.test(s));
  assert.match(typed, /non-intensive treatment/);

  const disagree = summaryFindings(modelReport({ survival: base, cohort_survival: { available: true, risk_group: "low" } }));
  assert.ok(disagree.some((s) => /the two survival models disagree.*high vs low/.test(s)), disagree.join(" | "));
  const agree = summaryFindings(modelReport({ survival: base, cohort_survival: { available: true, risk_group: "intermediate" } }));
  assert.ok(!agree.some((s) => /two survival models disagree/.test(s)));
});

// ---- Round 10: nothing in the Summary is dropped silently; a failed input check gates the model sections ---------------

const variant = (gene, extra = {}) => ({ gene, token: gene, pathogenicity: "pathogenic_like", ...extra });
const FOUND = /^Found in the supplied sequencing files/;

test("Round 10 H1: the Summary names every sequenced finding or counts the ones it leaves out, and lists the ELN-driving ones first", () => {
  // The engine writes variants in file order. The two that set the ELN category (TP53 and the MDS-related genes) come LAST in this file,
  // so a cut after the first four entries used to hide the very variants the ELN call rests on.
  const variants = [
    variant("DNMT3A", { token: "DNMT3A_R882", vaf: 0.40 }), variant("TET2", { vaf: 0.38 }), variant("IDH2", { token: "IDH2_R140", vaf: 0.30 }),
    variant("WT1", { vaf: 0.25 }), variant("SRSF2", { token: "SRSF2_P95", vaf: 0.28 }), variant("STAG2", { vaf: 0.22 }),
    variant("BCOR", { vaf: 0.20 }), variant("EZH2", { vaf: 0.18 }),
    variant("TP53", { vaf: 0.35, hgvsp: "p.R175H" }), variant("NPM1", { token: "NPM1_exon12_frameshift", vaf: 0.34 }),
  ];
  const rep = modelReport({ sequencing_ingest: { variants, fusions: [], eln_2022_hint: { eln_2022: "Adverse", definite: true, emergency: false,
    reasons: ["TP53 mutation (ELN-2022 Adverse, VAF >= 10% or VAF unannotated)", "Myelodysplasia-related gene mutation(s): BCOR, EZH2, SRSF2, STAG2"] } } });
  const line = summaryFindings(rep).find((s) => FOUND.test(s));
  assert.ok(line, "the sequencing line exists");
  assert.match(line, /TP53 p\.R175H \(VAF 35%\)/, line);
  assert.match(line, /ELN-2022: Adverse\.$/, line);
  for (const driver of ["SRSF2_P95", "STAG2", "BCOR", "EZH2"]) assert.ok(line.includes(driver), `${driver} drives the ELN call and must be named: ${line}`);
  // drivers first (highest VAF first), then the rest by VAF; eight are named, the other two are counted
  assert.ok(line.indexOf("TP53 p.R175H") < line.indexOf("SRSF2_P95") && line.indexOf("SRSF2_P95") < line.indexOf("DNMT3A_R882"), line);
  assert.match(line, /\(\+2 more, see Sequencing\)/, line);
  const named = line.split(" (+")[0].replace(FOUND, "").split(/, (?![^(]*\))/).length;
  assert.equal(named + 2, variants.length, `named ${named} + 2 counted must equal ${variants.length}: ${line}`);
  // and the line is pinned: the cap on the Summary never drops observed genetics
  assert.equal(R.summaryLines(rep).find((l) => FOUND.test(l.text)).pinned, true);
  // few enough to name: no count is added
  const few = summaryFindings(modelReport({ sequencing_ingest: { variants: variants.slice(0, 3), fusions: [] } })).find((s) => FOUND.test(s));
  assert.doesNotMatch(few, /more, see Sequencing/);
});

test("Round 10 L1: a variant the engine could not judge is labelled as such; no sequenced finding is called 'confirmed'", () => {
  const rep = modelReport({ sequencing_ingest: {
    variants: [variant("RUNX1", { vaf: 0.2, pathogenicity: "unannotated" }), variant("GATA2", { vaf: 0.3, pathogenicity: "not_assessed", hgvsp: "p.T354M", token: "GATA2" })],
    fusions: [{ fusion: "PML::RARA", cyto_flag: "t15_17", low_confidence_urgent_confirm: true }] } });
  const f = summaryFindings(rep);
  const line = f.find((s) => FOUND.test(s));
  assert.match(line, /RUNX1 \(VAF 20%, no protein change given\)/, line);
  assert.match(line, /GATA2 p\.T354M \(VAF 30%, pathogenicity not assessed\)/, line);
  assert.match(line, /PML::RARA \(low support, confirm\)/, line);
  assert.ok(!f.some((s) => /confirmed sequencing/i.test(s)), f.join(" | "));
});

test("Round 10: a malformed variant or fusion entry is skipped; the rest of the section still draws", async () => {
  const rep = modelReport({ sequencing_ingest: { variants: [null, "TP53", 7, variant("NPM1", { token: "NPM1_exon12_frameshift", vaf: 0.3 })], fusions: [null, "x"] } });
  const seq = sequencingOf(rep);
  assert.equal(seq.variants.length, 1);
  assert.equal(seq.fusions.length, 0);
  assert.match(summaryFindings(rep).find((s) => FOUND.test(s)), /NPM1_exon12_frameshift \(VAF 30%\)/);
  assert.match(text(await render("Sequencing", { report: rep })), /NPM1/);
});

test("Round 10: the 'likely mutations' line says how many more there are, and the sidebar label counts the names it has no room for", () => {
  const row = (m, p) => ({ mutation: m, call: "present", calibrated_probability: p, confidence: "ok" });
  const rep = modelReport({ mutation_predictions: [row("NPM1_exon12_frameshift", 0.95), row("FLT3_ITD", 0.9), row("DNMT3A_R882", 0.8), row("IDH2_R140", 0.7), row("TET2_LOF", 0.6)] });
  const likely = summaryFindings(rep).find((s) => /^Likely mutations/.test(s));
  assert.match(likely, /NPM1 exon 12 frameshift \(95%\), FLT3 ITD \(90%\), DNMT3A R882 \(80%\), and 2 more \(see Mutations\)\. Confirm by sequencing/, likely);
  assert.doesNotMatch(summaryFindings(modelReport({ mutation_predictions: [row("NPM1_exon12_frameshift", 0.95)] })).find((s) => /^Likely mutation/.test(s)), /more/);
  assert.equal(R.headlineLabel({ mutations: ["NPM1_exon12_frameshift", "FLT3_ITD", "DNMT3A_R882", "IDH2_R140", "TET2_LOF"] }).text, "NPM1 · FLT3 · DNMT3A +2");
  assert.equal(R.headlineLabel({ mutations: ["NPM1_exon12_frameshift"] }).text, "NPM1");
  assert.equal(R.headlineLabel({ sequenced: ["A", "B", "C", "D"] }).text, "sequenced: A · B · C +1");
});

test("Round 10: the Summary lists the first four tests to confirm and offers the rest; the PDF lists them all", async () => {
  const tests_panel = Array.from({ length: 7 }, (_, i) => ({ test: `Test ${i + 1}`, why: "reason", priority: "confirm" }));
  tests_panel.push({ test: "Resolve me", why: "reason", priority: "resolve" });
  const rep = modelReport({ tests_panel });
  const screen = text(await render("Summary", { report: rep }));
  assert.match(screen, /Test 4\b/);
  assert.doesNotMatch(screen, /Test 5\b/);
  assert.match(screen, /Show 3 more tests to confirm/);
  assert.doesNotMatch(screen, /Resolve me/);
  const pdf = text(await render("Summary", { report: rep, printMode: true }));
  for (let i = 1; i <= 7; i++) assert.match(pdf, new RegExp(`Test ${i}\\b`), `Test ${i} is missing from the PDF`);
  assert.doesNotMatch(pdf, /more tests? to confirm/);
  assert.doesNotMatch(text(await render("Summary", { report: modelReport({ tests_panel: tests_panel.slice(0, 4) }) })), /more tests? to confirm/);
});

test("Round 10 M1: a failed input check folds Mutations, Treatment and Survival away on screen and leaves them out of the PDF", async () => {
  const ui = await loadUi();
  const rep = modelReport({ input_qc: noiseQc });
  const sections = { Mutations: /FLT3/, Treatment: /Midostaurin/, Survival: /Risk group/ };
  for (const [title, probe] of Object.entries(sections)) {
    const gate = (props) => html(ui, ui.createElement(ui.QcGate, { report: rep, title, ...props }, ui.createElement(ui[title], { report: rep })));
    assert.match(text(html(ui, ui.createElement(ui[title], { report: rep }))), probe, `${title} shows its numbers when ungated`);
    const screen = gate({});
    assert.match(screen, /data-qc-gate="hidden"/);
    assert.match(text(screen), new RegExp(`Hidden because the input check failed\\. only 5% of the genes the models use were found The ${title.toLowerCase()} numbers would not be reliable`));
    assert.match(text(screen), /Show anyway/);
    assert.doesNotMatch(text(screen), probe, `${title} must not show its numbers behind a failed check`);
    const open = gate({ initiallyOpen: true });
    assert.match(open, /data-qc-gate="shown"/);
    assert.match(text(open), probe);
    assert.match(text(open), /Shown anyway\. The input check failed/);
    const pdf = gate({ printMode: true });
    assert.match(pdf, /data-qc-gate="omitted"/);
    assert.match(text(pdf), /Left out of this PDF because the input check failed/);
    assert.doesNotMatch(text(pdf), probe, `${title} must not reach the PDF behind a failed check`);
  }
  const whole = html(ui, ui.createElement(ui.PrintDocument, { meta: { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z" }, report: rep, appVersion: "0.2.0" }));
  assert.equal((whole.match(/data-qc-gate="omitted"/g) || []).length, 4, "Mutations, Treatment, Survival and the Evidence sample check / cell makeup");
  assert.doesNotMatch(text(whole), /Midostaurin|Chance of complete remission|Risk group|FLT3/);
  assert.match(text(whole), /Input check failed/);
  // a passed or warned check, or none at all: no gate, and the numbers show
  for (const input_qc of [{ status: "ok", notes: [] }, { status: "warn", notes: ["gene overlap is 61%"] }, undefined]) {
    const ok = modelReport(input_qc ? { input_qc } : {});
    const markup = html(ui, ui.createElement(ui.QcGate, { report: ok, title: "Treatment" }, ui.createElement(ui.Treatment, { report: ok })));
    assert.doesNotMatch(markup, /data-qc-gate/);
    assert.match(text(markup), /Midostaurin/);
  }
});

test("Round 10 L5: a failed analysis reads as one sentence; the raw engine text and the bridge prefix are not shown", async () => {
  assert.equal(R.bridgeMessage(new Error("Error invoking remote method 'patient:pdf': Error: the disk is full")), "the disk is full");
  assert.equal(R.bridgeMessage("Error invoking remote method 'patient:retry': ValueError: no numeric columns"), "no numeric columns");
  assert.equal(R.bridgeMessage("plain text"), "plain text");
  assert.equal(R.bridgeMessage(null), "");
  const trace = "ValueError: bulk matrix has no numeric columns in C:\\Users\\Jane Doe\\patients\\JD-1234\\marrow.tsv";
  const shown = await render("FailedCard", { message: trace });
  assert.match(text(shown), /The analysis did not finish\. The analysis stopped before it produced a report\./);
  assert.ok(shown.includes("<details"), "the raw text sits behind a details fold");
  assert.doesNotMatch(outsideDetails(shown), /ValueError|no numeric columns|Jane Doe|C:\\/);
  assert.doesNotMatch(shown, /Jane Doe|JD-1234|C:\\Users/, "no folder path reaches the page, even inside details");
  // a short, readable message is shown as it is
  const plain = text(await render("FailedCard", { message: "the app closed before this analysis finished" }));
  assert.match(plain, /the app closed before this analysis finished/);
  assert.doesNotMatch(await render("FailedCard", { message: "the app closed before this analysis finished" }), /<details/);
  assert.match(text(await render("FailedCard", { message: undefined })), /stopped before it produced a report/);
});

// ---------------------------------------------------------------------------------------------------------------------
// Round 10 follow-up: a single-cell file with nothing in it is "no result"; a failed input check also folds the Evidence
// sample check and cell makeup; the failed-check banner says WHY (a table that only lacks genes is not blamed on the sample).
// ---------------------------------------------------------------------------------------------------------------------
const HEALTHY = { call: "control", p_diseased: 0.02, interpretation: "The profile is close to healthy marrow." };
const scReport = (extra = {}) => modelReport({
  control_gate: { call: "not_excluded", p_diseased: 0.97, interpretation: "AML is not excluded." },
  panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "TET2", patient_probability: 0.39, cohort_balanced_accuracy: 0.6,
    patient_top_cellstates: { "HSC-1": 1 }, n_cells: 60, trained_classes: ["TET2", "NPM1"] } }],
  consensus: { leading_hypothesis: "TET2", overall_confidence: "low", rationale: "Leading hypothesis: TET2 (single-witness prediction)." },
  ...extra,
});
const emptyMatrixWhy = "Cell makeup was not computed: the expression matrix is empty (every value is 0), so any answer would come from nothing (see the input check). If the counts are stored elsewhere in the file (for example in its raw copy or in a layer), this app does not read them: it reads only the main expression matrix.";

test("Round 10 H3: a failed input check folds the Evidence sample check and cell makeup on screen and leaves them out of the PDF; the input block stays", async () => {
  const ui = await loadUi();
  const probe = /healthy marrow|Closest subtype|TET2|HSC-1|AML not ruled out/;
  const evidence = (report, props = {}) => html(ui, ui.createElement(ui.Evidence, { report, ...props }));
  // passed, warned or unchecked: both blocks show, and no gate is drawn
  for (const input_qc of [{ status: "ok", notes: [] }, { status: "warn", notes: ["gene overlap is 61%"] }, undefined]) {
    const open = evidence(scReport({ control_gate: HEALTHY, ...(input_qc ? { input_qc } : {}) }));
    assert.doesNotMatch(open, /data-qc-gate/);
    assert.match(text(open), /looks like healthy marrow/);
    assert.match(text(open), /Closest subtype by cell makeup: TET2 \(39%\), from 60 cells/);
  }
  // failed: folded on screen, with the reason and a way to look anyway
  const failed = scReport({ control_gate: HEALTHY, input_qc: noiseQc });
  const screen = evidence(failed);
  assert.match(screen, /data-qc-gate="hidden"/);
  assert.match(text(screen), /Sample check and cell makeup Hidden because the input check failed\. only 5% of the genes the models use were found The sample check and cell makeup numbers would not be reliable\. Show anyway/);
  assert.doesNotMatch(text(screen), probe, "no healthy-marrow call, subtype or cell state behind a failed check");
  // the Input block stays: it says what failed
  assert.match(screen, /data-input-check/);
  assert.match(text(screen), /Input check failed · gene overlap 5% · profile correlation 0\.01 only 5% of the genes the models use were found/);
  // the PDF leaves them out, with a line saying so
  const pdf = evidence(failed, { printMode: true });
  assert.match(pdf, /data-qc-gate="omitted"/);
  assert.match(text(pdf), /Left out of this PDF because the input check failed: the sample check and cell makeup numbers would not be reliable/);
  assert.doesNotMatch(text(pdf), probe);
  assert.match(pdf, /data-input-check/);
  const whole = html(ui, ui.createElement(ui.PrintDocument, { meta: { name: "P", kind: "sc", created: "2026-12-01T10:00:00Z" }, report: failed, appVersion: "0.2.0" }));
  assert.doesNotMatch(text(whole), /Closest subtype|looks like healthy marrow|HSC-1/);
  assert.match(text(whole), /Left out of this PDF because the input check failed: the sample check and cell makeup numbers/);
  // inside the Evidence card the folded notice is a block, not a second card
  assert.doesNotMatch(screen.replace(/^<section class="card">/, ""), /<section/);
  // a gate that is not nested keeps drawing the card it always drew (Mutations, Treatment, Survival)
  assert.match(html(ui, ui.createElement(ui.QcGate, { report: failed, title: "Treatment" }, "x")), /<section class="card" data-qc-gate="hidden"><h2>Treatment<\/h2>/);
});

test("Round 10 H3: the Evidence says why a single-cell file has no cell makeup, in the engine's words", async () => {
  const ui = await loadUi();
  const noMakeup = { witness: "composition", evidence: { status: "unavailable", reason: emptyMatrixWhy, patient_prediction: null, n_cells: 60 } };
  assert.equal(R.compositionUnavailableOf({ panel: [noMakeup] }), emptyMatrixWhy);
  assert.equal(R.compositionOf({ panel: [noMakeup] }), null, "an unavailable witness gives no composition");
  assert.equal(R.compositionUnavailableOf(scReport()), null, "a composition that was computed has no 'no result' reason");
  assert.equal(R.compositionUnavailableOf({}), null);
  assert.equal(R.compositionUnavailableOf({ panel: [{ witness: "composition", evidence: { status: "unavailable" } }] }), null, "no reason, nothing to show");
  // shown when the check did not fail (a warning folds nothing); the generic "needs a single-cell sample" text is not used
  const warn = text(html(ui, ui.createElement(ui.Evidence, { report: scReport({ input_qc: { status: "warn", notes: ["x"] }, panel: [noMakeup] }) })));
  assert.match(warn, /Cell makeup was not computed: the expression matrix is empty \(every value is 0\)/);
  assert.match(warn, /this app does not read them: it reads only the main expression matrix/);
  assert.doesNotMatch(warn, /needs a single-cell sample|Closest subtype/);
  // a report with no composition at all keeps the old sentence
  assert.match(text(html(ui, ui.createElement(ui.Evidence, { report: v2({ panel: [] }) }))), /Cell makeup needs a single-cell sample/);
});

test("Round 10 H3: for a failed input check the Summary shows no consensus, leading hypothesis or cell makeup", async () => {
  const ui = await loadUi();
  const summary = async (report, props = {}) => text(await render("Summary", { report, ...props }));
  const probe = /Leading hypothesis|TET2|Cell makeup most resembles|single-witness/;
  const passed = await summary(scReport({ input_qc: { status: "ok", notes: [] } }));
  assert.match(passed, /Leading hypothesis: TET2/);
  assert.match(passed, /Cell makeup most resembles TET2 AML \(39%/);
  for (const report of [scReport({ input_qc: noiseQc }),
    // what the engine now writes for an all-zero file: no result, no cell makeup
    scReport({ input_qc: { ...noiseQc, degenerate: true, fail_cause: "degenerate", notes: ["Input is unusable: all-zero expression (every matched gene is 0). No result for this specimen can be trusted."] },
      consensus: { leading_hypothesis: "no result: the expression matrix is unusable (all-zero expression), so no subtype can be called from it", overall_confidence: "unverified (the expression matrix is unusable; see the input check)" },
      panel: [{ witness: "composition", evidence: { status: "unavailable", reason: emptyMatrixWhy, patient_prediction: null } }] })]) {
    for (const printMode of [false, true]) {
      const t = await summary(report, { printMode });
      assert.doesNotMatch(t, probe, "a failed check leaves no leading hypothesis or cell makeup in the Summary");
      assert.doesNotMatch(t, /no result: the expression matrix/, "not even the engine's own 'no result' text is drawn as a hypothesis");
      assert.match(t, /Input check failed/);
    }
    assert.doesNotMatch(R.summaryFindings(report).join(" | "), probe);
  }
  void ui;
});

// Reviewer B2: when the input check failed, Evidence still printed model numbers outside any fold, on screen and in the PDF (the subtype
// probability, the healthy-vs-AML score, the 9-lineage composition with LSC17 and BCL2/MCL1). Every block computed from the table is now
// behind the fold (screen) or left out (PDF). Only the ingest warning and the Input block, which says what failed, stay outside it.
const FAILED_QC = { status: "fail", gene_overlap: 0.1, profile_correlation: 0.1, notes: ["synthetic failed check"] };
const EVIDENCE_MODEL_TEXT = {                              // what the Evidence draws from the expression values of the table
  "closest subtype by cell makeup": /Closest subtype by cell makeup/,
  "cell state bars": /HSC-1/,
  "healthy-vs-AML score": /Healthy-vs-AML check:.*\(score/,
  "healthy-vs-AML call": /AML not ruled out|looks like healthy marrow|indeterminate \(borderline\)/,
  "Attention-MIL check": /P\(AML\)|est\. malignant cell fraction/,
  "progenitor-enriched warning": /progenitor-enriched/,
  "9-lineage composition": /Estimated 9-lineage composition/,
  "lineage bars": /erythroid/,
  "LSC17 and BCL2/MCL1 indices": /LSC17 index|BCL2\/MCL1/,
};
const modelTextIn = (t) => Object.entries(EVIDENCE_MODEL_TEXT).filter(([, re]) => re.test(t)).map(([k]) => k);
const INGEST_WARNING = "More than one sample column was found; the first was used.";
const evidenceCases = {
  "an older saved report (gate with the Attention-MIL check, cell makeup; no fail_cause)": {
    report: (input_qc) => modelReport({
      ...(input_qc ? { input_qc } : {}),
      ingest: { bulk_multi_sample_warning: INGEST_WARNING },
      control_gate: { call: "not_excluded", p_diseased: 0.97, interpretation: "AML is not excluded.", progenitor_enriched_warning: true,
        mil_multiplatform: { available: true, call: "diseased", p_diseased: 0.91, estimated_malignant_cell_fraction: 0.42, top5pct_cell_malignancy_score: 0.88 } },
      panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "TET2", patient_probability: 0.39, cohort_balanced_accuracy: 0.6,
        patient_top_cellstates: { "HSC-1": 1 }, n_cells: 60, trained_classes: ["TET2", "NPM1"] } }] }),
    shown: ["closest subtype by cell makeup", "cell state bars", "healthy-vs-AML score", "healthy-vs-AML call", "Attention-MIL check", "progenitor-enriched warning"],
  },
  "a bulk report with the 9-lineage composition and the stemness indices": {
    report: (input_qc) => modelReport({
      ...(input_qc ? { input_qc } : {}),
      control_gate: { call: "not_excluded", p_diseased: 0.97 },
      coarse_composition: { available: true, dominant_lineage: "erythroid", lineages: { erythroid: 0.7, t_cell: 0.3 },
        stemness: { lsc17_rank_score: 0.71, bcl2_vs_mcl1_index: 1.4 } } }),
    shown: ["healthy-vs-AML score", "healthy-vs-AML call", "9-lineage composition", "lineage bars", "LSC17 and BCL2/MCL1 indices"],
  },
  "a single-cell report": {
    report: (input_qc) => scReport({ ...(input_qc ? { input_qc } : {}), control_gate: HEALTHY }),
    shown: ["closest subtype by cell makeup", "cell state bars", "healthy-vs-AML score", "healthy-vs-AML call"],
  },
};

// one test per case, so each fails on its own against code that draws the Evidence outside the fold
for (const [label, { report, shown }] of Object.entries(evidenceCases)) {
  test(`Round 10 H3 (reviewer B2): a failed input check leaves no model number in the Evidence, on screen or in the PDF: ${label}`, async () => {
    const ui = await loadUi();
    const meta = { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z" };
    const draw = (rep) => ({
      screen: html(ui, ui.createElement(ui.Evidence, { report: rep })),
      pdfEvidence: html(ui, ui.createElement(ui.Evidence, { report: rep, printMode: true })),
      pdf: html(ui, ui.createElement(ui.PrintDocument, { meta, report: rep, appVersion: "0.2.0" })),
    });
    // a passed check, a warning, or no check at all: every block is drawn (so the probes below mean something), on screen and in the PDF
    for (const input_qc of [{ status: "ok", notes: [] }, { status: "warn", notes: ["gene overlap is 61%"] }, undefined]) {
      const open = draw(report(input_qc));
      for (const where of ["screen", "pdfEvidence", "pdf"]) {
        assert.deepEqual(shown.filter((k) => !modelTextIn(text(open[where])).includes(k)), [], `${where} shows ${shown.join(", ")} when the check did not fail`);
        assert.doesNotMatch(open[where], /data-qc-gate/);
      }
    }
    // a failed check: none of them, anywhere
    const failed = draw(report(FAILED_QC));
    for (const where of ["screen", "pdfEvidence", "pdf"]) {
      assert.deepEqual(modelTextIn(text(failed[where])), [], `${where} must show no model number behind a failed check`);
    }
    assert.match(failed.screen, /data-qc-gate="hidden"/);
    assert.match(text(failed.screen), /Sample check and cell makeup Hidden because the input check failed\. synthetic failed check The sample check and cell makeup numbers would not be reliable\. Show anyway/);
    assert.match(failed.pdfEvidence, /data-qc-gate="omitted"/);
    assert.match(text(failed.pdf), /Left out of this PDF because the input check failed: the sample check and cell makeup numbers would not be reliable/);
    // what stays outside the fold: the Input block (what failed) and, where the report has one, the ingest warning
    for (const where of ["screen", "pdfEvidence", "pdf"]) {
      assert.match(failed[where], /data-input-check/, `${where} keeps the Input block`);
      assert.match(text(failed[where]), /Input check failed · gene overlap 10% · profile correlation 0\.10 synthetic failed check/);
    }
    if (/older saved/.test(label)) for (const where of ["screen", "pdfEvidence"]) assert.match(text(failed[where]), new RegExp(INGEST_WARNING), `the ingest warning stays outside the fold (${where})`);
  });
}

const COVERAGE_TEXT = "This table is missing too many of the genes the models need (1,424 of 14,237); results below are not reliable.";
const coverageQc = { status: "fail", gene_overlap: 0.9, profile_correlation: 0.93, fail_cause: "coverage", n_model_genes: 14237, n_genes_matched: 12813,
  notes: ["Too many of the genes the mutation models need are missing from this table: 90% of the model's 14237 genes are present."] };

test("Round 10 L10: the failed-check banner blames the table, not the sample, when only the genes are missing", async () => {
  const ui = await loadUi();
  const rep = modelReport({ input_qc: coverageQc });
  assert.deepEqual([R.inputQcOf(rep).failCause, R.inputQcOf(rep).nGenesMissing, R.inputQcOf(rep).nModelGenes], ["coverage", 1424, 14237]);
  assert.equal(R.qcFailText(R.inputQcOf(rep)), COVERAGE_TEXT);
  // the red banner (page and PDF header) and the pinned Summary line say it
  const banner = text(await render("ReportBanners", { report: rep }));
  assert.match(banner, /Input check failed\. This table is missing too many of the genes the models need \(1,424 of 14,237\); results below are not reliable\. Too many of the genes the mutation models need/);
  assert.doesNotMatch(banner, /does not look like bone marrow RNA/);
  const lines = R.summaryLines(rep).filter((l) => l.kind === "qc").map((l) => l.text);
  assert.equal(lines.length, 1);
  assert.ok(lines[0].startsWith(`Input check failed: ${COVERAGE_TEXT} Too many of the genes`), lines[0]);
  assert.doesNotMatch(text(await render("Summary", { report: rep })), /does not look like bone marrow RNA/);
  const pdf = text(html(ui, ui.createElement(ui.PrintDocument, { meta: { name: "P", kind: "bulk", created: "2026-12-01T10:00:00Z" }, report: rep, appVersion: "0.2.0" })));
  assert.match(pdf, /This table is missing too many of the genes the models need \(1,424 of 14,237\)/);
  assert.doesNotMatch(pdf, /does not look like bone marrow RNA/);
  // without the counts the cause is still named, with no number
  const noCounts = R.qcFailText(R.inputQcOf(modelReport({ input_qc: { ...coverageQc, n_model_genes: undefined, n_genes_matched: undefined } })));
  assert.equal(noCounts, "This table is missing too many of the genes the models need; results below are not reliable.");
  // what folds or hides does not change: a coverage failure is a failed check like any other
  const gated = html(ui, ui.createElement(ui.QcGate, { report: rep, title: "Survival" }, "x"));
  assert.match(gated, /data-qc-gate="hidden"/);
  assert.doesNotMatch(R.summaryFindings(rep).join(" "), /FLT3|Survival risk|remission/);
});

test("Round 10 L10: every other cause, and a report saved without the field, keep the original wording", async () => {
  const ORIGINAL = "This input does not look like bone marrow RNA; results below are not reliable.";
  assert.equal(R.QC_FAIL_TEXT, ORIGINAL);
  for (const fail_cause of ["profile", "both", "degenerate", "unmatched", "a cause a later version adds", null, undefined]) {
    const rep = modelReport({ input_qc: { ...coverageQc, fail_cause } });
    assert.equal(R.qcFailText(R.inputQcOf(rep)), ORIGINAL, String(fail_cause));
    assert.match(text(await render("ReportBanners", { report: rep })), /Input check failed\. This input does not look like bone marrow RNA; results below are not reliable\./);
    assert.ok(R.summaryLines(rep).some((l) => l.kind === "qc" && l.text.startsWith(`Input check failed: ${ORIGINAL}`)), String(fail_cause));
  }
  const old = { ...noiseQc };                                  // saved by a build that knew nothing of fail_cause
  assert.equal(R.inputQcOf(modelReport({ input_qc: old })).failCause, null);
  assert.equal(R.qcFailText(R.inputQcOf(modelReport({ input_qc: old }))), ORIGINAL);
  assert.equal(R.qcFailText(null), ORIGINAL);
  // a warning is not a failure: its wording does not move
  assert.match(text(await render("ReportBanners", { report: modelReport({ input_qc: { ...coverageQc, status: "warn" } }) })), /Input check warning\. The input check found problems with this sample/);
});

// The fusion screen scores five signatures and calls each present or absent. It used to sit under the heading "Predicted
// cytogenetic fusions" with every row reading "absent" (14 of 15 saved reports), which reads as "predicted present".
const FUSION_ROWS = (over = {}) => [
  { fusion: "t15_17", label: "PML::RARA (t(15;17) APL)", call: "absent", calibrated_probability: 0.01, urgent_apl_screen: true, confirmatory_test: "PML::RARA FISH / RT-PCR - SAME DAY" },
  { fusion: "t8_21", label: "RUNX1::RUNX1T1 (t(8;21))", call: "absent", calibrated_probability: 0.0, confirmatory_test: "RUNX1::RUNX1T1 FISH" },
  { fusion: "inv16", label: "CBFB::MYH11 (inv(16))", call: "absent", calibrated_probability: 0.005, confirmatory_test: "CBFB::MYH11 FISH" },
  { fusion: "kmt2a", label: "KMT2A rearranged", call: "absent", calibrated_probability: 0.003, confirmatory_test: "KMT2A FISH" },
  { fusion: "complex_or_del7", label: "Complex karyotype / del(7q)", call: "absent", calibrated_probability: 0.002, confirmatory_test: "Karyotype" },
].map((p) => ({ ...p, ...(over[p.fusion] || {}) }));
const fusionReport = (preds, extra = {}) => modelReport({ bulk_fusion_predictions: { available: true, predictions: preds, ...extra }, mutation_predictions: [] });

test("Fusion screen: when no signature is rated likely the heading says screen, the sentence says none was, and no row says absent", async () => {
  const page = text(await render("Mutations", { report: fusionReport(FUSION_ROWS()) }));
  assert.match(page, /Cytogenetic fusion screen \(bulk RNA signature/);
  assert.doesNotMatch(page, /Predicted cytogenetic fusions/);
  assert.match(page, /No fusion signature was rated likely \(5 screened\)\. Other rearrangements are not screened\. Signatures rated unlikely \(under 20%\) are hidden\./);
  for (const label of ["PML::RARA", "RUNX1::RUNX1T1", "CBFB::MYH11", "KMT2A rearranged", "Complex karyotype"]) assert.doesNotMatch(page, new RegExp(label.replace(/[()]/g, "\\$&")), label);
  assert.match(page, /Show all 5 fusions screened/);
  // the mutation table above it is untouched
  assert.match(page, /Mutations predicted from expression/);
});

test("Fusion screen: a signature rated likely, or close to it, gets its row; the rest stay hidden and are counted", async () => {
  const present = text(await render("Mutations", { report: fusionReport(FUSION_ROWS({ t8_21: { call: "present", calibrated_probability: 0.9 } })) }));
  assert.match(present, /1 of 5 fusion signatures screened was rated likely\./);
  assert.match(present, /RUNX1::RUNX1T1/);
  assert.doesNotMatch(present, /CBFB::MYH11/);
  const two = text(await render("Mutations", { report: fusionReport(FUSION_ROWS({ t8_21: { call: "present", calibrated_probability: 0.9 }, inv16: { call: "present", calibrated_probability: 0.8 } })) }));
  assert.match(two, /2 of 5 fusion signatures screened were rated likely\./);
  const near = text(await render("Mutations", { report: fusionReport(FUSION_ROWS({ kmt2a: { calibrated_probability: 0.28 } })) }));
  assert.match(near, /No fusion signature was rated likely \(5 screened\)/);
  assert.match(near, /KMT2A rearranged possible/);              // 28% is shown, in words
  assert.doesNotMatch(near, /CBFB::MYH11/);
  // an urgent APL signature keeps its chip
  assert.match(html(await loadUi(), (await loadUi()).createElement((await loadUi()).Mutations, { report: fusionReport(FUSION_ROWS({ t15_17: { call: "present", calibrated_probability: 0.95 } })) })), /URGENT FISH/);
});

test("Fusion screen: the PDF (showAll) lists every signature that was screened, under the same plain sentence and no hidden-note", async () => {
  const pdf = text(await render("Mutations", { report: fusionReport(FUSION_ROWS()), showAll: true }));
  assert.match(pdf, /No fusion signature was rated likely \(5 screened\)\./);
  assert.doesNotMatch(pdf, /are hidden/);
  assert.doesNotMatch(pdf, /Show all/);
  for (const label of ["PML::RARA", "RUNX1::RUNX1T1", "CBFB::MYH11", "KMT2A rearranged", "Complex karyotype"]) assert.match(pdf, new RegExp(label.replace(/[()]/g, "\\$&")), label);
});

test("Fusion screen: the single-cell screen keeps its experimental heading and uses the same sentence; a report with no fusion predictions draws nothing", async () => {
  const sc = text(await render("Mutations", { report: fusionReport(FUSION_ROWS(), { experimental_unvalidated_on_scrna: true }) }));
  assert.match(sc, /Experimental cytogenetic fusion screen \(scRNA pseudobulk/);
  assert.match(sc, /No fusion signature was rated likely \(5 screened\)/);
  const none = text(await render("Mutations", { report: fusionReport([]) }));
  assert.doesNotMatch(none, /fusion screen|fusion signature/i);
  assert.doesNotMatch(text(await render("Mutations", { report: modelReport({ mutation_predictions: [] }) })), /fusion screen|fusion signature/i);
});

// ---------------------------------------------------------------------------------------------------------------------
// v0.2.2: the Mutations table says how likely a mutation is, in words, not the model's cut-off call. A row the cut-off flagged
// as "present" at a 20% likelihood read as a finding next to a bar that said 1 in 5; the words now match the bar.
// ---------------------------------------------------------------------------------------------------------------------

const lrow = (m, call, p, extra = {}) => ({ mutation: m, call, calibrated_probability: p, probability: 0.95, threshold: 0.9, confidence: "ok", ...extra });
const weakRow = (m, call = "absent") => ({ mutation: m, call, calibrated_probability: null, probability: 0.6, threshold: 0.9, confidence: "abstain: weak (CV AUROC 0.64)" });
const labelReport = (rows, extra = {}) => v2({ calibration: { method: "oof_platt" }, mutation_predictions: rows, ...extra });

test("v0.2.2: verdictOf puts the likelihood in words; a weak model is not rated; a report made before calibration keeps present/absent", () => {
  const v = (r) => R.verdictOf(r);
  assert.deepEqual(v({ call: "present", calibrated_probability: 0.95 }), { level: "medium", text: "likely" });
  assert.equal(v({ call: "present", calibrated_probability: 0.9 }).text, "likely");        // no "very likely": see likelihoodLabel
  assert.equal(v({ call: "present", calibrated_probability: 0.5 }).text, "likely");
  assert.equal(v({ call: "present", calibrated_probability: 0.4999 }).text, "possible");
  assert.equal(v({ call: "present", calibrated_probability: 0.2 }).text, "possible");
  assert.equal(v({ call: "present", calibrated_probability: 0.1999 }).text, "unlikely");
  assert.equal(v({ call: "present", calibrated_probability: 0.04 }).text, "unlikely");     // the model's cut-off call does not change the words
  assert.equal(v({ call: "absent", calibrated_probability: 0.28 }).text, "possible");      // and a row the cut-off left "absent" is still possible at 28%
  assert.equal(v({ call: "absent", calibrated_probability: 0 }).text, "unlikely");
  assert.equal(v({ call: "absent", confidence: "abstain: weak (CV AUROC 0.61)" }).text, "not rated");
  assert.equal(v({ call: "present", calibrated_probability: 0.9, confidence: "abstain: weak (CV AUROC 0.58)" }).text, "not rated");
  assert.equal(v({ call: "present", probability: 0.97 }).text, "present");                 // no likelihood to judge by
  assert.equal(v({ call: "absent", probability: 0.2 }).text, "absent");
});

test("v0.2.2: mutationRows lists a row from 20% likelihood up and sorts by likelihood, whatever the model's cut-off call said", () => {
  const rows = R.mutationRows(labelReport([
    lrow("KRAS_G12", "present", 0.04),                         // the cut-off fired, the likelihood is 4%
    lrow("FLT3_ITD", "absent", 0.28),                          // the cut-off did not fire, the likelihood is 28%
    lrow("NPM1_exon12_frameshift", "present", 0.53),
    lrow("CEBPA_Nterminal_frameshift/nonsense", "present", 0.2009),
    weakRow("SMC1A"),
  ]));
  assert.deepEqual(rows.map((r) => r.category), ["NPM1_exon12_frameshift", "FLT3_ITD", "CEBPA_Nterminal_frameshift/nonsense", "KRAS_G12", "SMC1A"]);
  assert.deepEqual(rows.map((r) => r.verdict.text), ["likely", "possible", "possible", "unlikely", "not rated"]);
  assert.deepEqual(rows.map((r) => r.notable), [true, true, true, false, false]);
  // engine facts are untouched: the cut-off call is still there for whoever needs it
  assert.equal(rows.find((r) => r.category === "KRAS_G12").call, "present");
  // a sequenced row is always listed
  const seq = R.mutationRows(labelReport([lrow("TET2", "absent", 0.03, { supplied_truth: "present" })]));
  assert.equal(seq[0].notable, true);
});

test("v0.2.2: the Mutations table has an Assessment column in words; 'present' is not shown as a finding; rows under 20% wait for Show all", async () => {
  const rep = labelReport([lrow("FLT3_ITD", "present", 0.91), lrow("NPM1_exon12_frameshift", "present", 0.53), lrow("CEBPA_Nterminal_frameshift/nonsense", "present", 0.2009), lrow("KRAS_G12", "present", 0.04), weakRow("SMC1A")]);
  const page = text(await render("Mutations", { report: rep }));
  assert.match(page, /Assessment/);
  assert.doesNotMatch(page, /\bCalled\b/);
  assert.match(page, /FLT3 ITD likely .*91%/);
  assert.match(page, /NPM1 exon 12 frameshift likely .*53%/);
  assert.match(page, /CEBPA N-terminal truncating possible .*20%/);
  assert.doesNotMatch(page, /\bpresent\b/);
  assert.doesNotMatch(page, /weak signal/);
  assert.doesNotMatch(page, /KRAS/);
  assert.match(page, /Rows under 20% are hidden until you press Show all/);
  assert.match(page, /Show all 5 categories/);
  const all = text(await render("Mutations", { report: rep, showAll: true }));
  assert.match(all, /KRAS G12 unlikely .*4%/);
  assert.match(all, /SMC1A not rated/);
  assert.doesNotMatch(all, /hidden until you press Show all/);
  assert.doesNotMatch(all, /\bpresent\b/);
  // the hover text keeps what the model's cut-off said, and what the likelihood means
  const markup = html(await loadUi(), (await loadUi()).createElement((await loadUi()).Mutations, { report: rep }));
  assert.match(markup, /Likelihood 20%: of reference patients whose score was this high, about 20% truly carried it\. Model cut-off call: present/);
});

test("v0.2.2: a report made before calibration still reads present / absent, and is listed by the model's own flag", async () => {
  const old = v2({ mutation_predictions: [{ mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.97, confidence: "ok" }, { mutation: "TP53_hotspot_DBD", call: "absent", probability: 0.4, confidence: "ok" }] });
  const page = text(await render("Mutations", { report: old }));
  assert.match(page, /NPM1 exon 12 frameshift present/);
  assert.doesNotMatch(page, /TP53/);
  const all = text(await render("Mutations", { report: old, showAll: true }));
  assert.match(all, /TP53 hotspot \(DNA-binding\) absent/);
});

test("v0.2.2: the Summary names mutations by the same bands: likely, possible, none reaching 20%, and the old wording for a report with no likelihoods", () => {
  const line = (rows) => summaryFindings(modelReport({ mutation_predictions: rows })).find((s) => /mutation|No mutation/i.test(s) && !/Midostaurin|remission|Survival/i.test(s));
  assert.match(line([lrow("RUNX1_LOF", "present", 0.77), lrow("KRAS_G12", "present", 0.04)]), /^Likely mutation: RUNX1 loss of function \(77%\)\. Confirm by sequencing before acting\.$/);
  assert.equal(line([lrow("ASXL1", "present", 0.4), lrow("FLT3_TKD_D835/I836", "present", 0.36), lrow("KRAS_G12", "present", 0.04)]), "2 possible mutations (20% to 50% likelihood), none above 50%; treat as leads for sequencing.");
  assert.equal(line([lrow("ASXL1", "present", 0.4)]), "1 possible mutation (20% to 50% likelihood), none above 50%; treat as leads for sequencing.");
  assert.equal(line([lrow("KRAS_G12", "present", 0.04), lrow("NF1", "present", 0.07), lrow("TET2", "absent", 0.01)]), "No mutation reached 20% likelihood from expression.");
  assert.equal(line([]), "No mutation was called from expression.");
  assert.equal(line([{ mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.97, confidence: "ok" }]), "1 mutation signal flagged, none rated above 50% likelihood; treat as leads for sequencing.");
  assert.match(line([weakRow("SRSF2", "present")]), /^Only 1 weak \(low-accuracy\) mutation signal flagged/);
});


// ---------------------------------------------------------------------------------------------------------------------
// The accuracy contract: the fusion screen speaks in the Mutations table's words, and the report quotes how often each word
// was right when checked against known answers (BeatAML cross-validation, and TCGA-LAML, which no model was fitted to).
// ---------------------------------------------------------------------------------------------------------------------

test("fusionVerdictOf uses the Mutations table's words and bands; the signature's own cut-off call does not change them", () => {
  const f = (call, p) => R.fusionVerdictOf({ call, calibrated_probability: p });
  assert.deepEqual(f("present", 0.95), { level: "medium", text: "likely" });
  assert.equal(f("absent", 0.51).text, "likely");              // used to read "absent" beside 51%
  assert.equal(f("present", 0.5).text, "likely");
  assert.equal(f("present", 0.47).text, "possible");           // the urgent APL screen flags from 45%
  assert.equal(f("absent", 0.2).text, "possible");
  assert.equal(f("absent", 0.1999).text, "unlikely");
  assert.equal(R.fusionVerdictOf({ call: "present" }).text, "present");   // a report with no likelihood keeps present / absent
  assert.equal(R.fusionVerdictOf({ call: "absent" }).text, "absent");
});

test("fusionVerdictOf: complex karyotype / -7 never reads likely; the other signatures still can", () => {
  const f = (fusion, p, extra = {}) => R.fusionVerdictOf({ fusion, call: "absent", calibrated_probability: p, ...extra });
  assert.deepEqual(f("complex_or_del7", 0.95), { level: "low", text: "possible" });          // capped: a report made before the engine wrote word_ceiling
  assert.deepEqual(f("complex_or_del7", 0.95, { word_ceiling: "possible" }), { level: "low", text: "possible" });
  assert.equal(f("complex_or_del7", 0.5).text, "possible");
  assert.equal(f("complex_or_del7", 0.35).text, "possible");                                  // under the ceiling, the bands are the same
  assert.equal(f("complex_or_del7", 0.1).text, "unlikely");
  assert.equal(f("kmt2a", 0.95).text, "likely");
  assert.equal(f("t8_21", 0.95, { word_ceiling: null }).text, "likely");
  assert.equal(f("kmt2a", 0.95, { word_ceiling: "possible" }).text, "possible");               // the engine's ceiling is honoured for any signature
  assert.equal(R.cappedAtPossible({ fusion: "complex_or_del7" }), true);
  assert.equal(R.cappedAtPossible({ fusion: "inv16" }), false);
});

test("Fusion screen: rows read in words, never 'absent' beside 51% or 'present' beside 50%", async () => {
  const rows = FUSION_ROWS({ complex_or_del7: { call: "absent", calibrated_probability: 0.51 }, t15_17: { call: "present", calibrated_probability: 0.47 }, kmt2a: { call: "present", calibrated_probability: 0.5 } });
  const page = text(await render("Mutations", { report: fusionReport(rows) }));
  assert.match(page, /Assessment/);
  assert.match(page, /Complex karyotype \/ del\(7q\) possible/);                              // 51%, but this signature never reads likely
  assert.match(page, /PML::RARA \(t\(15;17\) APL\) URGENT FISH possible/);
  assert.match(page, /KMT2A rearranged likely/);
  assert.match(page, /1 of 5 fusion signatures screened was rated likely\./);
  assert.doesNotMatch(page, /\babsent\b|\bpresent\b|\bCalled\b/);
  const markup = html(await loadUi(), (await loadUi()).createElement((await loadUi()).Mutations, { report: fusionReport(rows) }));
  assert.match(markup, /The signature&#x27;s own screening call: not flagged\./);                 // the cut-off call is kept in the hover text
  assert.match(markup, /The signature&#x27;s own screening call: flagged \(the APL screen is set sensitive on purpose/);
  // the capped signature says why in its hover text, with the measured shares from the evidence file
  const FV = (await import("../src/lib/validation.js")).VALIDATION.fusions.complex_or_del7;
  const alarmsOf = (c) => `${c.false_alarms} false alarm${c.false_alarms === 1 ? "" : "s"}`;
  assert.ok(markup.includes(`It is never rated above possible: it is only partly visible in expression (TCGA-LAML: found ${FV.tcga.found} of ${FV.tcga.positives}, ${alarmsOf(FV.tcga)}; TARGET-AML: found ${FV.target.found} of ${FV.target.positives}, ${alarmsOf(FV.target)}; AMLCG: found ${FV.amlcg.found} of ${FV.amlcg.positives}, ${alarmsOf(FV.amlcg)}; Leucegene: found ${FV.leucegene.found} of ${FV.leucegene.positives}, ${alarmsOf(FV.leucegene)}; Shanghai: found ${FV.shanghai.found} of ${FV.shanghai.positives}, ${alarmsOf(FV.shanghai)}).`));
  assert.equal(markup.split("It is never rated above possible").length - 1, 1);                // and only on that one row
  // drawn like its word: possible is a weak row, not a call, even when an older report says "present" for it
  assert.match(markup, /<tr class="weak-present"><td><b>Complex karyotype/);
  const older = html(await loadUi(), (await loadUi()).createElement((await loadUi()).Mutations, { report: fusionReport(FUSION_ROWS({ complex_or_del7: { call: "present", calibrated_probability: 0.9 } })) }));
  assert.match(older, /<tr class="weak-present"><td><b>Complex karyotype/);
  assert.match(markup, /<tr class="present"><td><b>PML::RARA \(t\(15;17\) APL\)/);                // the urgent APL screen keeps its emphasis at 47%
  // a report whose fusion rows carry no likelihood keeps the model's present / absent wording
  const old = text(await render("Mutations", { report: fusionReport([{ fusion: "t8_21", label: "RUNX1::RUNX1T1 (t(8;21))", call: "present", confirmatory_test: "FISH" }]) }));
  assert.match(old, /RUNX1::RUNX1T1 \(t\(8;21\)\) present/);
});

test("Fusion screen: each signature quotes what it did on TCGA-LAML; the single-cell screen quotes nothing", async () => {
  const rows = FUSION_ROWS({ t15_17: { call: "present", calibrated_probability: 0.95 }, complex_or_del7: { call: "present", calibrated_probability: 0.8 } });
  const page = text(await render("Mutations", { report: fusionReport(rows), showAll: true }));
  const V = (await import("../src/lib/validation.js")).VALIDATION.fusions;
  assert.equal(V.t15_17.tcga.found, 14); assert.equal(V.t15_17.tcga.positives, 15); assert.equal(V.t15_17.tcga.false_alarms, 0);
  assert.match(page, /TCGA-LAML: found 14 of 15, 0 false alarms/);                               // APL
  assert.match(page, /TCGA-LAML: found 10 of 10, 0 false alarms/);                               // inv(16)
  assert.match(page, /TCGA-LAML: found 7 of 7, 0 false alarms/);                                 // t(8;21)
  assert.match(page, /TCGA-LAML: found 8 of 9, 2 false alarms/);                                  // KMT2A
  assert.match(page, /TCGA-LAML: found 17 of 19, 14 false alarms/);                              // complex karyotype: catches most, but 14 of 31 flagged had no complex karyotype
  // the same signatures on children (TARGET-AML, about 1,500 labelled): the larger test, with APL absent from that cohort
  assert.match(page, /TARGET-AML: found 154 of 168, 4 false alarms/);                            // inv(16)
  assert.match(page, /TARGET-AML: found 201 of 211, 10 false alarms/);                          // t(8;21)
  assert.match(page, /TARGET-AML: found 275 of 313, 44 false alarms/);                           // KMT2A
  assert.match(page, /TARGET-AML: found 34 of 119, 34 false alarms/);                           // complex karyotype: under a third of its cases found, half of its flags real
  assert.match(page, /PML::RARA \(t\(15;17\) APL\)[^]*?TCGA-LAML: found 14 of 15, 0 false alarms TARGET-AML: no cases/);   // APL: TARGET-AML excluded it
  // the third cohort (AMLCG: 246 adults, public GEO series GSE146173) was never seen by any signature; it has no APL; the complex-karyotype signature is counted here as everywhere, where the report first rates it (20%)
  assert.match(page, /AMLCG: found 7 of 7, 1 false alarm(?!s)/);                                    // inv(16)
  assert.match(page, /AMLCG: found 7 of 7, 0 false alarms/);                                        // t(8;21)
  assert.match(page, /AMLCG: found 13 of 13, 1 false alarm(?!s)/);                                  // KMT2A
  assert.match(page, /AMLCG: found 14 of 37, 2 false alarms/);                                      // complex karyotype: fewer than half found
  assert.match(page, /PML::RARA \(t\(15;17\) APL\)[^]*?TCGA-LAML: found 14 of 15, 0 false alarms TARGET-AML: no cases AMLCG: no cases Leucegene: found 29 of 30, 0 false alarms/);   // APL: two of the later cohorts have none
  // APL patients only (GSE172057): how many are missed, said in the row itself
  assert.match(page, /GSE172057 \(APL patients only\): found 290 of 323 About 1 in 10 APL patients is not flagged: this screen does not rule APL out\./);
  assert.equal(page.split("does not rule APL out").length - 1, 1);                                    // on the APL row alone
  // the fifth cohort (Leucegene: 691 specimens, public GEO series GSE232130), by copies built without it
  assert.match(page, /Leucegene: found 32 of 32, 0 false alarms/);                                  // inv(16)
  assert.match(page, /Leucegene: found 20 of 20, 1 false alarm(?!s)/);                              // t(8;21)
  assert.match(page, /Leucegene: found 43 of 49, 1 false alarm(?!s)/);                              // KMT2A
  assert.match(page, /Leucegene: found 97 of 120, 40 false alarms/);                                // complex karyotype
  // the Shanghai cohort (361 patients of Ruijin Hospital), never seen by any signature, scored by the shipped signatures from TPM
  assert.match(page, /Shanghai: found 50 of 51, 0 false alarms/);                                   // APL
  assert.match(page, /Shanghai: found 33 of 33, 0 false alarms/);                                   // inv(16)
  assert.match(page, /Shanghai: found 25 of 25, 0 false alarms/);                                   // t(8;21)
  assert.match(page, /Shanghai: found 14 of 16, 1 false alarm(?!s)/);                               // KMT2A
  assert.match(page, /Shanghai: found 20 of 38, 44 false alarms/);                                  // complex karyotype
  const sc = text(await render("Mutations", { report: fusionReport(rows, { experimental_unvalidated_on_scrna: true }), showAll: true }));
  assert.doesNotMatch(sc, /TCGA-LAML|GSE172057|Shanghai/);
});

test("Fusion screen: a line's hover says how many of the flagged patients were right and what always answering no would score", async () => {
  const ui = await loadUi();
  const rows = FUSION_ROWS({ t15_17: { call: "present", calibrated_probability: 0.95 }, complex_or_del7: { call: "present", calibrated_probability: 0.8 } });
  const markup = html(ui, ui.createElement(ui.Mutations, { report: fusionReport(rows), showAll: true }));
  // adults, APL: 14 flagged, all 14 right; "no" for everyone would be right for 136 of 151 and find nothing
  assert.ok(markup.includes("it found 14 of the 15 who have it and raised 0 false alarms among the 136 who do not; 14 of the 14 it flagged really had it. A model that always answered no would be right for 90.1% of these patients and find none of the cases."));
  // children, complex karyotype: 68 flagged, 34 right; "no" for everyone would be right for 92.0%, as often as the signature itself
  assert.ok(markup.includes("it found 34 of the 119 who have it and raised 34 false alarms among the 1365 who do not; 34 of the 68 it flagged really had it. A model that always answered no would be right for 92.0% of these patients and find none of the cases."));
  // Leucegene's rows are specimens, and the hover says so
  assert.ok(markup.includes("Checked on 688 Leucegene specimens with a copy of the signature built without that cohort: it found 29 of the 30 who have it"));
  // Shanghai, t(8;21): no signature was built on it, so the counts are the shipped signature's own
  assert.ok(markup.includes("Checked on 361 Shanghai patients, a cohort no signature was built on: it found 25 of the 25 who have it and raised 0 false alarms among the 336 who do not; 25 of the 25 it flagged really had it. A model that always answered no would be right for 93.1% of these patients and find none of the cases. They were newly diagnosed patients of one hospital, and the median marrow had 74% blasts."));
  // the capped signature's reason carries the same baseline
  assert.ok(markup.includes("Answering no for everyone would already be right for 87% of TCGA-LAML patients, 92% of TARGET-AML patients, 84% of AMLCG patients, 82% of Leucegene specimens and 89% of Shanghai patients, and would find none of the cases."));
  // adults never seen by any signature (AMLCG), inv(16): 8 flagged, 7 right; "no" for everyone would be right for 231 of 238
  assert.ok(markup.includes("Checked on 238 AMLCG patients, a cohort no signature was built on: it found 7 of the 7 who have it and raised 1 false alarm among the 231 who do not; 7 of the 8 it flagged really had it. A model that always answered no would be right for 97.1% of these patients and find none of the cases."));
  // a cohort with no cases is not given a baseline
  assert.doesNotMatch(markup, /TARGET-AML patients with a copy[^<]*PML/);
});

const BULK_SRC = "bulk_rna (BeatAML-trained, variant-level)";
const srow = (m, p, extra = {}) => ({ mutation: m, call: "present", calibrated_probability: p, probability: 0.95, threshold: 0.9, confidence: "ok", source: BULK_SRC, ...extra });

test("Mutations: a table says how often each word was right, from the measured results", async () => {
  const rep = v2({ calibration: { method: "oof_platt" }, mutation_predictions: [srow("FLT3_ITD", 0.91), srow("KRAS_G12", 0.04)] });
  const page = text(await render("Mutations", { report: rep }));
  const W = (await import("../src/lib/validation.js")).VALIDATION.mutationWords;
  const share = (t) => `${Math.round((100 * t.mutated) / t.rows)}% (${t.mutated.toLocaleString("en-US")} of ${t.rows.toLocaleString("en-US")})`;
  assert.match(page, /Mutation really there, BeatAML cross-validation/);
  assert.match(page, /Mutation really there, TCGA-LAML \(independent\)/);
  assert.match(page, /Mutation really there, AMLCG \(independent, 15 genes\)/);
  for (const w of ["likely", "possible", "unlikely"]) {
    assert.ok(page.includes(share(W.cv[w])), `${w} cv ${share(W.cv[w])}`);
    assert.ok(page.includes(share(W.external[w])), `${w} external ${share(W.external[w])}`);
    assert.ok(page.includes(share(W.external2[w])), `${w} AMLCG ${share(W.external2[w])}`);
  }
  assert.match(page, /not a promise for new data/);
  // what each word catches: the share of all real mutations that got it, and what a model that always said "no mutation" would score
  const real = (tag) => ["likely", "possible", "unlikely"].reduce((n, w) => n + W[tag][w].mutated, 0);
  const rowsOf = (tag) => ["likely", "possible", "unlikely"].reduce((n, w) => n + W[tag][w].rows, 0);
  for (const tag of ["cv", "external", "external2"]) for (const w of ["likely", "possible", "unlikely"]) {
    const t = W[tag][w];
    assert.ok(page.includes(`holds ${Math.round((100 * t.mutated) / real(tag))}% (${t.mutated.toLocaleString("en-US")} of ${real(tag).toLocaleString("en-US")}) of all real mutations`), `${tag} ${w} catch share`);
  }
  const never = (tag) => `${(100 * (1 - real(tag) / rowsOf(tag))).toFixed(1)}%`;
  assert.ok(page.includes(`a model that always answered no would be right for ${never("cv")} of the BeatAML cross-validation rows, ${never("external")} of the TCGA-LAML rows and ${never("external2")} of the AMLCG rows (one row per patient and gene, scored by the highest likelihood among the gene's categories) and find none of the real mutations`));
  assert.ok(real("cv") > 0 && real("external") > 0 && parseFloat(never("cv")) > 90, "the baseline is the reason the catch share is printed: nearly every row is a no");
  // the "likely" row is the one a reader leans on: it must not read as near-certain, in either cohort
  assert.ok(W.cv.likely.mutated / W.cv.likely.rows < 0.9 && W.external.likely.mutated / W.external.likely.rows < 0.7);
  assert.ok(W.external2.likely.mutated / W.external2.likely.rows < 0.95, "even in the cohort where likely did best it is not near-certain");
  // no table without calibrated likelihoods (an old report), or for rows that did not come from the bulk-trained caller
  assert.doesNotMatch(text(await render("Mutations", { report: v2({ mutation_predictions: [srow("FLT3_ITD", 0.91)] }) })), /Mutation really there/);
  assert.doesNotMatch(text(await render("Mutations", { report: v2({ calibration: { method: "oof_platt" }, mutation_predictions: [srow("FLT3_ITD", 0.91, { source: "cohort adapter (32266596)" })] }) })), /Mutation really there/);
  assert.doesNotMatch(text(await render("Mutations", { report: v2({ calibration: { method: "oof_platt" }, mutation_predictions: [srow("FLT3_ITD", 0.91, { source: "bulk_rna (BeatAML-trained, variant-level) re-referenced to cohort" })] }) })), /Mutation really there/);
});

// ---------------------------------------------------------------------------------------------------------------------
// v0.2.6: RNA-read evidence. A patient's own aligned reads can raise or lower a mutation's likelihood; the table says so.
// ---------------------------------------------------------------------------------------------------------------------

const READ_SEEN = { status: "positive", log_likelihood_ratio: 2.1, sentence: "6 of 40 reads at DNMT3A R882 carry the change (15%)" };
const READ_NOT = { status: "negative", log_likelihood_ratio: -1.2, sentence: "0 of 60 reads at KRAS G12 carry the change" };
const READ_THIN = { status: "low_coverage", log_likelihood_ratio: 0, sentence: "only 4 reads cover the site; too few to say" };
const readsReport = (rr, rows) => labelReport(rows || [
  lrow("DNMT3A_R882", "present", 0.88, { expression_probability: 0.31, read_evidence: READ_SEEN, calibration_scope: "expression+reads" }),
  lrow("KRAS_G12", "absent", 0.06, { expression_probability: 0.22, read_evidence: READ_NOT, calibration_scope: "expression+reads" }),
  lrow("WT1", "absent", 0.25, { expression_probability: 0.25, read_evidence: READ_THIN }),
  lrow("FLT3_ITD", "present", 0.7),
], rr === undefined ? {} : { rna_reads: rr });

test("v0.2.6: mutationRows carries the read evidence and the expression-only likelihood; a row with no reads has neither", () => {
  const rows = R.mutationRows(readsReport());
  const by = (c) => rows.find((r) => r.category === c);
  assert.equal(by("DNMT3A_R882").reads.status, "positive");
  assert.equal(by("DNMT3A_R882").expressionProbability, 0.31);
  assert.equal(by("KRAS_G12").reads.status, "negative");
  assert.equal(by("FLT3_ITD").reads, null);
  assert.equal(by("FLT3_ITD").expressionProbability, null);
  // a malformed value is ignored rather than shown
  const odd = R.mutationRows(labelReport([lrow("TET2", "present", 0.6, { read_evidence: "yes", expression_probability: "x" })]));
  assert.equal(odd[0].reads, null);
  assert.equal(odd[0].expressionProbability, null);
});

test("v0.2.6: each row says whether the RNA reads show its mutation, and the hover gives the sentence and the expression-only likelihood", async () => {
  const ui = await loadUi();
  const markup = html(ui, ui.createElement(ui.Mutations, { report: readsReport({ available: true, profile: { validated: true }, categories_with_reads: 3, probabilities_changed: 2, notes: [] }), showAll: true }));
  const page = text(markup);
  assert.match(page, /DNMT3A reads show it/);
  assert.match(page, /KRAS reads do not/);
  assert.match(page, /WT1 reads too thin/);
  assert.match(page, /Mutations predicted from expression and RNA reads/);
  assert.match(markup, /6 of 40 reads at DNMT3A R882 carry the change \(15%\)\. Expression alone gave 31%\./);
  assert.match(markup, /only 4 reads cover the site; too few to say\. Expression alone gave 25%\. This did not change the likelihood\./);
  // FLT3 ITD had no read evidence: no chip on its row
  assert.equal((markup.match(/data-reads-chip/g) || []).length, 3);
});

test("v0.2.6: the Summary says where the mutation lines came from when the RNA reads were used", () => {
  const line = (extra, rows) => summaryFindings(modelReport({ mutation_predictions: rows, ...extra })).find((s) => /mutation|No mutation/i.test(s) && !/Midostaurin|remission|Survival/i.test(s));
  const used = { rna_reads: { available: true, profile: { validated: true }, categories_with_reads: 5, probabilities_changed: 2 } };
  assert.equal(line(used, [lrow("KRAS_G12", "present", 0.04)]), "No mutation reached 20% likelihood from expression and RNA reads.");
  assert.equal(line(used, []), "No mutation was called from expression and RNA reads.");
  assert.equal(line({}, [lrow("KRAS_G12", "present", 0.04)]), "No mutation reached 20% likelihood from expression.");
  assert.equal(line({ rna_reads: { available: false, reason: "No index." } }, [lrow("KRAS_G12", "present", 0.04)]), "No mutation reached 20% likelihood from expression.");
});

test("v0.2.6: a report with no read evidence looks exactly as before: no chip, no note", async () => {
  const ui = await loadUi();
  const rep = labelReport([lrow("FLT3_ITD", "present", 0.91), lrow("KRAS_G12", "present", 0.04)]);
  const markup = html(ui, ui.createElement(ui.Mutations, { report: rep, showAll: true }));
  assert.doesNotMatch(markup, /data-reads-chip|data-reads-note/);
  assert.doesNotMatch(text(markup), /RNA reads/);
});

test("v0.2.6: the note says how many likelihoods the reads changed, and whether absence of reads counts", async () => {
  const good = text(await render("Mutations", { report: readsReport({ available: true, source: "patient.bam", profile: { validated: true, build: "hg38", aligner: "star" }, categories_with_reads: 12, probabilities_changed: 9, notes: [] }) }));
  assert.match(good, /Mutations predicted from expression and RNA reads/);
  assert.match(good, /RNA reads checked \(patient\.bam\): they changed 9 of the 12 likelihoods they can speak to\./);
  assert.match(good, /A likelihood the reads raise is shown as at most 95%\. The reads are taken to come from the same specimen as the expression file; the app cannot check that\. The Model accuracy column is for expression alone; the table at the end of this section shows what the reads add\./);
  assert.match(good, /match the profile the method was measured on, so reads that do not show a mutation also lower its likelihood/);
  const other = text(await render("Mutations", { report: readsReport({ available: true, source: "tcga.bam", profile: { validated: false, validated_profile: "hg38, STAR, 100-base paired reads" }, categories_with_reads: 5, probabilities_changed: 2, notes: ["Aligned to hg19, so only the hotspot sites were read."] }) }));
  assert.match(other, /not on the profile the method was measured on \(hg38, STAR, 100-base paired reads\), so only reads that show a mutation raise a likelihood; reads that do not show one change nothing\./);
  assert.match(other, /Aligned to hg19, so only the hotspot sites were read\./);
  assert.doesNotMatch(other, /also lower its likelihood/);
});

// ---------------------------------------------------------------------------------------------------------------------
// v0.2.8: a missense or in-frame change in the coding sequence of a loss-of-function gene. On its own it stays short of "likely".
// ---------------------------------------------------------------------------------------------------------------------

const READ_MISSENSE = { status: "positive", support: "missense", state: "M", log_likelihood_ratio: 1.9, sentence: "12 of 60 RNA reads show a missense change (chr2:25 A>C missense R100S, 20.0%)" };
const missenseReport = (scan) => readsReport({ available: true, profile: { validated: true }, categories_with_reads: 4, probabilities_changed: 2, notes: [], ...(scan ? { missense: scan } : {}) }, [
  lrow("DNMT3A_nonR882", "absent", 0.39, { expression_probability: 0.2, read_evidence: READ_MISSENSE, calibration_scope: "expression+reads" }),
  lrow("KRAS_G12", "absent", 0.06, { expression_probability: 0.22, read_evidence: READ_NOT, calibration_scope: "expression+reads" }),
]);

test("v0.2.8: a row where the reads show a missense change alone says that, not that they show the mutation, and the hover gives the sentence", async () => {
  const ui = await loadUi();
  const markup = html(ui, ui.createElement(ui.Mutations, { report: missenseReport({ scanned: true, found: ["DNMT3A_nonR882"], ceiling: 0.39 }), showAll: true }));
  const page = text(markup);
  assert.match(page, /DNMT3A .*reads show a missense change/);
  assert.match(page, /KRAS reads do not/);
  assert.match(markup, /12 of 60 RNA reads show a missense change \(chr2:25 A&gt;C missense R100S, 20\.0%\)\. Expression alone gave 20%\./);
  assert.doesNotMatch(markup, />reads show it</);
});

test("v0.2.8: the note says a missense change alone is held short of likely and of a treatment suggestion, with the ceiling the report carries; no sentence when the scan did not run", async () => {
  const on = text(await render("Mutations", { report: missenseReport({ scanned: true, found: ["DNMT3A_nonR882"], ceiling: 0.39 }) }));
  assert.match(on, /A likelihood the reads raise is shown as at most 95%\. The coding sequence of the loss-of-function genes was also searched for missense and in-frame changes; one of these on its own raises a likelihood to at most 39%, which is short of likely and short of what starts a treatment suggestion, because the reads show the change but not whether it does harm\. The reads are taken to come from the same specimen/);
  const off = text(await render("Mutations", { report: missenseReport(null) }));
  assert.doesNotMatch(off, /searched for missense|short of likely/);
  const odd = text(await render("Mutations", { report: missenseReport({ scanned: true, found: [], ceiling: "x" }) }));
  assert.doesNotMatch(odd, /searched for missense/);
});

test("v0.2.8: the note says the treatment, drug-response and survival sections use the read-adjusted likelihoods, and that their accuracy records are for runs without reads", async () => {
  const on = text(await render("Mutations", { report: readsReport({ available: true, source: "patient.bam", profile: { validated: true }, categories_with_reads: 12, probabilities_changed: 9, notes: [] }) }));
  assert.match(on, /The treatment, drug-response and survival sections use these likelihoods too, so they can differ from a run without reads; their accuracy records were measured without reads\./);
  const off = text(await render("Mutations", { report: readsReport({ available: false, reason: "No index." }, [lrow("FLT3_ITD", "present", 0.7)]) }));
  assert.doesNotMatch(off, /use these likelihoods too/);
});

test("v0.2.6: when the BAM could not be read the page says so plainly, shows the plain reason with no file path, and keeps the expression-only table", async () => {
  const rep = readsReport({ available: false, reason: "The file C:\\Users\\Someone\\data\\p1.bam has no index (.bai) next to it, so it cannot be searched." }, [lrow("FLT3_ITD", "present", 0.7)]);
  const markup = html(await loadUi(), (await loadUi()).createElement((await loadUi()).Mutations, { report: rep }));
  const page = text(markup);
  assert.match(markup, /data-reads-note/);
  assert.match(page, /The RNA reads were not used\./);
  assert.match(page, /has no index \(\.bai\) next to it/);
  assert.match(page, /The likelihoods below are from expression alone\./);
  assert.match(page, /Mutations predicted from expression(?! and)/);
  assert.doesNotMatch(page, /C:\\Users\\Someone/);
  assert.match(page, /FLT3 ITD likely .*70%/);
});

// ---------------------------------------------------------------------------------------------------------------------
// v0.2.7: reads across the exon junctions of the fusions. A finding raises a fusion signature's likelihood; the page says so.
// ---------------------------------------------------------------------------------------------------------------------

const JUNCTION = { status: "positive", log_likelihood_ratio: 3.4, sentence: "31 RNA reads join CBFB exon 5 to MYH11 exon 33" };
const junctionReport = (rr, over) => fusionReport(FUSION_ROWS(over), rr === undefined ? {} : { rna_reads: rr });
const RAISED = { inv16: { call: "present", calibrated_probability: 0.93, expression_probability: 0.41, read_evidence: JUNCTION, calibration_scope: "expression+reads" } };

test("v0.2.7: bulkFusionsOf carries what the junction reads did; a report with none, or a malformed value, has none", () => {
  assert.equal(bulkFusionsOf(junctionReport()).reads, null);
  assert.equal(bulkFusionsOf(junctionReport("yes")).reads, null);
  assert.deepEqual(bulkFusionsOf(junctionReport({ scanned: true, found: ["inv16"], probabilities_changed: 1 }, RAISED)).reads.found, ["inv16"]);
});

test("v0.2.7: a fusion row the reads raised says so, the hover gives the sentence and the signature's own likelihood, and the note names what was found", async () => {
  const ui = await loadUi();
  const markup = html(ui, ui.createElement(ui.Mutations, { report: junctionReport({ scanned: true, found: ["inv16"], probabilities_changed: 1 }, RAISED) }));
  const page = text(markup);
  assert.match(page, /CBFB::MYH11 \(inv\(16\)\) reads show it/);
  assert.match(markup, /31 RNA reads join CBFB exon 5 to MYH11 exon 33\. The signature alone gave 41%\./);
  assert.match(markup, /data-fusion-reads-note/);
  assert.match(page, /The RNA reads were searched for the exon junctions of these fusions: reads cross the junction of CBFB::MYH11 \(inv\(16\)\), which raises its likelihood\./);
  assert.equal((markup.match(/data-fusion-reads-chip/g) || []).length, 1);
  assert.equal((markup.match(/data-reads-chip/g) || []).length, 1);
});

test("v0.2.7: when the junctions were searched and none was found the note says that does not rule a fusion out, and no row gets a chip", async () => {
  const ui = await loadUi();
  const markup = html(ui, ui.createElement(ui.Mutations, { report: junctionReport({ scanned: true, found: [], probabilities_changed: 0 }, { t8_21: { call: "present", calibrated_probability: 0.9 } }) }));
  assert.match(text(markup), /none was found, which does not rule a fusion out\./);
  assert.doesNotMatch(markup, /data-fusion-reads-chip/);
});

test("v0.2.7: a report made without the junction scan, or where it could not run, looks exactly as before", async () => {
  const ui = await loadUi();
  for (const rr of [undefined, { scanned: false, found: [], probabilities_changed: 0 }]) {
    const markup = html(ui, ui.createElement(ui.Mutations, { report: junctionReport(rr, { t8_21: { call: "present", calibrated_probability: 0.9 } }) }));
    assert.doesNotMatch(markup, /data-fusion-reads|data-reads-chip/);
    assert.doesNotMatch(text(markup), /exon junctions of these fusions/);
  }
});

const APL_READS = { status: "positive", log_likelihood_ratio: 5.7, sentence: "98 RNA reads join RARA exon 2 to PML exon 4" };
const aplReport = (readEvidence) => ({
  bulk_fusion_predictions: {
    available: true, suspected_apl: true, rna_reads: readEvidence ? { scanned: true, found: ["t15_17"], probabilities_changed: 1 } : undefined,
    predictions: [Object.assign({ fusion: "t15_17", label: "PML::RARA (t(15;17) APL)", call: "present", calibrated_probability: 0.9765, urgent_apl_screen: true },
      readEvidence ? { read_evidence: readEvidence, expression_probability: 0.9765, calibration_scope: "expression+reads" } : {})],
  },
  mutation_predictions: [],
});

test("v0.2.7: a suspected-APL call the RNA reads support says so in the summary line and the banner, and still asks for the same-day test", async () => {
  const rep = aplReport(APL_READS);
  assert.equal(R.aplReadsOf(bulkFusionsOf(rep)).sentence, APL_READS.sentence);
  const line = summaryFindings(rep)[0];
  assert.match(line, /Suspected PML::RARA \(t\(15;17\) APL\) from bulk RNA signature and RNA reads \(98%\)/);
  assert.match(line, /98 RNA reads join RARA exon 2 to PML exon 4; an RNA read is not a clinical confirmation, so order SAME-DAY FISH \/ RT-PCR\./);
  assert.doesNotMatch(line, /not sequenced/i);
  const banner = await render("Summary", { report: rep });
  assert.match(banner, /data-apl-reads/);
  assert.match(text(banner), /SUSPECTED APL \(RNA signature and RNA reads\):.*98 RNA reads join RARA exon 2 to PML exon 4\. An RNA read is not a clinical confirmation — order SAME-DAY PML::RARA FISH \/ RT-PCR\./);
  assert.doesNotMatch(text(banner), /NOT sequenced/);
});

test("v0.2.7: a suspected-APL call with no junction read behind it reads exactly as before, and a malformed read value does not count", async () => {
  for (const ev of [undefined, { status: "none", sentence: "no RNA read crosses a junction of this fusion" }, { status: "positive" }, "yes"]) {
    const rep = aplReport(ev);
    assert.equal(R.aplReadsOf(bulkFusionsOf(rep)), null);
    assert.match(summaryFindings(rep)[0], /from bulk RNA signature \(98%\) — order SAME-DAY FISH \/ RT-PCR \(predicted from RNA, not sequenced\)\./);
    const banner = await render("Summary", { report: rep });
    assert.doesNotMatch(banner, /data-apl-reads/);
    assert.match(text(banner), /SUSPECTED APL \(RNA signature\):.*Predicted from expression, NOT sequenced — order SAME-DAY PML::RARA FISH \/ RT-PCR\./);
  }
});

// ---------------------------------------------------------------------------------------------------------------------
// v0.2.10: a category the expression model cannot rate (CBL and SMC1A) is rated by the patient's RNA reads alone, never above 49%.
// The rows below are what the engine writes for such a category (pipeline/test_rna_reads.py, ReadsAloneTests, makes the same rows with the real steps), so these
// tests read the fields the engine really sets: the abstain confidence stays on the row, the scope is "reads_only", the call is "absent", and there is no
// expression likelihood to keep.
// ---------------------------------------------------------------------------------------------------------------------

const ENGINE_ROW = { cohort_percentile: 0.31, cv_auroc: 0.334, heldout_auc: null, n_pos_train: 13, probability: 0.31, threshold: 0.8, supplied_truth: null,
  source: "bulk_rna (BeatAML-trained, variant-level)", confidence: "abstain: weak (CV AUROC 0.33)", call: "absent" };
const CBL_STRONG = "30 of 100 RNA reads show the change (chr11:119278000 C>T nonsense Q10*, 30.0%)";
const CBL_WEAK = "4 of 60 RNA reads show the change (chr11:119278000 C>T nonsense Q10*, 7.0%)";
const SMC1A_NONE = "RNA reads cover the gene (200 reads per base on average) and show no nonsense, frameshift or splice-site change; missense changes were not examined";
const aloneBasis = (found, share) => `chance this is mutated, from the patient's RNA reads alone: ${found}. The expression model cannot rate this gene; ${share}% of the BeatAML patients carry it, and from the reads alone the likelihood is shown as at most 49% (39% for a missense or in-frame change alone).`;
const READS_ALONE_CBL = { auroc: 0.8409, ci95: [0.4382, 0.99], carrier_specimens: 7, carrier_donors: 5 };
const READS_ALONE_SMC1A = { auroc: 0.9824, ci95: [0.9685, 0.9935], carrier_specimens: 7, carrier_donors: 7 };
const ALONE_CBL = { ...ENGINE_ROW, mutation: "CBL", calibrated_probability: 0.49, calibration_scope: "reads_only", expression_call: "absent", calibration_basis: aloneBasis(CBL_STRONG, "1.8"),
  read_evidence: { status: "positive", support: "strong", source: "denovo", alt_reads: 30, depth: 100, vaf: 0.3, site: "chr11:119278000 C>T nonsense Q10*", log_likelihood_ratio: 4.741, sentence: CBL_STRONG, reads_alone: READS_ALONE_CBL } };
const ALONE_CBL_WEAK = { ...ALONE_CBL, calibrated_probability: 0.2006, calibration_basis: aloneBasis(CBL_WEAK, "1.8"),
  read_evidence: { ...ALONE_CBL.read_evidence, support: "weak", alt_reads: 4, depth: 60, vaf: 0.07, log_likelihood_ratio: 2.635, sentence: CBL_WEAK } };
const ALONE_SMC1A = { ...ENGINE_ROW, mutation: "SMC1A", calibrated_probability: 0.0124, calibration_scope: "reads_only", expression_call: "absent", calibration_basis: aloneBasis(SMC1A_NONE, "1.8"),
  read_evidence: { status: "negative", source: "denovo", alt_reads: null, depth: null, vaf: null, site: null, log_likelihood_ratio: -0.358, sentence: SMC1A_NONE, reads_alone: READS_ALONE_SMC1A } };
// a clean specimen on the validated profile with the missense scan: the state N, whose ratio is far below the plain absence's, so the likelihood ends well under 1%
const SMC1A_CLEAN = "RNA reads cover the gene (200 reads per base on average) and show no nonsense, frameshift, splice-site, missense or in-frame change";
const ALONE_SMC1A_CLEAN = { ...ALONE_SMC1A, calibrated_probability: 0.0013, calibration_basis: aloneBasis(SMC1A_CLEAN, "1.8"),
  read_evidence: { ...ALONE_SMC1A.read_evidence, state: "N", log_likelihood_ratio: -2.606, sentence: SMC1A_CLEAN } };
// the same category when the reads say nothing: the engine leaves it as the weak model left it, with the reads' sentence attached
const UNRATED_SMC1A = { ...ENGINE_ROW, mutation: "SMC1A", calibrated_probability: null, calibration_scope: "abstained", calibration_basis: "abstained: model CV accuracy below reliability floor",
  read_evidence: { status: "low_coverage", source: "denovo", alt_reads: null, depth: null, vaf: null, site: null, log_likelihood_ratio: 0.0, sentence: "too few RNA reads cover the site to say" } };
const aloneReport = (rows, rr = {}) => labelReport(rows, { rna_reads: { available: true, source: "patient.bam", profile: { validated: true }, categories_with_reads: 2, probabilities_changed: 2, notes: [], ...rr } });
const ALONE_BOTH = { reads_alone: { rated: ["CBL", "SMC1A"], ceiling: 0.49 } };

test("v0.2.10: a row the reads rate alone is a rated row, not a weak model's: 49% reads as possible and never likely, and a row the reads could not rate stays not rated", () => {
  assert.equal(R.ratedByReads(ALONE_CBL), true);
  assert.equal(R.isWeakCall(ALONE_CBL), false);
  assert.deepEqual(R.verdictOf(ALONE_CBL), { level: "low", text: "possible" });
  assert.deepEqual(R.verdictOf(ALONE_CBL_WEAK), { level: "low", text: "possible" });
  assert.deepEqual(R.verdictOf(ALONE_SMC1A), { level: "none", text: "unlikely" });
  assert.equal(R.ratedByReads(UNRATED_SMC1A), false);
  assert.equal(R.isWeakCall(UNRATED_SMC1A), true);
  assert.deepEqual(R.verdictOf(UNRATED_SMC1A), { level: "unrated", text: "not rated" });
  // only the engine's own marker together with a number lifts the abstention
  for (const odd of [{ calibration_scope: "abstained" }, { calibration_scope: "expression+reads" }, { calibration_scope: undefined }, { calibrated_probability: null }, { calibrated_probability: "0.49" }, { calibrated_probability: NaN }]) {
    const r = { ...ALONE_CBL, ...odd };
    assert.equal(R.ratedByReads(r), false, JSON.stringify(odd));
    assert.equal(R.isWeakCall(r), true, JSON.stringify(odd));
    assert.equal(R.verdictOf(r).text, "not rated", JSON.stringify(odd));
  }
  assert.equal(R.ratedByReads(null), false);
  assert.equal(R.ratedByReads(undefined), false);
  // a row the expression model rates is not touched by this
  const plain = lrow("KRAS_G12", "present", 0.04, { calibration_scope: "expression+reads" });
  assert.equal(R.ratedByReads(plain), false);
  assert.equal(R.isWeakCall(plain), false);
});

test("v0.2.10: mutationRows marks the rows the reads rate alone, lists one from 20% up, sorts it among the rated rows and leaves the unrated weak model last", () => {
  const rows = R.mutationRows(aloneReport([weakRow("SETBP1"), ALONE_SMC1A, lrow("KRAS_G12", "present", 0.04), ALONE_CBL, lrow("FLT3_ITD", "present", 0.91)], ALONE_BOTH));
  assert.deepEqual(rows.map((r) => r.category), ["FLT3_ITD", "CBL", "KRAS_G12", "SMC1A", "SETBP1"]);
  assert.deepEqual(rows.map((r) => r.readsAlone), [false, true, false, true, false]);
  assert.deepEqual(rows.map((r) => r.weak), [false, false, false, false, true]);
  assert.deepEqual(rows.map((r) => r.verdict.text), ["likely", "possible", "unlikely", "unlikely", "not rated"]);
  assert.deepEqual(rows.map((r) => r.notable), [true, true, false, false, false]);
  const cbl = rows[1];
  assert.equal(cbl.calibrated, 0.49);
  assert.equal(cbl.call, "absent");
  assert.equal(cbl.confidentPresent, false);                      // the reads alone never make a finding
  assert.equal(cbl.expressionProbability, null);                  // the expression model gave no likelihood
  assert.equal(cbl.calibrationScope, "reads_only");
  assert.equal(cbl.reads.status, "positive");
  assert.match(cbl.basis, /^chance this is mutated, from the patient's RNA reads alone: 30 of 100 RNA reads/);
  // a report from before this release (no reads-only rows) has no row marked
  assert.ok(R.mutationRows(readsReport()).every((r) => r.readsAlone === false));
});

test("v0.2.10: the Mutations table shows a row the reads rate alone like a rated row: its words and bar, 'reads only' for its accuracy, the engine's sentence on hover, no cut-off call, no abstain chip", async () => {
  const markup = await render("Mutations", { report: aloneReport([lrow("FLT3_ITD", "present", 0.91), ALONE_CBL, ALONE_SMC1A, weakRow("SETBP1")], ALONE_BOTH), showAll: true });
  const rowOf = (gene) => text("<tr" + (markup.split("<tr").find((s) => s.includes(`<b>${gene}</b>`)) || ""));
  assert.match(rowOf("CBL"), /reads show it .*possible .*49%.*reads only/);
  assert.match(rowOf("SMC1A"), /reads do not .*unlikely .*1%.*reads only/);
  assert.doesNotMatch(rowOf("CBL") + rowOf("SMC1A"), /abstain|not rated|internal only|CV 0\.33|Ext /);
  assert.match(rowOf("SETBP1"), /not rated .*abstain/);                                  // the weak model with no reads behind it keeps its chip
  assert.doesNotMatch(rowOf("FLT3"), /reads only/);
  assert.equal((markup.match(/>reads only</g) || []).length, 2);
  // the hover is the engine's own sentence, with the likelihood first; the model's cut-off call is not given for a row the model did not rate
  assert.match(markup, /Likelihood 49%\. Chance this is mutated, from the patient&#x27;s RNA reads alone: 30 of 100 RNA reads show the change \(chr11:119278000 C&gt;T nonsense Q10\*, 30\.0%\)\. The expression model cannot rate this gene; 1\.8% of the BeatAML patients carry it, and from the reads alone the likelihood is shown as at most 49% \(39% for a missense or in-frame change alone\)\./);
  assert.equal((markup.match(/Model cut-off call/g) || []).length, 1);                  // the FLT3 ITD row only
  assert.equal((markup.match(/>abstain</g) || []).length, 1);                           // the unrated weak model only
  // the chip says what the reads found; there is no expression-alone likelihood to add to it
  assert.match(markup, /title="30 of 100 RNA reads show the change \(chr11:119278000 C&gt;T nonsense Q10\*, 30\.0%\)\."/);
  assert.doesNotMatch(markup, /Expression alone gave/);
  // without Show all, the table lists it from 20% up, and a row under 20% waits
  const short = await render("Mutations", { report: aloneReport([lrow("FLT3_ITD", "present", 0.91), ALONE_CBL, ALONE_SMC1A, weakRow("SETBP1")], ALONE_BOTH) });
  assert.match(short, /<b>CBL<\/b>/);
  assert.doesNotMatch(short, /<b>SMC1A<\/b>/);
  assert.match(text(short), /Show all 4 categories/);
});

test("v0.2.10: a row the reads rate alone shows the AUROC of the reads alone with its range and the carriers behind it; a row the model rates keeps 'with reads'; no row shows the wrong one", async () => {
  const modelRow = lrow("KRAS_G12", "present", 0.5, { read_evidence: { status: "positive", support: "strong", source: "hotspot", log_likelihood_ratio: 2, sentence: "20 of 80 RNA reads show the change", auroc_with_reads: 0.9 } });
  const stray = { ...ALONE_SMC1A, mutation: "STRAY", read_evidence: { ...ALONE_SMC1A.read_evidence, reads_alone: undefined, auroc_with_reads: 0.77 } };      // an expression-and-reads AUROC on a row the model does not rate
  const stale = { ...UNRATED_SMC1A, mutation: "STALE", read_evidence: { ...UNRATED_SMC1A.read_evidence, reads_alone: READS_ALONE_SMC1A } };      // a row the reads could not rate that still carries the figures of the reads alone
  const markup = await render("Mutations", { report: aloneReport([modelRow, ALONE_CBL, ALONE_SMC1A, stray, stale], ALONE_BOTH), showAll: true });
  const raw = (gene) => "<tr" + (markup.split("<tr").find((s) => s.includes(`<b>${gene}</b>`)) || "");
  const hover = (gene) => (raw(gene).match(/data-reads-alone-chip="[^"]*" title="([^"]*)"/) || [])[1];
  assert.match(text(raw("CBL")), /reads only.*reads alone CV 0\.84 \(0\.44 to 0\.99\)/);
  assert.match(text(raw("SMC1A")), /reads only.*reads alone CV 0\.98 \(0\.97 to 0\.99\)/);
  assert.match(text(raw("KRAS")), /with reads CV 0\.90/);                                              // a row the model rates keeps the chip of expression and reads together
  assert.doesNotMatch(text(raw("KRAS")), /reads alone/);
  assert.doesNotMatch(text(raw("CBL") + raw("SMC1A") + raw("STRAY")), /with reads CV/);               // no row rated by the reads alone says "with reads", stray AUROC or not
  assert.doesNotMatch(text(raw("STRAY")), /reads alone CV/);                                          // and without the engine's reads-alone figures there is no chip
  assert.match(markup, /<b>STALE<\/b>/);                                                               // a row with no likelihood is listed, and shows no chip however the figures got there
  assert.doesNotMatch(text(raw("STALE")), /reads alone CV/);
  assert.doesNotMatch(raw("STALE"), /data-reads-alone-chip/);
  assert.match(hover("CBL"), /^Cross-validated on BeatAML specimens with RNA reads: how well the reads alone tell the carriers of this mutation from the others on 7 carrier specimens from 5 donors; the expression model is not used for this gene\. The range is the 95% range over donor-bootstrap resamples\. The range reaches 0\.5, which is chance: the evidence for this gene is thin\.$/);
  assert.match(hover("SMC1A"), /on 7 carrier specimens from 7 donors; the expression model is not used for this gene\. The range is the 95% range over donor-bootstrap resamples\.$/);
  assert.doesNotMatch(hover("SMC1A"), /chance/);                                                       // a range that stays well above 0.5 says nothing of the kind
  // a row the reads could not rate has no likelihood to back with an AUROC, and a report with the old shape has no chip to show
  const unrated = await render("Mutations", { report: aloneReport([UNRATED_SMC1A, { ...ALONE_CBL, read_evidence: { ...ALONE_CBL.read_evidence, reads_alone: undefined, auroc_with_reads: 0.841 } }], ALONE_BOTH), showAll: true });
  assert.doesNotMatch(unrated, /reads alone CV|with reads CV|data-reads-alone-chip/);
  const rows = R.mutationRows(aloneReport([modelRow, ALONE_CBL, stray, UNRATED_SMC1A, stale], ALONE_BOTH));
  const by = Object.fromEntries(rows.map((r) => [r.category, r]));
  assert.deepEqual(by.CBL.readsAloneAuroc, { auroc: 0.8409, ci95: [0.4382, 0.99], carrierSpecimens: 7, carrierDonors: 5 });
  assert.equal(by.CBL.readsAuroc, null);
  assert.equal(by.STRAY.readsAuroc, null);
  assert.equal(by.STRAY.readsAloneAuroc, null);
  assert.equal(by.KRAS_G12.readsAuroc, 0.9);
  assert.equal(by.KRAS_G12.readsAloneAuroc, null);
  assert.equal(by.SMC1A.readsAuroc, null);                                                             // the unrated row: neither
  assert.equal(by.SMC1A.readsAloneAuroc, null);
  assert.equal(by.STALE.readsAloneAuroc, null);                                                        // a row the reads did not rate gets no AUROC of the reads alone, whatever figures it carries
  assert.equal(by.STALE.readsAuroc, null);
});

test("v0.2.10: the chip says chance when the range reaches 0.5 and not before, counts one specimen or one donor in the singular, and shows no range when there is none", async () => {
  const withBlock = (ci95, carrier_specimens = 7, carrier_donors = 5) => ({ ...ALONE_CBL, read_evidence: { ...ALONE_CBL.read_evidence, reads_alone: { auroc: 0.7, ci95, carrier_specimens, carrier_donors } } });
  const chipOf = async (row) => {
    const markup = await render("Mutations", { report: aloneReport([row], ALONE_BOTH), showAll: true });
    return { words: text(markup), hover: (markup.match(/data-reads-alone-chip="[^"]*" title="([^"]*)"/) || [])[1] };
  };
  for (const [ci95, chance] of [[[0.3, 0.9], true], [[0.5, 0.9], true], [[0.51, 0.9], false], [[0.7, 0.9], false]]) {
    const { words, hover } = await chipOf(withBlock(ci95));
    assert.ok(typeof hover === "string", `range ${JSON.stringify(ci95)}: the chip is shown`);
    assert.equal(/The range reaches 0\.5, which is chance: the evidence for this gene is thin\./.test(hover), chance, `range ${JSON.stringify(ci95)}`);
    assert.match(words, new RegExp(`reads alone CV 0\\.70 \\(${ci95[0].toFixed(2).replace(".", "\\.")} to 0\\.90\\)`));
  }
  assert.match((await chipOf(withBlock([0.6, 0.9], 1, 1))).hover, /others on 1 carrier specimen from 1 donor; the expression model is not used/);
  assert.match((await chipOf(withBlock([0.6, 0.9], 2, 1))).hover, /others on 2 carrier specimens from 1 donor; /);
  assert.match((await chipOf(withBlock([0.6, 0.9], 1, 2))).hover, /others on 1 carrier specimen from 2 donors; /);
  assert.match((await chipOf(withBlock([0.6, 0.9], 3, null))).hover, /others on 3 carrier specimens; the expression model/);          // the donors are not said when the engine does not say them
  assert.match((await chipOf(withBlock([0.6, 0.9], null, null))).hover, /from the others; the expression model is not used/);        // nor is anything behind it
  const none = await chipOf(withBlock(null));
  assert.match(none.words, /reads alone CV 0\.70(?! \()/);                                              // no range, no brackets
  assert.doesNotMatch(none.hover, /95% range|reaches 0\.5/);
});

test("v0.2.10: readsAloneOf reads the AUROC of the reads alone and refuses what is malformed", () => {
  assert.deepEqual(R.readsAloneOf({ reads_alone: READS_ALONE_CBL }), { auroc: 0.8409, ci95: [0.4382, 0.99], carrierSpecimens: 7, carrierDonors: 5 });
  assert.deepEqual(R.readsAloneOf({ reads_alone: { auroc: 0.9 } }), { auroc: 0.9, ci95: null, carrierSpecimens: null, carrierDonors: null });
  for (const odd of [undefined, null, "x", {}, { reads_alone: null }, { reads_alone: "x" }, { reads_alone: { auroc: "0.9" } }, { reads_alone: { auroc: NaN } }, { reads_alone: { ci95: [0.1, 0.9] } }]) {
    assert.equal(R.readsAloneOf(odd), null, JSON.stringify(odd));
  }
  for (const ci95 of [[0.5], [0.5, 0.9, 1], ["a", 1], [null, 1], [0.5, null], [0.5, "b"], [0.5, NaN], "0.5 to 1"]) assert.equal(R.readsAloneOf({ reads_alone: { auroc: 0.9, ci95 } }).ci95, null, JSON.stringify(ci95));
});

test("v0.2.10: a likelihood from the reads alone under 1% reads 'under 1%' and every other likelihood is printed as it was", async () => {
  assert.equal(R.pctReads(0.0013, true), "under 1%");
  assert.equal(R.pctReads(0.0099, true), "under 1%");
  assert.equal(R.pctReads(0, true), "under 1%");
  assert.equal(R.pctReads(0.01, true), "1%");
  assert.equal(R.pctReads(0.0124, true), "1%");
  assert.equal(R.pctReads(0.0013), "0%");                                                              // a likelihood from expression keeps its figure
  assert.equal(R.pctReads(0.0013, false), "0%");
  assert.equal(R.pctReads(null, true), "–");
  const markup = await render("Mutations", { report: aloneReport([ALONE_SMC1A_CLEAN, lrow("KRAS_G12", "present", 0.004), ALONE_CBL], ALONE_BOTH), showAll: true });
  const raw = (gene) => "<tr" + (markup.split("<tr").find((s) => s.includes(`<b>${gene}</b>`)) || "");
  assert.match(text(raw("SMC1A")), /unlikely .*under 1%.*reads only/);
  assert.match(raw("SMC1A"), /title="Likelihood under 1%\. Chance this is mutated, from the patient&#x27;s RNA reads alone: RNA reads cover the gene/);
  assert.match(text(raw("KRAS")), /unlikely .*0%/);
  assert.doesNotMatch(text(raw("KRAS")), /under 1%/);
  assert.match(text(raw("CBL")), /possible .*49%/);
  const plain = await render("Mutations", { report: aloneReport([ALONE_SMC1A], ALONE_BOTH), showAll: true });                  // 1.2% stays 1%
  assert.match(text(plain), /unlikely .*1%.*reads only/);
  assert.doesNotMatch(text(plain), /under 1%/);
  const drug = text(await render("Treatment", { report: v2({ drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Venetoclax", utility: 0.2, prob_sensitive: 0.004 }] } } }) }));
  assert.match(drug, /Venetoclax.*0%/);                                                                // a bar that is not told it shows reads alone prints its figure as it always did
  assert.doesNotMatch(drug, /under 1%/);
});

test("v0.2.10: the sentence under the measured table says where the reads are used, from the counts, in every case", () => {
  const b = (o) => ({ categories: 44, categories_with_reads: 43, reads_alone: ["CBL", "SMC1A"], ...o });
  const from = "from the reads alone, which the expression model cannot rate";
  assert.equal(R.readsUsedSentence(b()), `The reads refine the likelihood of 41 of the 44 categories checked and rate CBL and SMC1A ${from}; the other category has too few carriers; no category was left out for looking worse.`);
  assert.equal(R.readsUsedSentence(b({ categories_with_reads: 41 })), `The reads refine the likelihood of 39 of the 44 categories checked and rate CBL and SMC1A ${from}; the other 3 categories have too few carriers; no category was left out for looking worse.`);
  assert.equal(R.readsUsedSentence(b({ categories_with_reads: 44 })), `The reads refine the likelihood of 42 of the 44 categories checked and rate CBL and SMC1A ${from}; no category was left out for looking worse.`);     // none left over: nothing said of it
  assert.equal(R.readsUsedSentence(b({ reads_alone: ["CBL"] })), `The reads refine the likelihood of 42 of the 44 categories checked and rate CBL ${from}; the other category has too few carriers; no category was left out for looking worse.`);
  for (const none of [[], undefined, null, "CBL"]) {                                                     // no category rated alone, or a record that does not say
    assert.equal(R.readsUsedSentence(b({ reads_alone: none })), "The reads refine the likelihood of 43 of the 44 categories checked; the other category has too few carriers; no category was left out for looking worse.", JSON.stringify(none));
  }
  assert.match(R.readsUsedSentence(b({ reads_alone: ["FLT3_ITD", "FLT3_other_TKD_or_JM"] })), /rate FLT3 from the reads alone/);                  // a gene with two categories is named once
  assert.equal(R.andList(["A", "B", "C"]), "A, B and C");
  assert.equal(R.andList(["A", "B"]), "A and B");
  assert.equal(R.andList(["A"]), "A");
  assert.equal(R.andList([]), "");
});

test("v0.2.10: the note says what a missense or in-frame change alone is held to, when that is lower than the cap of the reads alone", async () => {
  const note = async (scan) => text(await render("Mutations", { report: aloneReport([lrow("FLT3_ITD", "present", 0.91)], { reads_alone: { rated: ["CBL", "SMC1A"], ceiling: 0.49 }, ...(scan ? { missense: scan } : {}) }) }));
  assert.match(await note({ scanned: true, found: [], ceiling: 0.39 }), /the likelihood is shown as at most 49% \(39% for a missense or in-frame change alone\), short of likely, and those sections leave them out\./);
  assert.doesNotMatch(await note({ scanned: true, found: [], ceiling: 0.49 }), /for a missense or in-frame change alone\), short of likely/);
  assert.doesNotMatch(await note({ scanned: true, found: [], ceiling: 0.6 }), /for a missense or in-frame change alone\), short of likely/);
  assert.match(await note({ scanned: true, found: [], ceiling: 0.6 }), /at most 49%, short of likely/);
  assert.match(await note(undefined), /at most 49%, short of likely/);                                  // no scan: one cap
  assert.doesNotMatch(await note({ scanned: false, found: [], ceiling: 0.39 }), /for a missense or in-frame change alone\), short of likely/);
});

test("v0.2.10: the note names the genes the reads rate alone and what that means for the other sections; it says nothing when none was rated alone or the figures are malformed", async () => {
  const note = async (alone) => text(await render("Mutations", { report: aloneReport([lrow("FLT3_ITD", "present", 0.91)], alone === undefined ? {} : { reads_alone: alone }) }));
  assert.match(await note({ rated: ["CBL", "SMC1A"], ceiling: 0.49 }), /The treatment, drug-response and survival sections use these likelihoods too, so they can differ from a run without reads; their accuracy records were measured without reads\. CBL and SMC1A cannot be rated from expression \(their expression models are too weak\), so the reads alone rate them, starting from the share of BeatAML patients who carry the mutation; the likelihood is shown as at most 49%, short of likely, and those sections leave them out\./);
  assert.match(await note({ rated: ["SMC1A"], ceiling: 0.49 }), /SMC1A cannot be rated from expression \(its expression model is too weak\), so the reads alone rate it, starting from the share of BeatAML patients who carry the mutation; the likelihood is shown as at most 49%, short of likely, and those sections leave it out\./);
  assert.match(await note({ rated: ["CBL", "SMC1A", "FLT3_other_TKD_or_JM"], ceiling: 0.4 }), /CBL, SMC1A and FLT3 cannot be rated from expression \(their expression models are too weak\).*at most 40%/);
  const twice = await note({ rated: ["FLT3_ITD", "FLT3_other_TKD_or_JM"], ceiling: 0.49 });             // two categories of one gene: the gene is named once
  assert.match(twice, /FLT3 cannot be rated from expression \(their expression models are too weak\), so the reads alone rate them/);
  assert.doesNotMatch(twice, /FLT3 and FLT3/);
  for (const odd of [undefined, null, { rated: [], ceiling: 0.49 }, { rated: ["CBL"], ceiling: "x" }, { rated: ["CBL"] }, { rated: "CBL", ceiling: 0.49 }]) {
    assert.doesNotMatch(await note(odd), /cannot be rated from expression|reads alone rate/, JSON.stringify(odd));
  }
});

test("v0.2.10: the Summary counts a row the reads rate alone at its own likelihood: 49% is one possible mutation and never a likely one", () => {
  const line = (rows) => summaryFindings(modelReport({ mutation_predictions: rows, rna_reads: { available: true, profile: { validated: true }, categories_with_reads: 2, probabilities_changed: 2 } })).find((s) => /mutation/i.test(s) && !/Midostaurin|remission|Survival/i.test(s));
  assert.equal(line([ALONE_CBL]), "1 possible mutation (20% to 50% likelihood), none above 50%; treat as leads for sequencing.");
  assert.equal(line([ALONE_CBL, lrow("FLT3_ITD", "present", 0.91)]), "Likely mutation: FLT3 ITD (91%). Confirm by sequencing before acting.");
  assert.equal(line([ALONE_SMC1A]), "No mutation reached 20% likelihood from expression and RNA reads.");
  assert.equal(line([UNRATED_SMC1A]), "No mutation was called from expression and RNA reads.");
});
