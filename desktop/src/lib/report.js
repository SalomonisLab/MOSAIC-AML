// Pure helpers that turn a pipeline report (patient_report.json) into what the screens show.
// Every helper tolerates a missing section and returns an "unavailable" shape instead of throwing.

export const num = (v) => (typeof v === "number" && Number.isFinite(v) ? v : null);
export const pct = (v, d = 0) => (num(v) === null ? "–" : `${(v * 100).toFixed(d)}%`);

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
export function likelihoodLabel(r) {
  const p = strength(r);
  if (p === null) return { level: "unrated", text: "not calibrated" };
  if (p >= 0.9) return { level: "high", text: "very likely" };
  if (p >= 0.5) return { level: "medium", text: "likely" };
  if (p >= 0.2) return { level: "low", text: "possible" };
  return { level: "none", text: "unlikely" };
}

export function isWeakCall(r) {
  return Boolean(r && typeof r.confidence === "string" && r.confidence.startsWith("abstain"));
}

export function referenceMismatchOf(report) {
  const preds = (report && report.mutation_predictions) || [];
  const hit = preds.find((r) => r && r.reference_mismatch);
  return hit ? hit.reference_mismatch : null;
}

export function sequencingOf(report) {
  const s = report && report.sequencing_ingest;
  const emerg = Boolean(
    (s && (s.emergency_apl || (s.eln_2022_hint && s.eln_2022_hint.emergency)))
    || (report && report.consensus && report.consensus.emergency_alert)
  );
  if (!s && !emerg) return null;
  return {
    available: Boolean(s),
    vcf: s && s.vcf ? String(s.vcf) : null,
    maf: s && s.maf ? String(s.maf) : null,
    fusionsFile: s && s.fusions_file ? String(s.fusions_file) : null,
    variants: (s && Array.isArray(s.variants)) ? s.variants : [],
    fusions: (s && Array.isArray(s.fusions)) ? s.fusions : [],
    elnHint: (s && s.eln_2022_hint) ? s.eln_2022_hint : null,
    emergencyApl: emerg,
    emergencyAlert: (report && report.consensus && report.consensus.emergency_alert)
      || (emerg ? "CLINICAL EMERGENCY: PML::RARA fusion detected — initiate ATRA immediately and confirm by same-day FISH/RT-PCR." : null),
  };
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
  };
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
    return {
      category: r.mutation, gene, variant, call: r.call, present: r.call === "present",
      weak, confidentPresent: r.call === "present" && !weak,
      confidence: r.confidence || null,
      calibrated: strength(r), score: num(r.probability), threshold: num(r.threshold),
      auroc: num(r.external_auroc ?? r.external_gene_auroc ?? r.heldout_auc ?? r.cv_auroc),
      cvAuroc: num(r.cv_auroc),
      externalAuroc: num(r.external_auroc),
      externalGeneAuroc: num(r.external_gene_auroc),
      calibrationScope: r.calibration_scope || null,
      nTrain: r.n_pos_train ?? null,
      basis: r.calibration_basis || null, source: r.source || "", routed,
      supplied: r.supplied_truth === "present", likelihood: likelihoodLabel(r),
    };
  });
  const tier = (r) => (r.confidentPresent ? 2 : r.present ? 1 : 0);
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
    return {
      available: false,
      abstained: true,
      name: "non_intensive_cr",
      reason: (niEntry && niEntry.reason) ||
        "Non-intensive CR model abstained (insufficient multi-cohort reliability); refusing to substitute intensive 7+3 chemotherapy CR.",
    };
  }
  const preferred = avail.find((x) => /intensive_cr|^intensive$/i.test(String(x.name || ""))) || avail[0];
  if (preferred) {
    const others = avail.filter((x) => x !== preferred);
    const age = num((report && report.clinical_supplied && report.clinical_supplied.age) ?? null);
    const ageCaution = (!induction && age !== null && age >= 70 && /intensive/i.test(String(preferred.name || "")))
      ? `Patient is ${age} years old and induction intensity was not specified. This estimate applies ONLY to intensive 7+3 chemotherapy (and excludes age from the score); non-intensive / HMA+Venetoclax CR is abstained due to poor multi-cohort reliability.`
      : null;
    return { available: true, ...preferred, others, age_caution: ageCaution };
  }
  const refused = list.find((x) => x && x.available === false);
  const m2 = refused && /correlates ([\d.]+) .*limit ([\d.]+)/.exec(refused.reason || "");
  if (m2) return { available: false, reason: `This sample's expression profile differs too strongly from the remission model's training distribution (similarity ${m2[1]}; requires ${m2[2]}), so no estimate is given.` };
  return { available: false, reason: refused ? (refused.reason || "the remission model declined this sample")
    : "the universal clinical remission model did not run for this sample" };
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
  if (!d.available) return { available: false, reason: d.reason || "the drug-response model did not run for this sample" };
  const t = d.top_by_tier || {};
  const mechanismAvailable = d.mechanism_available !== undefined ? Boolean(d.mechanism_available)
    : (d.reference_bundle ? d.reference_bundle === "present" : null);
  return { available: true, approved: t.approved_AML || [], other: t.approved_other || [], trial: t.trial || [],
           research: t.research || [], caveat: d.caveat || "", note: d.note || "",
           modelBCalibrated: d.model_b_calibrated ?? null, modelBWarning: d.model_b_warning || null,
           mechanismAvailable, referenceBundle: d.reference_bundle || null };
}

export function summaryFindings(report) {
  const out = [];
  const seq = sequencingOf(report);
  if (seq && seq.emergencyApl) {
    out.push(seq.emergencyAlert);
  }
  const urgentConfirm = (report && report.consensus && report.consensus.urgent_confirm_alert) || (
    seq && Array.isArray(seq.fusions) && seq.fusions.some((f) => f && f.low_confidence_urgent_confirm) && !(seq && seq.emergencyApl)
      ? "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL."
      : null
  );
  if (urgentConfirm && !(seq && seq.emergencyApl)) {
    out.push(urgentConfirm);
  }
  const bf = bulkFusionsOf(report);
  if (bf && bf.suspectedApl && !(seq && seq.emergencyApl)) {
    const apl = bf.predictions.find((p) => p.fusion === "t15_17");
    out.push(`Suspected PML::RARA (t(15;17) APL) from bulk RNA signature${apl ? ` (${pct(apl.calibrated_probability)})` : ""} — order SAME-DAY FISH / RT-PCR (predicted from RNA, not sequenced).`);
  }
  const gate = report && report.control_gate;
  const hasSequencedFindings = Boolean(seq && (seq.variants.length || seq.fusions.length));
  const hasTextMutations = Boolean(report && report.ingest && Array.isArray(report.ingest.mutations_supplied) && report.ingest.mutations_supplied.length > 0);
  const forceAml = Boolean(report && report.clinical_supplied && report.clinical_supplied.force_aml);
  const modelsGated = Boolean(report && report.mutation_caller && report.mutation_caller.gated);
  if ((gate && gate.call === "control" && !hasSequencedFindings && !hasTextMutations && !forceAml) || (modelsGated && !forceAml)) {
    out.push("The healthy-vs-AML check calls this sample healthy marrow; AML-specific mutation, drug, remission, and survival models were suppressed. Verify the specimen before reading further.");
    if (gate && gate.chip_warning) out.push(String(gate.chip_warning));
    return out;
  }
  if (gate && gate.call === "control" && forceAml) {
    out.push("Control gate called this sample healthy marrow, but AML models were run because --force-aml was enabled.");
  }
  if (bf && bf.called.length) {
    const nonApl = bf.called.filter((p) => !(p.fusion === "t15_17" && bf.suspectedApl));
    if (nonApl.length) {
      out.push(`Predicted cytogenetic fusion signature: ${nonApl.map((p) => `${p.label} (${pct(p.calibrated_probability)})`).join(", ")} — confirm by FISH/karyotype.`);
    }
  }
  if (hasSequencedFindings) {
    const toks = [
      ...seq.variants.slice(0, 4).map((v) => `${v.token}${v.vaf != null ? ` (${pct(v.vaf)})` : ""}`),
      ...seq.fusions.slice(0, 2).map((f) => f.fusion),
    ];
    const elnStr = seq.elnHint && seq.elnHint.eln_2022 ? ` · ELN-2022: ${seq.elnHint.eln_2022}` : "";
    out.push(`Confirmed sequencing findings: ${toks.join(", ")}${elnStr}.`);
  }
  const allRows = mutationRows(report);
  const confident = allRows.filter((r) => r.confidentPresent);
  const weak = allRows.filter((r) => r.present && r.weak);
  const likely = confident.filter((r) => (r.calibrated ?? 0) >= 0.5);
  if (likely.length) {
    out.push(`Likely mutation${likely.length > 1 ? "s" : ""}: ${likely.slice(0, 3).map((r) => `${r.gene}${r.variant ? " " + r.variant : ""} (${pct(r.calibrated)})`).join(", ")}. Confirm by sequencing before acting.`);
  } else if (confident.length) {
    out.push(`${confident.length} mutation signal${confident.length > 1 ? "s" : ""} flagged, none above 50% likelihood; treat as leads for sequencing.`);
  } else if (weak.length) {
    out.push(`Only ${weak.length} weak (low-accuracy) mutation signal${weak.length > 1 ? "s" : ""} flagged; no confident expression-based call.`);
  } else {
    out.push("No mutation was called from expression.");
  }
  const mm = referenceMismatchOf(report);
  if (mm) out.push(`Out-of-distribution warning: sample expression differs strongly from the ${mm.reference || "reference"} cohort (mean |z| = ${mm.mean_abs_z}, expected ~${mm.expected}); treat call thresholds as unreliable.`);
  if (gate && gate.call === "indeterminate") out.push("The healthy-vs-AML check placed this sample in the indeterminate zone (could be low-blast disease, remission, or healthy marrow); confirm diagnosis clinically.");
  if (gate && gate.progenitor_enriched_warning) out.push("Warning: composition looks like sorted CD34+/progenitor cells rather than unsorted marrow.");
  const comp = compositionOf(report);
  if (comp && comp.subtype) out.push(`Cell makeup most resembles ${comp.subtype} AML (${pct(comp.probability)}; this classifier is right ${pct(comp.accuracy)} of the time on average).`);
  const rem = remission(report);
  if (rem.available) {
    const reg = /non[_-]?intensive/i.test(String(rem.name || "")) ? "non-intensive induction" : "intensive induction";
    out.push(`Estimated chance of complete remission after ${reg}: ${pct(rem.probability)}.`);
  }
  const s = (report && report.survival) || {};
  if (s.available && s.risk_group) {
    const two = num(s.survival_probability && s.survival_probability["2y"]);
    out.push(`Survival risk group: ${s.risk_group}${two !== null ? ` (estimated 2-year survival ${pct(two)})` : ""}.`);
  }
  const d = drugsOf(report);
  const safeApproved = (d.approved || []).filter((x) => !(x.contraindications && x.contraindications.length));
  if (out.length < 5 && d.available && safeApproved.length) {
    out.push(`Strongest predicted ex-vivo response among approved AML drugs: ${safeApproved[0].inhibitor}.`);
  }
  return out.slice(0, 5);
}
