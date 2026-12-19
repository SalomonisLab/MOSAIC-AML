// After an update: offer to re-run the patients whose result an older version made, show the progress, and say what changed.
import React from "react";
import { RotateCcw, Loader2, CheckCircle2, AlertTriangle } from "lucide-react";

const plural = (n, one, many) => `${n} ${n === 1 ? one : many}`;
const v = (x) => (x ? `v${x}` : "an unrecorded version");

// "v0.2.0", "v0.2.0 and v0.1.2", "v0.2.0, v0.1.2 and an unrecorded version"
export function versionsText(list) {
  const seen = [];
  for (const p of list || []) if (!seen.includes(p.from || "")) seen.push(p.from || "");
  const names = seen.map((x) => v(x || null));
  if (names.length <= 1) return names[0] || "";
  return `${names.slice(0, -1).join(", ")} and ${names[names.length - 1]}`;
}

// plan: {current, eligible:[{id,name,from}], skipped:[{id,name,reason}]}; state: the queue ({running,total,finished,failed,current,stopped,remaining});
// patients: the list (to name the one running); acknowledged: the person already read the result of the last run.
export function RerunBanner({ plan, state, patients, dismissed, acknowledged, onStart, onStop, onDismiss, onAcknowledge }) {
  if (!plan || !plan.current) return null;
  const running = Boolean(state && state.running);
  if (running) {
    const nowName = ((patients || []).find((p) => p.id === state.current) || {}).name;
    const done = Math.min(state.finished, state.total);
    return (
      <div className="rerun-bar" role="status" data-rerun="running">
        <Loader2 size={17} className="spin" />
        <div className="rerun-text">
          <b>Re-running patients on v{plan.current}: {done} of {state.total} done.</b>
          {nowName && <span> Now: {nowName}.</span>}
          <div className="bar big"><span style={{ width: `${state.total ? Math.round((done / state.total) * 100) : 0}%` }} /></div>
        </div>
        <button className="btn small" onClick={onStop} title="The one running now finishes; the rest stay on the older version">Stop after this one</button>
      </div>
    );
  }
  // One patient re-run from its own page needs no banner (its page shows what changed, or why it did not); a list, or any failure, does.
  if (state && state.total > 0 && !acknowledged && (state.total > 1 || state.failed > 0)) {
    const ok = state.finished - state.failed;
    return (
      <div className="rerun-bar done" role="status" data-rerun="result">
        <CheckCircle2 size={17} />
        <div className="rerun-text">
          <b>Re-ran {plural(ok, "patient", "patients")} on v{plan.current}.</b>
          {state.failed > 0 && <span> {plural(state.failed, "patient", "patients")} could not be re-run and keep the earlier result.</span>}
          {state.stopped && state.remaining >= 0 && <span> Stopped early; the rest are still on the older version.</span>}
          <span> Open a patient to see what changed.</span>
        </div>
        <button className="btn small" onClick={onAcknowledge}>OK</button>
      </div>
    );
  }
  if (dismissed) return null;
  const n = plan.eligible.length, k = plan.skipped.length;
  if (!n && !k) return null;
  return (
    <div className="rerun-bar" role="status" data-rerun="offer">
      <RotateCcw size={17} />
      <div className="rerun-text">
        {n > 0 && (<>
          <b>{plural(n, "patient was", "patients were")} analysed with an older version ({versionsText(plan.eligible)}).</b>
          <span> Re-run {n === 1 ? "it" : "them"} on v{plan.current} so the report uses the current models and checks. The earlier result is kept for comparison.</span>
        </>)}
        {k > 0 && (
          <div className="small muted" data-rerun-skipped>
            {plural(k, "older report cannot", "older reports cannot")} be re-run: {plan.skipped.map((s) => `${s.name} (${s.reason})`).join("; ")}.
          </div>
        )}
      </div>
      {n > 0 && <button className="btn primary small" onClick={onStart}><RotateCcw size={14} /> Re-run {n === 1 ? "this patient" : `${n} patients`}</button>}
      <button className="btn small" onClick={onDismiss}>Not now</button>
    </div>
  );
}

// On a patient's page, after a re-run: what the new version says differently from the old one.
export function RerunChanges({ changes, meta, onHide }) {
  if (!changes) return null;
  const from = changes.from ? `v${changes.from}` : "the earlier version";
  return (
    <div className={`rerun-changes ${changes.same ? "same" : "changed"}`} data-rerun-changes>
      <div className="rerun-changes-head">
        <b>{changes.same ? `Same headline results as ${from}.` : `Re-run on v${changes.to || "the current version"}: ${plural(changes.items.length, "headline result is", "headline results are")} different from ${from}.`}</b>
        {onHide && <button className="btn ghost small" onClick={onHide}>Hide</button>}
      </div>
      {!changes.same && (
        <ul>
          {changes.items.map((it) => <li key={it.label}><b>{it.label}:</b> {it.before} <span aria-hidden="true">→</span><span className="sr-only"> changed to </span> {it.after}</li>)}
        </ul>
      )}
      {meta && meta.rerun && <div className="muted small">Re-run {meta.rerun.at ? new Date(meta.rerun.at).toLocaleString() : ""}. The result from {from} is kept in this patient's folder.</div>}
    </div>
  );
}

// On a patient's page when the last re-run did not finish.
export function RerunError({ meta, version }) {
  if (!meta || !meta.rerunError) return null;
  return (
    <div className="warn-box" role="alert" data-rerun-error>
      <AlertTriangle size={15} />
      <span><b>The re-run on {version ? `v${version}` : "the current version"} did not finish: {meta.rerunError}.</b> This page still shows the earlier result.</span>
    </div>
  );
}
