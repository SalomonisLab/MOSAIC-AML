import React from "react";
import { Loader2, AlertTriangle } from "lucide-react";
import { go } from "../App.jsx";
import { headlineLabel, pct } from "../lib/report.js";

export default function PatientList({ patients, live, selected }) {
  if (!patients.length) return <div className="list-empty muted small">No patients yet.</div>;
  return (
    <nav className="plist" aria-label="Patients">
      {patients.map((p) => {
        const ev = live[p.id];
        const state = ev ? ev.state : p.state;
        const pctDone = ev && ev.pct != null ? ev.pct : p.pct;
        const h = p.headline;
        const label = headlineLabel(h);
        return (
          <button key={p.id} className={`pitem ${selected === p.id ? "active" : ""}`} onClick={() => go(`/patient/${p.id}`)}>
            <div className="pitem-top">
              <span className="pname">{p.name}</span>
              <span className="pkind">{p.kind === "sc" ? "single-cell" : "bulk"}</span>
            </div>
            {state === "running" && (
              <div className="pitem-run"><Loader2 size={13} className="spin" /> {(ev && ev.message) || p.message || "running"}
                <div className="bar"><span style={{ width: `${pctDone || 2}%` }} /></div></div>
            )}
            {state === "failed" && <div className="pitem-fail"><AlertTriangle size={13} /> failed</div>}
            {state === "done" && h && (
              <div className="pitem-head">
                <span className={label.tone ? `pitem-label ${label.tone}` : undefined}>{label.text}</span>
                {h.inputQc === "warn" && <span className="chip warn">input check warning</span>}
                {h.remission != null && <span className="chip">CR {pct(h.remission)}</span>}
                {h.risk && <span className={`chip risk-${h.risk}`}>{h.risk} risk</span>}
              </div>
            )}
          </button>
        );
      })}
    </nav>
  );
}
