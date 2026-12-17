import React from "react";
import { Loader2, AlertTriangle } from "lucide-react";
import { go } from "../App.jsx";
import { splitCategory, pct } from "../lib/report.js";

export default function PatientList({ patients, live, selected }) {
  if (!patients.length) return <div className="list-empty muted small">No patients yet.</div>;
  return (
    <nav className="plist" aria-label="Patients">
      {patients.map((p) => {
        const ev = live[p.id];
        const state = ev ? ev.state : p.state;
        const pctDone = ev && ev.pct != null ? ev.pct : p.pct;
        const h = p.headline;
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
                <span>
                  {h.emergencyApl
                    ? "APL emergency (PML::RARA)"
                    : h.gated
                      ? "healthy marrow (gated)"
                      : h.mutations && h.mutations.length
                        ? h.mutations.slice(0, 3).map((c) => splitCategory(c).gene).join(" · ")
                        : h.sequenced && h.sequenced.length
                          ? `sequenced: ${h.sequenced.slice(0, 3).join(" · ")}`
                          : "no mutation calls"}
                </span>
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
