import React, { useEffect, useState } from "react";
import { CREDITS, USE_STATEMENT } from "../lib/credits.js";

const api = window.mosaic;

export default function AboutView() {
  const [version, setVersion] = useState("");
  useEffect(() => { Promise.resolve(api.appInfo()).then((i) => setVersion((i && i.version) || "")).catch(() => {}); }, []);
  return (
    <div className="page about">
      <h1>About and data credits</h1>
      <div className="muted small">MOSAIC-AML desktop{version ? ` v${version}` : ""}</div>
      <section className="card">
        <h2>Use</h2>
        <p>{USE_STATEMENT}</p>
        <p className="muted small">Predicted mutations are hypotheses until sequenced.</p>
      </section>
      <section className="card">
        <h2>Data credits</h2>
        <p className="muted small">The models in this app use these public data sets for training, calibration or validation.</p>
        <ul className="credits">
          {CREDITS.map((c) => (
            <li key={c.name}>
              <b>{c.name}</b>
              <div className="muted small">{c.citation}{c.license ? `; ${c.license}` : ""}{c.where ? `; ${c.where}` : ""}</div>
            </li>
          ))}
        </ul>
      </section>
    </div>
  );
}
