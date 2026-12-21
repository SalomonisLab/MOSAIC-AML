import React, { useState } from "react";
import { pct, pctReads } from "../lib/report.js";

// Horizontal likelihood bar with a 50% and 90% tick; the number is always printed beside it. `alone`: the likelihood comes from the reads alone, and one under 1% reads "under 1%".
export function LikelihoodBar({ value, label, alone = false }) {
  if (value == null || !Number.isFinite(value)) return <span className="muted small">not calibrated</span>;
  const clamped = Math.min(100, Math.max(2, value * 100));
  return (
    <span className="lbar" title={label}>
      <span className="lbar-track"><span className="lbar-fill" style={{ width: `${clamped}%` }} />
        <span className="lbar-tick" style={{ left: "50%" }} /><span className="lbar-tick" style={{ left: "90%" }} /></span>
      <span className="lbar-num">{pctReads(value, alone)}</span>
    </span>
  );
}

// Survival estimate: points at 0, 1, 2, 5 years joined by a line, with hover readout.
export function SurvivalChart({ points, width = 520, height = 220 }) {
  const [hover, setHover] = useState(null);
  if (!points.length) return null;
  const L = 44, R = 16, T = 14, B = 34, W = width - L - R, H = height - T - B;
  const x = (y) => L + (y / 5) * W, y = (p) => T + (1 - p) * H;
  const d = points.map((p, i) => `${i ? "L" : "M"}${x(p.years)},${y(p.p)}`).join(" ");
  return (
    <svg className="chart" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="Estimated survival over 5 years">
      {[0, 0.25, 0.5, 0.75, 1].map((t) => (
        <g key={t}><line x1={L} x2={L + W} y1={y(t)} y2={y(t)} className="grid" />
          <text x={L - 8} y={y(t) + 4} textAnchor="end" className="axis">{pct(t)}</text></g>))}
      {[0, 1, 2, 3, 4, 5].map((t) => <text key={t} x={x(t)} y={T + H + 20} textAnchor="middle" className="axis">{t}y</text>)}
      <path d={d} className="line" />
      {points.map((p) => (
        <g key={p.years} onMouseEnter={() => setHover(p)} onMouseLeave={() => setHover(null)}>
          <circle cx={x(p.years)} cy={y(p.p)} r="5" className="dot" />
          <circle cx={x(p.years)} cy={y(p.p)} r="14" fill="transparent" />
        </g>))}
      {hover && (() => {
        const tipX = Math.min(x(hover.years) + 10, width - 150);
        const tipY = Math.max(4, y(hover.p) - 30);
        return (
          <g><rect x={tipX} y={tipY} width="138" height="24" rx="5" className="tip-bg" />
            <text x={tipX + 8} y={tipY + 16} className="tip-text">{hover.years} year{hover.years === 1 ? "" : "s"}: {pct(hover.p)} alive</text></g>
        );
      })()}
    </svg>
  );
}

// Horizontal bars for fractions (cell states), labels on the left, values on the right.
export function FractionBars({ items, max }) {
  const safeVal = (v) => (typeof v === "number" && Number.isFinite(v) && v >= 0 ? v : 0);
  const vals = items.map((i) => safeVal(i.value));
  const m = (typeof max === "number" && Number.isFinite(max) && max > 0) ? max : Math.max(...vals, 0.01);
  return (
    <div className="fbars">
      {items.map((i, idx) => {
        const v = vals[idx];
        return (
          <div className="fbar" key={i.label} title={`${i.label}: ${pct(v, 1)}`}>
            <span className="fbar-label">{i.label}</span>
            <span className="fbar-track"><span className="fbar-fill" style={{ width: `${Math.min(100, (v / m) * 100)}%` }} /></span>
            <span className="fbar-num">{pct(v, 1)}</span>
          </div>
        );
      })}
    </div>
  );
}
