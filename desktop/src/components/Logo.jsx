import React from "react";

// The MOSAIC-AML mark: the same picture as the app and installer icon (build/icon.png), drawn as SVG so it stays sharp at any
// size and needs no image file at run time. A 3 x 3 grid of tiles; the solid ones run corner to corner through the centre.
const SOLID = new Set(["0,0", "0,2", "1,1", "2,2"]);

export default function Logo({ size = 34, title }) {
  const tiles = [];
  for (let r = 0; r < 3; r++) {
    for (let c = 0; c < 3; c++) {
      tiles.push(<rect key={`${r},${c}`} x={80 + c * 124} y={80 + r * 124} width="105" height="105" rx="22"
        fill="#fff" fillOpacity={SOLID.has(`${r},${c}`) ? 0.98 : 0.36} />);
    }
  }
  return (
    <svg className="logo" data-logo viewBox="0 0 512 512" width={size} height={size} focusable="false"
      role={title ? "img" : undefined} aria-label={title || undefined} aria-hidden={title ? undefined : true}>
      <defs>
        <linearGradient id="mosaic-logo-gradient" gradientUnits="userSpaceOnUse" x1="16" y1="16" x2="496" y2="496">
          <stop offset="0" stopColor="#257de0" />
          <stop offset="1" stopColor="#6a4ce2" />
        </linearGradient>
      </defs>
      <rect x="16" y="16" width="480" height="480" rx="100" fill="url(#mosaic-logo-gradient)" />
      {tiles}
    </svg>
  );
}
