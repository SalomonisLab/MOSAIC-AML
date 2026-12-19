// Renders the real React components to static HTML inside node:test, so a test can read what a screen would show.
// Bundles src/ with the esbuild that ships with vite (no new dependency); React and react-dom/server are bundled with
// the components so there is only one copy of React.
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";
import { build } from "esbuild";

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, "..");
const require = createRequire(import.meta.url);
let cached = null;

export async function loadUi() {
  if (cached) return cached;
  // The views read window.mosaic once at import time; the stub is never called because effects do not run in a static render.
  globalThis.window = globalThis.window || { mosaic: {}, location: { hash: "" }, addEventListener() {}, removeEventListener() {} };
  const entry = [
    'export { createElement } from "react";',
    'export { renderToStaticMarkup } from "react-dom/server";',
    'export * from "./sections/Sections.jsx";',
    'export * from "./components/ReportMeta.jsx";',
    'export * from "./components/RerunBanner.jsx";',
    'export { default as PatientList } from "./views/PatientList.jsx";',
    'export { default as AboutView } from "./views/AboutView.jsx";',
    'export { default as Logo } from "./components/Logo.jsx";',
    'export { default as App } from "./App.jsx";',
    'export { PrintDocument, isUsableReport, loadPrintData, setPrintReady } from "./views/PrintReport.jsx";',
  ].join("\n");
  const out = await build({
    stdin: { contents: entry, resolveDir: path.join(root, "src"), sourcefile: "ui-entry.js", loader: "js" },
    bundle: true, write: false, format: "cjs", platform: "node", logLevel: "silent",
    define: { "process.env.NODE_ENV": '"production"' },
    absWorkingDir: root,
  });
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "mosaic-ui-test-"));
  const file = path.join(dir, "ui.cjs");
  fs.writeFileSync(file, out.outputFiles[0].text);
  try { cached = require(file); } finally { fs.rmSync(dir, { recursive: true, force: true }); }
  return cached;
}

// Text of a rendered element tree: tags removed, entities decoded just enough to match plain-language assertions.
export function html(ui, element) {
  return ui.renderToStaticMarkup(element);
}
export const text = (markup) => markup.replace(/<[^>]*>/g, " ").replace(/&amp;/g, "&").replace(/&#x27;/g, "'").replace(/&quot;/g, '"').replace(/\s+/g, " ");
