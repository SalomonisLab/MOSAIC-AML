// Version strings as the app writes them ("0.2.1", "v0.2.1"). Pure Node, shared by the store and the re-run logic.

// "v0.2.1" / " 0.2.1 " / "0.2.1-beta" -> "0.2.1" (the first three numbers); anything else -> null.
function cleanVersion(v) {
  if (typeof v !== "string") return null;
  const m = v.trim().replace(/^v/i, "").match(/^(\d+)\.(\d+)\.(\d+)/);
  return m ? `${Number(m[1])}.${Number(m[2])}.${Number(m[3])}` : null;
}

// -1 / 0 / 1, or null when either side is not a version.
function compareVersions(a, b) {
  const x = cleanVersion(a), y = cleanVersion(b);
  if (!x || !y) return null;
  const p = x.split(".").map(Number), q = y.split(".").map(Number);
  for (let i = 0; i < 3; i++) if (p[i] !== q[i]) return p[i] < q[i] ? -1 : 1;
  return 0;
}

// The version that made a patient's result. The report is the truth (the engine stamps it into the file); the patient's own
// record is the fallback for a report that carries no stamp.
function versionOf(meta, report) {
  return cleanVersion(report && report.app_version) || cleanVersion(meta && meta.analyzedWith) || null;
}

module.exports = { cleanVersion, compareVersions, versionOf };
