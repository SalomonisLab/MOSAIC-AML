// What the installer must never carry, as plain importable functions (nothing runs when this file is imported):
//   - a developer's private path (a Windows or Unix user profile, a lab-cluster data mount) or an institutional host
//     name, in ANY shipped file: text or binary, UTF-8 or UTF-16, and inside zip / gzip / zlib containers (a .npz is a zip)
//   - an API key or secret token, in any file whatever its extension
// scripts/bundle-python.mjs calls sanitizeStagedTree() on the staged copy of the installer's mosaic/ folder, and
// test/bundle.test.mjs runs the same functions on planted canaries and on the real shipped set.
// A shipped file that has to keep a match is named in ALLOWED_PRIVATE_PATHS as an exact (file, matched string) pair with
// the reason. There are no folder, wildcard or pattern entries, and no allow-list for keys.
// A packed file the guard cannot open (bz2 / xz / zstd / 7z / rar, a zip member with another method or a password, packing
// more than 3 levels deep, more bytes than UNPACK_LIMITS) is an error, never a pass: none of those ship today.
import fs from "node:fs";
import path from "node:path";
import zlib from "node:zlib";

// ---------------------------------------------------------------------------------------------- private paths

// A user name inside a path: 1-64 characters of the kind account names use. Variable and format placeholders
// ({user}, %USERNAME%, $USER, %s) are included on purpose so that isPlaceholderName() can recognise them; "<user>"
// and "*" are not, so they never match at all.
const NAME_CH = "A-Za-z0-9_$%{}~@+";
const NAME = `[${NAME_CH}](?:[${NAME_CH}.\\-]{0,62}[${NAME_CH}])?`;
const USER = `(All Users|Default User|${NAME})`;
// "/home/" in https://example.com/home/page is a URL path, not a profile. Nothing else is excused: in a pickle or any other
// binary file a string follows a length byte, which can be any letter or digit, so "the previous character is a letter" proves nothing.
const NOT_URL_PATH = "(?<!://[A-Za-z0-9._~:@\\-]{1,255})";

// Names that are not a person: the profile folders every Windows / macOS machine has, and the words documents write
// where a user name goes. Anything else after C:\Users\ or /home/ is somebody's profile.
const PLACEHOLDER_NAMES = new Set([
  "public", "default", "default user", "all users", "shared",
  "user", "username", "you", "name", "me",
  "yourname", "your_name", "your-name", "youruser", "yourusername", "your_username", "your-username", "myname", "my_name", "my-name",
]);
export function isPlaceholderName(name) {
  const n = String(name).toLowerCase();
  return PLACEHOLDER_NAMES.has(n) || /^[{%$]/.test(n) || /^x+$/.test(n);   // {user} %USERNAME% $USER ${USER} %s xxx
}

const HOST_CH = /[A-Za-z0-9._-]/;
// A path separator, or a backslash written as an escape (a protocol-0 pickle stores C:\Users as C:\u005cUsers); the escapes
// come first so that \u005cPublic is read as a separator and the name Public, not as the name u005cPublic.
const SEP = String.raw`(?:\\u005c|\\x5c|[\\/])`;
// Each rule: id, regex (global), `user` = capture group that holds a user name (checked for placeholders), `extend` =
// grow the match to the whole host name around it. Rules listed first win when two match the same text.
export const PATH_RULES = Object.freeze([
  { id: "known-profile", re: new RegExp(String.raw`C:${SEP}+Users${SEP}+krog5w`, "gi") },
  { id: "known-archive", re: /\/data\/salomonis-archive/g },
  { id: "windows-profile", re: new RegExp(String.raw`[A-Za-z]:${SEP}+Users${SEP}+${USER}`, "gi"), user: 1 },
  { id: "posix-home", re: new RegExp(`${NOT_URL_PATH}/home/(${NAME})`, "g"), user: 1 },
  { id: "macos-users", re: new RegExp(`${NOT_URL_PATH}/Users/${USER}`, "g"), user: 1 },
  { id: "cluster-scratch", re: new RegExp(`${NOT_URL_PATH}/scratch/(${NAME})`, "g"), user: 1 },
  { id: "lab-data-mount", re: /\/data\/(?:[A-Za-z0-9_.-]*-archive|salomonis[A-Za-z0-9_-]*)/g },
  { id: "institutional-host", re: /chmcres|cchmc\.org/gi, extend: true },
  { id: "developer-account", re: /krog5w/gi },
]);

// Exact (file, matched string) pairs that may stay in the installer, each with the reason. `file` is the path inside
// the installer's mosaic/ folder (the same path as in the repository), `match` the string the rule found.
export const ALLOWED_PRIVATE_PATHS = Object.freeze([
  Object.freeze({
    file: "pipeline/amlmm/scrna.py",
    match: "/data/salomonis-archive",
    reason: "last-resort fallback for the cellHarmony marrow reference on the lab cluster; the copy shipped under engine-code/ is found first",
  }),
]);

// A malformed allow-list must never silently allow more than it says: entries are {file, match, reason} and nothing else,
// `file` is one file (no folder, no wildcard), `match` is compared as an exact string.
export function validateAllowList(allow) {
  if (!Array.isArray(allow)) throw new TypeError("the allow-list must be an array of {file, match, reason}");
  const seen = new Set();
  for (const e of allow) {
    const where = `allow-list entry ${JSON.stringify(e)}`;
    if (!e || typeof e !== "object") throw new TypeError(`${where} is not an object`);
    const extra = Object.keys(e).filter((k) => !["file", "match", "reason"].includes(k));
    if (extra.length) throw new TypeError(`${where} has ${extra.join(", ")}: only file, match and reason exist (no folder or pattern entries)`);
    for (const k of ["file", "match", "reason"]) if (typeof e[k] !== "string" || !e[k].trim()) throw new TypeError(`${where} has no ${k}`);
    if (/[*?[\]{}\\]/.test(e.file) || e.file.endsWith("/") || e.file.startsWith("/") || /(^|\/)\.\.?(\/|$)/.test(e.file)) {
      throw new TypeError(`${where}: file must be one repository-relative file path with forward slashes, not a folder or a pattern`);
    }
    if (/[\r\n]/.test(e.reason)) throw new TypeError(`${where}: the reason is one line`);
    const key = `${e.file}\0${e.match}`;
    if (seen.has(key)) throw new TypeError(`${where} is listed twice`);
    seen.add(key);
  }
}

// ----------------------------------------------------------------------------------------------- secret tokens

export const KEY_RULES = Object.freeze([
  { id: "sk-key", re: /\bsk-[A-Za-z0-9_-]{16,}/g },
  { id: "google-key", re: /\bAIza[0-9A-Za-z_-]{20,}/g },
  { id: "github-token", re: /\bgh[pousr]_[A-Za-z0-9]{20,}/g },
  { id: "github-fine-grained-token", re: /\bgithub_pat_[A-Za-z0-9_]{20,}/g },
  { id: "slack-token", re: /\bxox[abprs]-[A-Za-z0-9-]{10,}/g },
  { id: "aws-access-key-id", re: /\bAKIA[0-9A-Z]{16}\b/g },
  { id: "private-key-block", re: /-----BEGIN [A-Z ]*PRIVATE KEY-----/g },
]);
// A report never repeats a secret: three characters and the length are enough to find it.
const redact = (s) => `${s.slice(0, 3)}... (${s.length} characters)`;

// -------------------------------------------------------------------------------- reading files, binary and packed

export const SCAN_CHUNK = 32 * 1024 * 1024;
const CHUNK = SCAN_CHUNK, OVERLAP = 4096;                  // a long file is read in pieces that overlap, so no match is cut in two
const MAX_DEPTH = 3;                                       // containers inside containers
// What is unpacked from ONE shipped file at most: in one piece (a gzip stream, a zip member) and in all.
export const UNPACK_LIMITS = Object.freeze({ member: 256 << 20, total: 1 << 30 });
const newBudget = (limits) => { const l = { ...UNPACK_LIMITS, ...limits }; return { left: l.total, total: l.total, member: l.member }; };

// Thrown inside the readers; scanFiles adds the file name. A guard that quietly stops looking passes exactly what it cannot see.
class Unopenable extends Error {}
// Packed formats the guard cannot open (none ships today): a file that starts like one is refused, not passed unread.
const NOT_OPENED = [
  ["bzip2", /^BZh[1-9]1AY&SY/], ["xz", /^\xfd7zXZ\0/], ["zstd", /^\x28\xb5\x2f\xfd/], ["7z", /^7z\xbc\xaf\x27\x1c/], ["rar", /^Rar!\x1a\x07/],
];
const mib = (n) => `${Math.round(n / (1 << 20))} MiB`;

// Inflate one stream. Not really compressed, or damaged: null (the raw bytes were scanned anyway). Too big for the limits: an error.
function inflate(fn, raw, budget) {
  try {
    const data = fn(raw, { maxOutputLength: Math.max(1, Math.min(budget.left, budget.member)) });
    budget.left -= data.length;
    return data;
  } catch (e) {
    if (e.code === "ERR_BUFFER_TOO_LARGE") throw new Unopenable(`unpacks to more than the limits (${mib(budget.member)} in one piece, ${mib(budget.total)} in all)`);
    return null;
  }
}

function* chunked(buf) {
  for (let o = 0; o < buf.length; o += CHUNK) yield buf.toString("latin1", o, Math.min(buf.length, o + CHUNK + OVERLAP));
}
function withoutNul(buf) {                                // UTF-16 text is ASCII with a NUL between the letters
  const out = Buffer.allocUnsafe(buf.length);
  let n = 0;
  for (let i = 0; i < buf.length; i++) if (buf[i] !== 0) out[n++] = buf[i];
  return out.subarray(0, n);
}

// The members of a zip (a .npz is one), stored or deflated. Anything unreadable is skipped: the raw bytes were scanned anyway.
export function zipMembers(buf, budget = newBudget()) {
  const out = [];
  if (buf.length < 22 || (buf.readUInt32LE(0) !== 0x04034b50 && buf.readUInt32LE(0) !== 0x06054b50)) return out;
  const eocd = buf.lastIndexOf(Buffer.from([0x50, 0x4b, 0x05, 0x06]), buf.length - 22);
  if (eocd < 0) return out;
  let count = buf.readUInt16LE(eocd + 10), p = buf.readUInt32LE(eocd + 16);
  if (count === 0xffff || p === 0xffffffff) {             // zip64 end record
    const loc = eocd - 20;
    if (loc < 0 || buf.readUInt32LE(loc) !== 0x07064b50) return out;
    const z = Number(buf.readBigUInt64LE(loc + 8));
    if (buf.readUInt32LE(z) !== 0x06064b50) return out;
    count = Number(buf.readBigUInt64LE(z + 32)); p = Number(buf.readBigUInt64LE(z + 48));
  }
  for (let i = 0; i < count && p + 46 <= buf.length && buf.readUInt32LE(p) === 0x02014b50; i++) {
    const flags = buf.readUInt16LE(p + 8), method = buf.readUInt16LE(p + 10);
    let csize = buf.readUInt32LE(p + 20), usize = buf.readUInt32LE(p + 24), lho = buf.readUInt32LE(p + 42);
    const nlen = buf.readUInt16LE(p + 28), xlen = buf.readUInt16LE(p + 30), clen = buf.readUInt16LE(p + 32);
    for (let x = p + 46 + nlen, end = x + xlen; x + 4 <= end; x += 4 + buf.readUInt16LE(x + 2)) {
      if (buf.readUInt16LE(x) !== 1) continue;            // the zip64 extra field holds the 8-byte value of each field that says 0xffffffff
      let q = x + 4;
      if (usize === 0xffffffff) { usize = Number(buf.readBigUInt64LE(q)); q += 8; }
      if (csize === 0xffffffff) { csize = Number(buf.readBigUInt64LE(q)); q += 8; }
      if (lho === 0xffffffff) lho = Number(buf.readBigUInt64LE(q));
    }
    p += 46 + nlen + xlen + clen;
    if (flags & 1) throw new Unopenable("has a password-protected zip member");
    if (method !== 0 && method !== 8) throw new Unopenable(`has a zip member packed with method ${method}`);
    if (lho + 30 > buf.length || buf.readUInt32LE(lho) !== 0x04034b50) continue;   // no local header: a damaged archive
    const start = lho + 30 + buf.readUInt16LE(lho + 26) + buf.readUInt16LE(lho + 28);
    const raw = buf.subarray(start, start + csize);
    const data = method === 0 ? raw : inflate(zlib.inflateRawSync, raw, budget);      // a damaged member is skipped: the next one may be fine
    if (data) out.push(data);
  }
  return out;
}

function unpacked(buf, budget) {                          // what a gzip, zlib or zip file holds
  const head = buf.toString("latin1", 0, 10);
  for (const [name, re] of NOT_OPENED) if (re.test(head)) throw new Unopenable(`is a ${name} archive`);
  const out = [];
  let data = null;
  if (buf.length > 18 && buf[0] === 0x1f && buf[1] === 0x8b) data = inflate(zlib.gunzipSync, buf, budget);
  else if (buf.length > 6 && (buf[0] & 0x0f) === 8 && (buf[0] >> 4) < 8 && ((buf[0] << 8) | buf[1]) % 31 === 0) data = inflate(zlib.inflateSync, buf, budget);
  if (data) out.push(data);
  try { out.push(...zipMembers(buf, budget)); } catch (e) { if (e instanceof Unopenable) throw e; /* not really a zip */ }
  return out;
}

// Every string a file can hold a match in: the bytes as latin1, the same bytes without NULs (UTF-16 text), and the
// same two for whatever is packed inside.
function* views(buf, budget, depth = 0) {
  yield* chunked(buf);
  if (buf.includes(0)) yield* chunked(withoutNul(buf));
  const inner = unpacked(buf, budget);
  if (inner.length && depth >= MAX_DEPTH) throw new Unopenable(`is packed more than ${MAX_DEPTH} levels deep`);
  for (const d of inner) yield* views(d, budget, depth + 1);
}

// `input`: a folder (every file under it), or an array of files. An array item is a path, or {file, path} (read from
// `path`, reported as `file`), or {file, data} (content held in memory, a Buffer or a string). `root` makes relative
// path items resolve against it. The reported `file` always uses forward slashes.
const posix = (p) => p.replace(/\\/g, "/");
function* walk(dir, rel = "") {
  const entries = fs.readdirSync(path.join(dir, rel), { withFileTypes: true }).sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
  for (const e of entries) {
    const r = rel ? `${rel}/${e.name}` : e.name;
    // the staged copy is made of real files; a link could hide a folder from this scan (or loop it for ever), so it is an error
    if (e.isSymbolicLink()) throw new Error(`${r} is a symbolic link or junction: the guard reads real files only`);
    if (e.isDirectory()) yield* walk(dir, r);
    else if (e.isFile()) yield r;
  }
}
function* eachFile(input, root) {
  if (typeof input === "string") {
    const abs = path.resolve(root || ".", input);
    if (fs.statSync(abs).isDirectory()) { for (const rel of walk(abs)) yield { file: rel, get: () => fs.readFileSync(path.join(abs, rel)) }; }
    else yield { file: path.basename(abs), get: () => fs.readFileSync(abs) };
    return;
  }
  for (const item of input) {
    if (typeof item === "string") {
      const abs = path.resolve(root || ".", item);
      yield { file: posix(root ? path.relative(root, abs) : item), get: () => fs.readFileSync(abs) };
    } else if (item.data !== undefined) {
      yield { file: posix(item.file), get: () => (Buffer.isBuffer(item.data) ? item.data : Buffer.from(item.data, "utf8")) };
    } else {
      const abs = path.resolve(root || ".", item.path);
      yield { file: posix(item.file), get: () => fs.readFileSync(abs) };
    }
  }
}

function scanFiles(input, root, limits, matchesIn) {
  const hits = [];
  for (const { file, get } of eachFile(input, root)) {
    const seen = new Set();
    try {
      for (const view of views(get(), newBudget(limits))) {
        for (const h of matchesIn(view)) {
          const key = `${h.rule}\0${h.match}`;
          if (!seen.has(key)) { seen.add(key); hits.push({ file, rule: h.rule, match: h.match }); }
        }
      }
    } catch (e) {
      if (e instanceof Unopenable) throw new Error(`${file} ${e.message}. The guard opens gzip, zlib and zip (stored or deflated) only, so it cannot read all of this file and stops the build rather than pass it (scripts/private-paths.mjs).`);
      throw e;
    }
  }
  return hits;
}

function pathMatches(text) {
  const raw = [];
  PATH_RULES.forEach((rule, order) => {
    for (const m of text.matchAll(rule.re)) {
      let start = m.index, end = m.index + m[0].length;
      if (rule.extend) {                                  // the whole host name, e.g. gw01.chmcres.cchmc.org
        for (let n = 0; n < 255 && start > 0 && HOST_CH.test(text[start - 1]); n++) start--;
        for (let n = 0; n < 255 && end < text.length && HOST_CH.test(text[end]); n++) end++;
        while (start < end && /[._-]/.test(text[start])) start++;
        while (end > start && /[._-]/.test(text[end - 1])) end--;
      }
      raw.push({ rule: rule.id, match: text.slice(start, end), start, end, order, placeholder: rule.user ? isPlaceholderName(m[rule.user]) : false });
    }
  });
  raw.sort((a, b) => a.start - b.start || b.end - a.end || a.order - b.order);
  const out = [];
  let upTo = -1;
  for (const h of raw) {                                  // one finding per piece of text: the first rule that covers it
    if (h.start < upTo) continue;
    upTo = h.end;
    if (!h.placeholder) out.push(h);
  }
  return out;
}

// Every private path / host in `input`, each marked with the allow-list entry that covers it (or null).
export function scanPrivatePaths(input, { allow = [], root, limits } = {}) {
  validateAllowList(allow);
  const byPair = new Map(allow.map((e) => [`${e.file}\0${e.match}`, e]));
  return scanFiles(input, root, limits, pathMatches).map((h) => ({ ...h, allowed: byPair.get(`${h.file}\0${h.match}`) || null }));
}

// The findings that are NOT allow-listed: [{file, rule, match}]. Empty means the files are clean.
export function findPrivatePathHits(input, { allow = [], root, limits } = {}) {
  return scanPrivatePaths(input, { allow, root, limits }).filter((h) => !h.allowed).map(({ file, rule, match }) => ({ file, rule, match }));
}

// Key-like strings in any file: [{file, rule, match}] where `match` is shortened (a report must not repeat a secret).
export function findKeyLikeStrings(input, { root, limits } = {}) {
  return scanFiles(input, root, limits, function* (text) {
    for (const rule of KEY_RULES) for (const m of text.matchAll(rule.re)) yield { rule: rule.id, match: redact(m[0]) };
  });
}

export const describeHits = (hits) => hits.map((h) => `${h.file}: ${JSON.stringify(h.match)} (${h.rule})`).join("; ");

// ------------------------------------------------------------------------------------ the staged copy of llm.py

// pipeline/amlmm/llm.py reads a gateway key and an on-network gateway host from constants at the top of the file. The
// desktop engine always runs with --no-llm (nothing about a patient leaves the machine), so the copy that goes into
// the installer has neither: both constants are empty. Importing it still works; a client built from it has no URL
// (Request() raises ValueError, which every caller catches) and no key (LLMError).
export function stageLlmSource(text) {
  return text
    .replace(/^DEFAULT_API_KEY\b[^\r\n]*$/m, 'DEFAULT_API_KEY = ""  # desktop runs offline (--no-llm)')
    .replace(/^DEFAULT_BASE_URL\b[^\r\n]*$/m, 'DEFAULT_BASE_URL = ""  # desktop runs offline (--no-llm): no gateway host is shipped');
}

// The build's guard, run on the staged copy of the installer's mosaic/ folder: blank the gateway key and host in
// llm.py, fail on any key-like string, fail on any private path or host that is not allow-listed. Returns one build-log
// note per allow-listed match that is still there.
export function sanitizeStagedTree(mo, { allow = ALLOWED_PRIVATE_PATHS } = {}) {
  if (fs.existsSync(path.join(mo, ".git")) || fs.existsSync(path.join(mo, "desktop", "package.json"))) {
    throw new Error(`refusing to rewrite ${mo}: it holds the sources, not the staged copy`);
  }
  const llm = path.join(mo, "pipeline", "amlmm", "llm.py");
  if (fs.existsSync(llm)) fs.writeFileSync(llm, stageLlmSource(fs.readFileSync(llm, "utf8")));

  const keys = findKeyLikeStrings(mo);
  if (keys.length) throw new Error(`key-like string found in ${keys.map((h) => `${h.file} (${h.rule}, ${h.match})`).join(", ")}; not bundling`);

  const found = scanPrivatePaths(mo, { allow });
  const bad = found.filter((h) => !h.allowed);
  if (bad.length) {
    throw new Error(`these shipped files carry a private path, user profile or institutional host that is not allow-listed in `
      + `scripts/private-paths.mjs: ${describeHits(bad)}; remove it from the bundle or fix the file`);
  }
  return found.map((h) => `note: ${h.file} still carries ${JSON.stringify(h.match)}: ${h.allowed.reason}`);
}
