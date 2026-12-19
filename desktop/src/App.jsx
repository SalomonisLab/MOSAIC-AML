import React, { useCallback, useEffect, useState } from "react";
import { Plus, FolderOpen, BookOpen } from "lucide-react";
import PatientList from "./views/PatientList.jsx";
import AddPatient from "./views/AddPatient.jsx";
import PatientPage from "./views/PatientPage.jsx";
import ErrorBoundary from "./components/ErrorBoundary.jsx";
import Logo from "./components/Logo.jsx";
import PrintReport from "./views/PrintReport.jsx";
import AboutView from "./views/AboutView.jsx";
import { RerunBanner } from "./components/RerunBanner.jsx";

const api = window.mosaic;
const DISMISS_KEY = "mosaic.rerunDismissed";   // holds the app version for which "Not now" was chosen
const readDismissed = () => { try { return window.localStorage.getItem(DISMISS_KEY) || ""; } catch { return ""; } };
const writeDismissed = (v) => { try { if (v) window.localStorage.setItem(DISMISS_KEY, v); else window.localStorage.removeItem(DISMISS_KEY); } catch { /* storage unavailable: the offer just comes back next time */ } };

function useHash() {
  const [hash, setHash] = useState(window.location.hash.replace(/^#/, "") || "/");
  useEffect(() => {
    const h = () => setHash(window.location.hash.replace(/^#/, "") || "/");
    window.addEventListener("hashchange", h);
    return () => window.removeEventListener("hashchange", h);
  }, []);
  return hash;
}

export const go = (path) => { window.location.hash = path; };

export default function App() {
  const hash = useHash();
  const [patients, setPatients] = useState([]);
  const [adding, setAdding] = useState(false);
  const [live, setLive] = useState({});              // id -> latest job event
  const [plan, setPlan] = useState(null);            // which patients an older version made, and which of those can be re-run now
  const [rerun, setRerun] = useState(null);          // the re-run queue: {running,total,finished,failed,current,stopped,remaining}
  const [acknowledged, setAcknowledged] = useState(true);
  const [dismissed, setDismissed] = useState(() => readDismissed());

  const refresh = useCallback(async () => {
    setPatients(await api.listPatients());
    try { setPlan(await api.rerunPlan()); } catch { setPlan(null); }
  }, []);
  useEffect(() => { refresh(); }, [refresh]);
  useEffect(() => { Promise.resolve(api.rerunState()).then((st) => { if (st) { setRerun(st); if (st.running) setAcknowledged(false); } }).catch(() => {}); }, []);
  useEffect(() => api.onJob((ev) => {
    setLive((m) => ({ ...m, [ev.id]: ev }));
    if (ev.state !== "running") refresh();
  }), [refresh]);
  useEffect(() => api.onRerun((st) => {
    setRerun(st);
    if (st.running) setAcknowledged(false); else refresh();
  }), [refresh]);

  const startRerun = useCallback(() => { setAcknowledged(false); api.rerunStart(); }, []);
  const dismissOffer = useCallback((version) => { writeDismissed(version); setDismissed(version); }, []);
  const reopenOffer = useCallback(() => { writeDismissed(""); setDismissed(""); }, []);
  const offerHidden = Boolean(plan && dismissed === plan.current);

  const print = hash.match(/^\/print\/([a-z0-9-]+)$/);
  if (print) return <PrintReport id={print[1]} />;

  const m = hash.match(/^\/patient\/([a-z0-9-]+)$/);
  const selected = m ? m[1] : null;
  const about = hash === "/about";

  return (
    <div className="shell">
      <aside className="sidebar">
        <div className="brand">
          <Logo />
          <div><div className="brand-name">MOSAIC-AML</div><div className="brand-sub">runs on this computer</div></div>
        </div>
        <button className="btn primary wide" onClick={() => setAdding(true)}><Plus size={16} /> Add patient</button>
        <PatientList patients={patients} live={live} selected={selected} />
        <div className="side-foot">
          <button className="btn ghost small" onClick={() => api.openDataDir()} title="Where reports are stored"><FolderOpen size={14} /> Data folder</button>
          <button className={`btn ghost small ${about ? "active" : ""}`} onClick={() => go("/about")} title="Data credits and what this app is for"><BookOpen size={14} /> About and data credits</button>
          {plan && plan.eligible.length > 0 && offerHidden && !(rerun && rerun.running) && (
            <button className="update-line rerun-link" onClick={reopenOffer} title="Some patients were analysed with an older version of this app">
              {plan.eligible.length} older report{plan.eligible.length > 1 ? "s" : ""} · re-run
            </button>
          )}
          <UpdateLine />
        </div>
      </aside>
      <main className="main">
        <RerunBanner plan={plan} state={rerun} patients={patients} dismissed={offerHidden} acknowledged={acknowledged}
          onStart={startRerun} onStop={() => api.rerunStop()} onDismiss={() => plan && dismissOffer(plan.current)} onAcknowledge={() => setAcknowledged(true)} />
        {about
          ? <AboutView />
          : selected
            ? <ErrorBoundary key={selected} title="This patient's page could not be drawn."><PatientPage id={selected} live={live[selected]} onChanged={refresh} plan={plan} /></ErrorBoundary>
            : <Home count={patients.length} onAdd={() => setAdding(true)} />}
      </main>
      {adding && <AddPatient onClose={() => setAdding(false)} onStarted={(id) => { setAdding(false); refresh(); go(`/patient/${id}`); }} />}
    </div>
  );
}

function Home({ count, onAdd }) {
  return (
    <div className="home">
      <h1>Run a patient through MOSAIC</h1>
      <p className="muted">Add a single-cell sample or a bulk RNA table. The analysis runs on this computer; no patient data is sent anywhere.</p>
      <ol className="steps">
        <li><b>Add the sample.</b> A 10x folder or <code>.h5</code>, an <code>.h5ad</code>, or a gene-by-value table.</li>
        <li><b>Add what you know</b> (optional): sequenced mutations, age, ELN risk.</li>
        <li><b>Read the report:</b> likely mutations, treatment options, survival, and the evidence behind each.</li>
      </ol>
      <button className="btn primary" onClick={onAdd}><Plus size={16} /> Add patient</button>
      {count > 0 && <p className="muted small">Or pick one of your {count} patient{count > 1 ? "s" : ""} on the left.</p>}
    </div>
  );
}

const UPDATE_TEXT = {
  idle: () => "", checking: () => "checking for updates…", current: () => "up to date", off: () => "updates off",
  available: (u) => u.message, waiting: (u) => u.message, downloading: (u) => u.message, installing: (u) => u.message,
  // The updater's own messages are whole sentences ("Could not reach GitHub ...", "The update download stopped ..."); only a raw
  // technical message (it starts in lower case) needs a few words in front of it.
  error: (u) => (/^[A-Z]/.test(String(u.message)) ? u.message : `update problem: ${u.message}`),
  failed: (u) => u.message,
};

function UpdateLine() {
  const [u, setU] = useState(null);
  useEffect(() => { api.updateState().then(setU); return api.onUpdate(setU); }, []);
  if (!u) return null;
  const text = (UPDATE_TEXT[u.status] || (() => ""))(u);
  return (
    <button className="update-line" onClick={() => api.checkUpdate()} title="Check GitHub for a newer version">
      v{u.version}{text ? ` · ${text}` : ""}
    </button>
  );
}
