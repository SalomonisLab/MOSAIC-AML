// The only bridge between the page and the computer: a fixed list of calls.
const { contextBridge, ipcRenderer } = require("electron");

contextBridge.exposeInMainWorld("mosaic", {
  listPatients: () => ipcRenderer.invoke("patients:list"),
  getReport: (id) => ipcRenderer.invoke("patients:report", id),
  getMeta: (id) => ipcRenderer.invoke("patients:meta", id),
  addPatient: (fields) => ipcRenderer.invoke("patients:add", fields),
  retryPatient: (id, opts) => ipcRenderer.invoke("patients:retry", id, opts),
  deletePatient: (id) => ipcRenderer.invoke("patients:delete", id),
  pickInput: (kind) => ipcRenderer.invoke("dialog:pick", kind),
  bulkColumns: (filePath) => ipcRenderer.invoke("bulk:columns", filePath),
  exportPdf: (id) => ipcRenderer.invoke("pdf:export", id),
  appInfo: () => ipcRenderer.invoke("app:info"),
  openDataDir: () => ipcRenderer.invoke("app:openDataDir"),
  printReady: () => ipcRenderer.send("print:ready"),
  updateState: () => ipcRenderer.invoke("update:state"),
  checkUpdate: () => ipcRenderer.invoke("update:check"),
  onUpdate: (cb) => {
    const h = (_e, st) => cb(st);
    ipcRenderer.on("update", h);
    return () => ipcRenderer.removeListener("update", h);
  },
  onJob: (cb) => {
    const h = (_e, ev) => cb(ev);
    ipcRenderer.on("job", h);
    return () => ipcRenderer.removeListener("job", h);
  },
});
