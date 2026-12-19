import React from "react";

// One bad value in one report must not blank the whole window (sidebar included). The failing area shows a short message;
// "key" lets a parent reset it when the patient changes.
export default class ErrorBoundary extends React.Component {
  constructor(props) { super(props); this.state = { error: null }; }
  static getDerivedStateFromError(error) { return { error }; }
  componentDidCatch(error, info) { try { console.error("MOSAIC-AML screen error:", error, info && info.componentStack); } catch {} }
  render() {
    if (!this.state.error) return this.props.children;
    return (
      <div className="card failed" role="alert">
        <div>
          <b>{this.props.title || "This part of the screen could not be drawn."}</b>
          <div className="small muted">Something in the saved report was not in the expected form. The other patients and the rest of the app are not affected. Re-running the analysis usually fixes it.</div>
          <details className="fail-details"><summary>details</summary><pre>{String((this.state.error && this.state.error.message) || this.state.error)}</pre></details>
        </div>
      </div>
    );
  }
}
