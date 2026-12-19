// Data credits and the standing disclaimer. Only sources the project has named are listed; no other citations are invented.
// No licence is stated and no source is called "public": part of the BeatAML 2.0 data is controlled-access patient data, and
// nobody has confirmed the licence of the single-cell item with its owners. The terms are those of the original providers.

export const DISCLAIMER = "Research decision support, not a medical device or medical advice. Predicted mutations are hypotheses until sequenced.";
export const USE_STATEMENT = "Research decision support, not a medical device or medical advice; the analysis runs on this computer.";
export const TERMS_NOTE = "Terms of use are those of the original data providers.";

export const CREDITS = [
  {
    name: "BeatAML 2.0",
    citation: "Bottomly et al., Cancer Cell 2022",
    where: "biodev.github.io/BeatAML2",
  },
  {
    name: "TCGA-LAML",
    citation: "TCGA Research Network, NEJM 2013",
    where: "GDC / cBioPortal",
  },
  {
    name: "AML single-cell cohort",
    citation: "figshare item 32266596",
    where: null,
  },
];

// One line for the PDF footer.
export const CREDITS_FOOTER = "Data: BeatAML 2.0 (Bottomly et al., Cancer Cell 2022), "
  + "TCGA-LAML (TCGA Research Network, NEJM 2013), AML single-cell cohort (figshare item 32266596). "
  + `${TERMS_NOTE} Full credits: About and data credits in the app.`;
