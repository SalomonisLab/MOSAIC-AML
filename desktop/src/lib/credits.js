// Data credits and the standing disclaimer. Only sources the project has named are listed; no other citations are invented.

export const DISCLAIMER = "Research decision support, not a medical device or medical advice. Predicted mutations are hypotheses until sequenced.";
export const USE_STATEMENT = "Research decision support, not a medical device or medical advice; the analysis runs on this computer.";

export const CREDITS = [
  {
    name: "BeatAML 2.0",
    citation: "Bottomly et al., Cancer Cell 2022",
    license: "Data CC BY 4.0",
    where: "biodev.github.io/BeatAML2",
  },
  {
    name: "TCGA-LAML",
    citation: "TCGA Research Network, NEJM 2013",
    license: null,
    where: "GDC / cBioPortal",
  },
  {
    name: "AML single-cell cohort",
    citation: "figshare item 32266596",
    license: "CC BY 4.0",
    where: null,
  },
];

// One line for the PDF footer.
export const CREDITS_FOOTER = "Data: BeatAML 2.0 (Bottomly et al., Cancer Cell 2022; CC BY 4.0), "
  + "TCGA-LAML (TCGA Research Network, NEJM 2013), AML single-cell cohort, figshare item 32266596 (CC BY 4.0). "
  + "Full credits: About and data credits in the app.";
