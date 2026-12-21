"""TCGA-LAML mutation truth from the GDC masked somatic MAFs (open access), mapped to the model's mutation categories with the same rule
the app uses for a sequencing report (pipeline/amlmm/modalities/vcf_fusion_ingest.model_categories_for_variant).

usage: python build_tcga_truth.py <folder with the *.maf.gz files> [data/tcga_truth.tsv]
Writes one line per case and category: case (the 12-character TCGA patient barcode), category."""
import glob
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "pipeline"))
from amlmm.modalities.vcf_fusion_ingest import model_categories_for_variant  # noqa: E402


def main():
    folder = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "data", "tcga_truth.tsv")
    truth, cases = {}, set()
    for f in sorted(glob.glob(os.path.join(folder, "*.maf.gz"))):
        with gzip.open(f, "rt", errors="ignore") as fh:
            ix = None
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if ix is None:
                    ix = {h: i for i, h in enumerate(p)}
                    continue
                case = p[ix["Tumor_Sample_Barcode"]][:12]
                cases.add(case)
                for c in model_categories_for_variant(p[ix["Hugo_Symbol"]], p[ix["HGVSp_Short"]], p[ix["Variant_Classification"]]) or []:
                    truth.setdefault(case, set()).add(c)
    with open(out, "w", newline="\n") as fh:
        fh.write("case\tcategory\n")
        for case in sorted(truth):
            for c in sorted(truth[case]):
                fh.write("%s\t%s\n" % (case, c))
    print("%d cases in the MAFs, %d with a mapped category, %d lines -> %s" % (len(cases), len(truth), sum(len(v) for v in truth.values()), out))


if __name__ == "__main__":
    main()
