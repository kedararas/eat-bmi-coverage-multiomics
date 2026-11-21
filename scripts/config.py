"""Paths for every Python script in this package (the R scripts use config.R, which follows the same rules).

Two locations are configurable:
  DATA_DIR  raw and public inputs (layout in README.md, section "Expected data/ layout")
  OUT_DIR   everything the scripts write (result tables, logs, figures)
Each is taken, in this order, from an environment variable of the same name, from a line "NAME = value" in config.txt at the
package root, or defaults to data/ and out/ inside the package. Relative values are read relative to the package root.
"""
import os

PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def _setting(name, default):
    if os.environ.get(name): v = os.environ[name]
    else:
        v = default; cfg = os.path.join(PKG, "config.txt")
        if os.path.exists(cfg):
            for line in open(cfg):
                line = line.split("#", 1)[0].strip()
                if "=" in line and line.split("=", 1)[0].strip() == name and line.split("=", 1)[1].strip(): v = line.split("=", 1)[1].strip()
    v = os.path.expanduser(v)
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(PKG, v))

DATA_DIR = _setting("DATA_DIR", "data")
OUT_DIR = _setting("OUT_DIR", "out")
FIG_DIR = os.path.join(OUT_DIR, "figures")

# ---- inputs (see README.md for what each one is and where it comes from)
DONOR_XLSX = os.path.join(DATA_DIR, "metadata", "donor_information.xlsx")          # donor workbook: sheets 'Original - Table 1' and 'Vein Diagram - Table 1'
STAR_COUNTS = os.path.join(DATA_DIR, "rna", "star_readspergene")                    # STAR <library>_ReadsPerGene.out.tab, one per library (80)
STAR_LOGS = os.path.join(DATA_DIR, "rna", "star_logs")                              # STAR <library>_Log.final.out, one per library (80)
GEO_DIR = os.path.join(DATA_DIR, "public")                                          # downloaded public files, one folder per accession
GEO_COUNTS = os.path.join(GEO_DIR, "GSE334029", "GSE334029_counts_80.csv.gz")       # GEO GSE334029 supplementary count matrix (80 libraries)
GEO_SOFT = os.path.join(GEO_DIR, "GSE334029", "GSE334029_samples.soft")             # GEO GSE334029 sample records (SOFT)
TARGETED_DIR = os.path.join(DATA_DIR, "metabolomics", "targeted")                   # core workbooks, targeted metabolomics and lipidomics
UNTARGETED_DIR = os.path.join(DATA_DIR, "metabolomics", "untargeted")               # XCMS tables, run annotation, randomised sample list, MSE mzML
PHOTO_DIR = os.path.join(DATA_DIR, "photos")                                        # one folder per donor heart: photographs and MATLAB coverage masks
FIGURE_ASSETS = os.path.join(DATA_DIR, "figure_assets")                             # Figure 1A artwork

# ---- outputs
for _d in ("rna", "coverage", "coverage/photo_check", "targeted", "untargeted", "annotation", "replication", "sensitivity", "composition", "public", "supplementary"):
    os.makedirs(os.path.join(OUT_DIR, _d), exist_ok=True)
for _d in ("data", "source_data"):
    os.makedirs(os.path.join(FIG_DIR, _d), exist_ok=True)
MANIFEST_XLSX = os.path.join(OUT_DIR, "sample_manifest.xlsx")                       # written by 70_sample_manifest.py
