# Paths for every R script in this package (the Python scripts use config.py, which follows the same rules).
# Sourced by each script as source(file.path(here, "config.R")), where `here` is the folder of the running script (taken from the
# --file= argument of Rscript, in which R writes spaces as "~+~"; the scripts convert them back).
# DATA_DIR (inputs) and OUT_DIR (everything written) are taken, in this order, from an environment variable of the same name,
# from a line "NAME = value" in config.txt at the package root, or default to data/ and out/ inside the package.
PKG_DIR <- normalizePath(file.path(here, ".."))
.setting <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (!nzchar(v)) {
    v <- default; cfg <- file.path(PKG_DIR, "config.txt")
    if (file.exists(cfg)) for (line in readLines(cfg, warn = FALSE)) {
      line <- trimws(sub("#.*$", "", line))
      if (grepl("=", line) && trimws(sub("=.*$", "", line)) == name && nzchar(trimws(sub("^[^=]*=", "", line)))) v <- trimws(sub("^[^=]*=", "", line))
    }
  }
  v <- path.expand(v)
  if (!grepl("^/", v)) v <- file.path(PKG_DIR, v)
  normalizePath(v, mustWork = FALSE)
}
DATA_DIR <- .setting("DATA_DIR", "data")
OUT_DIR <- .setting("OUT_DIR", "out")
FIG_DIR <- file.path(OUT_DIR, "figures")
PUBLIC_DIR <- file.path(DATA_DIR, "public")                                 # downloaded public files, one folder per accession
CHM13_COUNTS <- file.path(DATA_DIR, "rna", "counts_chm13.txt")             # gene counts of the same 80 libraries against T2T-CHM13 (script 23)
for (d in c("rna", "coverage", "targeted", "untargeted", "annotation", "replication", "sensitivity", "composition", "public", "figures/data", "figures/source_data"))
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
