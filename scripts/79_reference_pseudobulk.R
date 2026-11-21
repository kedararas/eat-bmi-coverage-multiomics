# Composition, step 0: pseudobulk of the single-nucleus epicardial-fat reference (Puluca et al. 2026; Zenodo 10.5281/zenodo.22911326, file
# EAT_seurat_object.rds), the input of scripts 99 and 99b. Raw RNA counts are summed per subject (orig.ident) and annotated cluster (clustering).
# Outputs (out/composition/): puluca_pseudobulk_sample_by_celltype.csv.gz (genes x "subject|cluster"), puluca_nuclei_per_sample_celltype.csv
# (nuclei per subject and cluster) and puluca_samples.csv (subject, condition, sex). Needs SeuratObject (Seurat itself is not required).
suppressMessages({library(SeuratObject); library(Matrix)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "composition")
x <- readRDS(file.path(PUBLIC_DIR, "zenodo_22911326", "EAT_seurat_object.rds")); md <- x[[]]
C <- LayerData(x, assay = "RNA", layer = "counts"); cat("reference:", nrow(C), "genes x", ncol(C), "nuclei\n")
key <- paste(md$orig.ident, md$clustering, sep = "|"); f <- factor(key, levels = sort(unique(key)))
M <- sparse.model.matrix(~ 0 + f); colnames(M) <- levels(f); P <- as.matrix(C %*% M)
write.csv(P, gzfile(file.path(O, "puluca_pseudobulk_sample_by_celltype.csv.gz")))
nn <- as.data.frame(table(sample = md$orig.ident, celltype = md$clustering)); write.csv(nn, file.path(O, "puluca_nuclei_per_sample_celltype.csv"), row.names = FALSE)
s <- unique(md[, c("orig.ident", "condition", "gender")]); write.csv(s, file.path(O, "puluca_samples.csv"), row.names = FALSE)
cat("subjects:", length(unique(md$orig.ident)), "| clusters:", length(unique(md$clustering)), "| pseudobulk columns:", ncol(P), "\nDONE\n")
