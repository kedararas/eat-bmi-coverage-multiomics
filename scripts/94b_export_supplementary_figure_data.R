# Supplementary figures, step 1: data for Figure S7 panels C and D (untargeted drift correction), which need the processed matrices.
# The fill and drift-correction functions are copied unchanged from 41c_untargeted_limma_masks.R (primary order: half-minimum fill on raw,
# QC-LOESS ratio correction on raw). Check: the median pooled-QC SD per feature must reproduce the 41c log (EAT 0.110 -> 0.088; myocardium 0.091 -> 0.059).
# Outputs: figures/data/untargeted_run_medians.csv (median log2 intensity per run, before and after drift correction) and
#          figures/data/untargeted_qc_sd.csv (pooled-QC SD per feature, before and after).
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R"))
O <- file.path(OUT_DIR, "untargeted"); FD <- file.path(FIG_DIR, "data")
load_mode <- function(tissue, mode) { X <- read.csv(file.path(O, sprintf("%s_%s_xcms_full.csv", tissue, mode)), check.names = FALSE); R <- read.csv(file.path(O, sprintf("%s_%s_runs.csv", tissue, mode)))
  M <- as.matrix(X[, R$col]); rownames(M) <- X$feature; list(M = M, R = R) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcloess <- function(L, R) { q <- R$type == "QC"; x <- R$idx; out <- L
  for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
    pr <- if (is.null(f)) rep(mean(2^L[i, q]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, q])) }
  out }
RM <- list(); SD <- list()
for (tissue in c("EAT", "myo")) for (mode in c("POS", "NEG")) {
  P <- load_mode(tissue, mode); L <- prep(P$M); C <- qcloess(L, P$R); q <- P$R$type == "QC"
  RM[[length(RM) + 1]] <- data.frame(tissue = tissue, mode = mode, idx = P$R$idx, type = P$R$type, donor_sample = P$R$donor_sample,
                                     median_before = apply(L, 2, median), median_after = apply(C, 2, median))
  SD[[length(SD) + 1]] <- data.frame(tissue = tissue, mode = mode, feature = rownames(L), qc_sd_before = apply(L[, q], 1, sd), qc_sd_after = apply(C[, q], 1, sd))
}
RM <- do.call(rbind, RM); SD <- do.call(rbind, SD)
for (t in c("EAT", "myo")) { s <- SD[SD$tissue == t, ]; cat(sprintf("%s pooled-QC SD per feature, median: before %.3f, after %.3f\n", t, median(s$qc_sd_before), median(s$qc_sd_after))) }
write.csv(RM, file.path(FD, "untargeted_run_medians.csv"), row.names = FALSE); write.csv(SD, file.path(FD, "untargeted_qc_sd.csv"), row.names = FALSE)

# Figure S5 panel C: myocardial cardiomyocyte-marker score and OXPHOS score per donor, computed exactly as in 24_rna_qcpass_set.R (DESeq2 VST, blind, of the
# filterByExpr genes of the ~ age + sex + bmi fit; genes z-scored across the 39 donors; score = mean z). Check: r must reproduce the 24 log (0.84).
suppressMessages({library(DESeq2); library(edgeR); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)})
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); s <- paste0(D39, "M"); cd <- md[D39, ]; rownames(cd) <- s; cd$sex <- factor(cd$sex); for (v in c("age", "bmi")) cd[[v]] <- cd[[v]] - mean(cd[[v]])
keep <- filterByExpr(DGEList(cnt[, s]), design = model.matrix(~ age + sex + bmi, cd)); dds <- DESeqDataSetFromMatrix(cnt[keep, s], cd, ~ age + sex + bmi)
v <- assay(vst(dds, blind = TRUE)); sy <- unname(mapIds(org.Hs.eg.db, keys = rownames(v), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")); k <- !is.na(sy) & !duplicated(sy); v <- v[k, ]; rownames(v) <- sy[k]; Z <- t(scale(t(v)))
H <- msigdbr(species = "Homo sapiens", collection = "H"); ox <- H$gene_symbol[H$gs_name == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
cm <- c("TNNT2","MYH6","MYH7","ACTC1","TNNI3","MYL2","NPPA"); sc <- function(g) colMeans(Z[intersect(g, rownames(Z)), , drop = FALSE])
out <- data.frame(donor = D39, bmi = md[D39, "bmi"], cardiomyocyte_score = sc(cm), oxphos_score = sc(ox))
cat(sprintf("myocardium cardiomyocyte score vs OXPHOS score r %.2f (n %d)\n", cor(out$cardiomyocyte_score, out$oxphos_score), nrow(out)))
write.csv(out, file.path(FD, "myocardium_cardiomyocyte_oxphos_scores.csv"), row.names = FALSE); cat("DONE\n")
