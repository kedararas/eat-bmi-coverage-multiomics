# Step 4b: untargeted features vs BMI and vs anterior coverage, with and without run-order handling. Coverage is mask-derived (donor_metadata_masks.csv);
# outputs carry the suffix _masks.
# Processing order: half-minimum fill on raw intensities -> QC-LOESS ratio drift correction on raw -> quantile normalisation on raw -> log2.
# Matrices are held in log2 between steps for the downstream code, but each step operates on 2^L. The QC-LOESS trend is fitted to the pooled-QC runs
# (fit through a data frame) and predicted at every run. Script 67b shows that taking log2 first gives the same result.
# The variant 'first 999 per mode' reproduces an earlier, truncated design (the first 999 rows of the XCMS diffreport, which is sorted by a run-order
# t-test); it is kept only for comparison.
suppressMessages(library(limma)); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "untargeted"); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
sink(file.path(O, "41c_untargeted_limma_masks.log"), split = TRUE); NPERM <- 500; res <- list()
load_mode <- function(tissue, mode) { X <- read.csv(file.path(O, sprintf("%s_%s_xcms_full.csv", tissue, mode)), check.names = FALSE); R <- read.csv(file.path(O, sprintf("%s_%s_runs.csv", tissue, mode)))
  M <- as.matrix(X[, R$col]); rownames(M) <- X$feature; list(M = M, R = R, rank = X$rank_in_diffreport, drift_p = X$drift_p) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcloess <- function(L, R) { q <- R$type == "QC"; x <- R$idx; out <- L
  for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
    pr <- if (is.null(f)) rep(mean(2^L[i, q]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, q])) }
  out }
qn <- function(L) log2(normalizeBetweenArrays(2^L, method = "quantile"))
run <- function(label, L, idx, exposure = "bmi", runcov = FALSE, save = NULL) {
  d <- sub("[AM]$", "", colnames(L)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), x = md[d, exposure], run = idx); ok <- complete.cases(cd); L <- L[, ok]; cd <- cd[ok, ]
  form <- if (runcov) ~ age + sex + run + x else ~ age + sex + x
  f <- function(cd) topTable(eBayes(lmFit(L, model.matrix(form, cd))), coef = "x", number = Inf, sort.by = "none")
  tt <- f(cd); obs <- sum(tt$P.Value < 0.05); pc <- replicate(NPERM, { c2 <- cd; c2$x <- sample(cd$x); sum(f(c2)$P.Value < 0.05) })
  out <- data.frame(analysis = label, exposure = exposure, n = ncol(L), features = nrow(L), nominal = obs, expected = round(0.05 * nrow(L)), fdr10 = sum(tt$adj.P.Val < 0.1), min_fdr = signif(min(tt$adj.P.Val), 3),
                    perm_median = median(pc), perm_p95 = unname(quantile(pc, .95)), perm_p = (1 + sum(pc >= obs)) / (NPERM + 1), frac_pos = round(mean(tt$t > 0), 2))
  print(out, row.names = FALSE); res[[length(res) + 1]] <<- out
  if (!is.null(save)) { tt$feature <- rownames(tt); write.csv(tt, file.path(O, paste0("DA_", save, "_masks.csv")), row.names = FALSE) }; invisible(tt) }
for (tissue in c("EAT", "myo")) {
  cat("\n################ untargeted,", tissue, "\n")
  P <- load_mode(tissue, "POS"); N <- load_mode(tissue, "NEG"); stopifnot(identical(P$R$donor_sample, N$R$donor_sample))
  s <- P$R$type == "sample"; ds <- P$R$donor_sample[s]; idx <- P$R$idx[s]
  LP <- prep(P$M); LN <- prep(N$M); colnames(LP) <- colnames(LN) <- ifelse(s, P$R$donor_sample, paste0("QC", P$R$idx))
  full <- rbind(LP, LN)[, s]; trunc <- rbind(LP[P$rank <= 999, ], LN[N$rank <= 999, ])[, s]
  cat(sprintf("features: full %d (POS %d + NEG %d); truncated (first 999 per mode) %d\n", nrow(full), nrow(LP), nrow(LN), nrow(trunc)))
  run(sprintf("%s: first 999 per mode, quantile normalised (earlier truncated design)", tissue), qn(trunc), idx)
  run(sprintf("%s: full table, quantile normalised, no run-order handling", tissue), qn(full), idx)
  run(sprintf("%s: full table, quantile normalised, run index as covariate", tissue), qn(full), idx, runcov = TRUE)
  corr <- rbind(qcloess(LP, P$R), qcloess(LN, N$R))[, s]
  qcP <- rbind(LP, LN)[, !s]; qcC <- rbind(qcloess(LP, P$R), qcloess(LN, N$R))[, !s]
  cat(sprintf("pooled-QC SD (log2) per feature, median: before drift correction %.3f, after %.3f\n", median(apply(qcP, 1, sd)), median(apply(qcC, 1, sd))))
  tt <- run(sprintf("%s: full table, QC-LOESS drift corrected + quantile normalised", tissue), qn(corr), idx, save = sprintf("untargeted_%s_BMI_driftcorrected", tissue))
  run(sprintf("%s: full table, drift corrected, not quantile normalised", tissue), corr, idx)
  run(sprintf("%s: full table, drift corrected + run covariate", tissue), qn(corr), idx, runcov = TRUE)
  te <- run(sprintf("%s: full table, drift corrected + quantile normalised; anterior coverage", tissue), qn(corr), idx, exposure = "efc_ant", save = sprintf("untargeted_%s_EFC_driftcorrected", tissue))
  run(sprintf("%s: drift corrected, not quantile normalised; anterior coverage", tissue), corr, idx, exposure = "efc_ant")
  run(sprintf("%s: no drift correction, quantile normalised; anterior coverage", tissue), qn(full), idx, exposure = "efc_ant")
  run(sprintf("%s: drift corrected + quantile normalised; posterior coverage", tissue), qn(corr), idx, exposure = "efc_post")
  d <- sub("[AM]$", "", colnames(corr)); tot <- colMeans(corr)
  cat(sprintf("per-sample mean log2 intensity (drift corrected, before quantile normalisation) vs BMI r %.2f; vs anterior coverage r %.2f; vs run index r %.2f\n", cor(tot, md[d, "bmi"]), cor(tot, md[d, "efc_ant"], use = "p"), cor(tot, idx)))
}
write.csv(do.call(rbind, res), file.path(O, "untargeted_summary_masks.csv"), row.names = FALSE); cat("DONE\n"); sink()
