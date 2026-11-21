# Step 3c: BMI association in targeted metabolomics and lipidomics.
# Model per tissue: log2(value) ~ age + sex + BMI (limma, moderated t). Null for the count of nominal hits: 1,000 permutations of
# the donor rows of the covariate block (data kept fixed), which preserves the correlation among features.
suppressMessages(library(limma)); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "targeted")
md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
sink(file.path(O, "32_targeted_limma.log"), split = TRUE)
NPERM <- 1000; res <- list()
fit1 <- function(L, cd, coef = "bmi") { X <- model.matrix(~ age + sex + bmi, cd); topTable(eBayes(lmFit(L, X)), coef = coef, number = Inf, sort.by = "none") }
run <- function(label, L, exposure = "bmi", save = NULL) {
  d <- sub("[AM]$", "", colnames(L)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), bmi = md[d, exposure]); ok <- complete.cases(cd)
  L <- L[, ok, drop = FALSE]; cd <- cd[ok, ]; cd$age <- cd$age - mean(cd$age); cd$bmi <- cd$bmi - mean(cd$bmi)
  tt <- fit1(L, cd); obs <- sum(tt$P.Value < 0.05)
  pc <- replicate(NPERM, { i <- sample(nrow(cd)); sum(fit1(L, cd[i, ])$P.Value < 0.05) })
  out <- data.frame(analysis = label, exposure = exposure, n = ncol(L), features = nrow(L), nominal = obs, expected = round(0.05 * nrow(L), 1), fdr10 = sum(tt$adj.P.Val < 0.1),
                    min_fdr = signif(min(tt$adj.P.Val), 3), perm_median = median(pc), perm_p95 = unname(quantile(pc, 0.95)), perm_p = (1 + sum(pc >= obs)) / (NPERM + 1),
                    frac_pos_t = round(mean(tt$t > 0), 3), mean_t = round(mean(tt$t), 3))
  print(out); res[[length(res) + 1]] <<- out
  if (!is.null(save)) { tt$feature <- rownames(tt); write.csv(tt, file.path(O, paste0("DA_", save, ".csv")), row.names = FALSE) }
  invisible(tt)
}
mednorm <- function(L) sweep(L, 2, apply(L, 2, median))
mednorm_mode <- function(L) { m <- ifelse(grepl("_pos", rownames(L), ignore.case = TRUE), "pos", ifelse(grepl("_neg", rownames(L), ignore.case = TRUE), "neg", "other")); for (k in unique(m)) L[m == k, ] <- mednorm(L[m == k, , drop = FALSE]); L }
qc_cv <- function(layer, tissue) { raw <- read.csv(file.path(O, sprintf("%s_%s_raw_sheet.csv", layer, tissue)), row.names = 1, check.names = FALSE); inj <- read.csv(file.path(O, sprintf("%s_%s_injections.csv", layer, tissue)))
  q <- as.matrix(raw[, inj$acq[inj$type == "QC"]]); apply(q, 1, sd) / rowMeans(q) }
eight <- c("D52M", "D15M", "D47M", "D21M", "D31M", "D35M", "D33M", "D10M")
for (tissue in c("EAT", "myo")) {
  cat("\n################ targeted metabolomics,", tissue, "\n")
  D <- as.matrix(read.csv(file.path(O, sprintf("metab_%s_data_with_ids.csv", tissue)), row.names = 1, check.names = FALSE)); L <- log2(D)
  tt <- run(sprintf("metab %s: as delivered, all 47", tissue), L, save = sprintf("metab_%s_asdelivered", tissue))
  if (tissue == "myo") { L <- L[, !colnames(L) %in% eight]; tt <- run("metab myo: 8 low injections excluded", L, save = "metab_myo_excl8") }
  run(sprintf("metab %s: + per-sample median normalisation", tissue), mednorm(L))
  run(sprintf("metab %s: + median normalisation within ion mode", tissue), mednorm_mode(L))
  # duplicates: same compound reported in two modes or as two transitions; keep the member with the lowest pooled-QC CV
  cv <- qc_cv("metab", tissue); base <- tolower(sub("_(pos|neg)(_[0-9]+)?$", "", rownames(L), ignore.case = TRUE)); keep <- unlist(lapply(split(rownames(L), base), function(v) v[which.min(cv[v])]))
  cat(sprintf("   compounds: %d features -> %d unique base names (%d features belong to a duplicated compound)\n", nrow(L), length(keep), sum(base %in% names(which(table(base) > 1)))))
  Ld <- L[rownames(L) %in% keep, ]
  tt <- run(sprintf("metab %s: deduplicated, unnormalised", tissue), Ld)
  tt <- run(sprintf("metab %s: deduplicated + median normalisation", tissue), mednorm(Ld), save = sprintf("metab_%s_dedup_mednorm", tissue))
  run(sprintf("metab %s: deduplicated + median normalisation within ion mode", tissue), mednorm_mode(Ld))
  run(sprintf("metab %s: deduplicated + median normalisation; anterior coverage", tissue), mednorm(Ld), exposure = "efc_ant")
}
lipid_class <- function(n) { ifelse(grepl("_AC\\(|carnitine", n, ignore.case = TRUE), "AC", ifelse(grepl("^TAG", n), "TAG", sub("\\(.*$", "", n))) }
for (tissue in c("EAT", "myo")) {
  cat("\n################ targeted lipidomics,", tissue, "\n")
  D <- as.matrix(read.csv(file.path(O, sprintf("lipid_%s_data_with_ids.csv", tissue)), row.names = 1, check.names = FALSE)); L <- log2(D)
  cl <- lipid_class(rownames(L))
  cat("   classes as parsed:"); print(sort(table(cl), decreasing = TRUE))
  tt <- run(sprintf("lipid %s: as delivered, all 47", tissue), L, save = sprintf("lipid_%s_asdelivered", tissue))
  nonlipid <- rownames(L)[grepl("^IS_|Dimethylarginine|^Cholesterol$", rownames(L))]; cat("   non-lipid rows:", nonlipid, "\n")
  ac <- rownames(L)[cl == "AC"]; cat("   acylcarnitine rows:", length(ac), "| named without the _AC( convention:", ac[!grepl("_AC\\(", ac)], "\n")
  Lc <- L[!rownames(L) %in% c(nonlipid, ac[!grepl("_AC\\(", ac)]), ]; clc <- lipid_class(rownames(Lc))
  tt <- run(sprintf("lipid %s: non-lipid rows and duplicate acylcarnitines removed", tissue), Lc)
  run(sprintf("lipid %s: cleaned + per-sample median normalisation", tissue), mednorm(Lc))
  run(sprintf("lipid %s: cleaned; anterior coverage", tissue), Lc, exposure = "efc_ant")
  # class level: mean log2 per class, tested with limma, plus the within-class correlation that makes species non-independent
  CM <- do.call(rbind, lapply(split(seq_len(nrow(Lc)), clc), function(i) colMeans(Lc[i, , drop = FALSE])))
  icc <- sapply(split(seq_len(nrow(Lc)), clc), function(i) if (length(i) > 2) { r <- cor(t(Lc[i, ])); mean(r[upper.tri(r)]) } else NA)
  tc <- run(sprintf("lipid %s: class means (%d classes)", tissue, nrow(CM)), CM, save = sprintf("lipidclass_%s", tissue))
  tc$mean_within_class_r <- round(icc[rownames(tc)], 2); tc$n_species <- as.integer(table(clc)[rownames(tc)])
  print(tc[order(tc$P.Value), c("logFC", "t", "P.Value", "adj.P.Val", "n_species", "mean_within_class_r")])
}
write.csv(do.call(rbind, res), file.path(O, "targeted_BMI_summary.csv"), row.names = FALSE); cat("DONE\n"); sink()
