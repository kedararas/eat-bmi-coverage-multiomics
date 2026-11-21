# Step 3d: coverage taken from the mask files (out/donor_metadata_masks.csv); outputs carry the suffix _masks.
# Is the association of the EAT targeted metabolome with anterior epicardial fat coverage robust?
suppressMessages(library(limma)); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "targeted"); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
sink(file.path(O, "33c_targeted_efc_masks.log"), split = TRUE)
load_layer <- function(layer, tissue) { D <- as.matrix(read.csv(file.path(O, sprintf("%s_%s_data_with_ids.csv", layer, tissue)), row.names = 1, check.names = FALSE)); L <- log2(D)
  raw <- read.csv(file.path(O, sprintf("%s_%s_raw_sheet.csv", layer, tissue)), row.names = 1, check.names = FALSE); inj <- read.csv(file.path(O, sprintf("%s_%s_injections.csv", layer, tissue)))
  q <- as.matrix(raw[, inj$acq[inj$type == "QC"]]); cv <- apply(q, 1, sd) / rowMeans(q); ord <- setNames(inj$order[inj$type == "sample"], inj$sample[inj$type == "sample"]); list(L = L, cv = cv, ord = ord) }
dedup <- function(L, cv) { base <- tolower(sub("_(pos|neg)(_[0-9]+)?$", "", rownames(L), ignore.case = TRUE)); L[rownames(L) %in% unlist(lapply(split(rownames(L), base), function(v) v[which.min(cv[v])])), ] }
mednorm <- function(L) sweep(L, 2, apply(L, 2, median))
test <- function(label, L, form, coef, drop = NULL, nperm = 1000, extra = NULL, show = FALSE) {
  d <- sub("[AM]$", "", colnames(L)); cd <- md[d, ]; rownames(cd) <- colnames(L); cd$sex <- factor(cd$sex); if (!is.null(extra)) cd <- cbind(cd, extra[colnames(L), , drop = FALSE])
  ok <- complete.cases(cd[, all.vars(form), drop = FALSE]) & !(d %in% drop); L <- L[, ok]; cd <- cd[ok, ]
  f <- function(cd) topTable(eBayes(lmFit(L, model.matrix(form, cd))), coef = coef, number = Inf, sort.by = "none")
  tt <- f(cd); obsN <- sum(tt$P.Value < 0.05); obsF <- sum(tt$adj.P.Val < 0.1)
  pm <- replicate(nperm, { cdp <- cd; i <- sample(nrow(cd)); cdp[[coef]] <- cd[[coef]][i]; x <- f(cdp); c(sum(x$P.Value < 0.05), sum(x$adj.P.Val < 0.1)) })
  cat(sprintf("%-78s n %2d | nominal %3d of %d | FDR<0.1 %3d, FDR<0.05 %3d, min FDR %.3f | perm p (nominal count) %.3f, perm p (FDR<0.1 count) %.3f | positive t %.2f\n", label, ncol(L), obsN, nrow(L), obsF, sum(tt$adj.P.Val < 0.05), min(tt$adj.P.Val),
              (1 + sum(pm[1, ] >= obsN)) / (nperm + 1), (1 + sum(pm[2, ] >= obsF)) / (nperm + 1), mean(tt$t > 0)))
  if (show) { tt$feature <- rownames(tt); tt <- tt[order(tt$P.Value), ]; write.csv(tt, file.path(O, "DA_metab_EAT_dedup_mednorm_anteriorEFC_masks.csv"), row.names = FALSE)
    cat("   top 25:", paste(sprintf("%s (%+.3f/%%, FDR %.3f)", tt$feature[1:25], tt$logFC[1:25], tt$adj.P.Val[1:25]), collapse = "; "), "\n") }
  invisible(tt)
}
X <- load_layer("metab", "EAT"); L <- X$L; Ld <- dedup(L, X$cv); N <- mednorm(Ld)
cat("##### EAT targeted metabolomics vs epicardial fat coverage. Note: the permutation here shuffles the exposure only, keeping age and sex with the donor.\n")
d <- sub("A$", "", colnames(L)); e <- md[d, "efc_ant"]
cat(sprintf("anterior coverage in these donors: n %d, range %.1f-%.1f, median %.1f; donors below 60%%: %s\n", sum(!is.na(e)), min(e, na.rm = TRUE), max(e, na.rm = TRUE), median(e, na.rm = TRUE), paste(d[which(e < 60)], round(e[which(e < 60)], 1), collapse = ", ")))
cat(sprintf("anterior coverage vs: BMI r %.2f; injection order r %.2f; sample median log2 (deduplicated, unnormalised) r %.2f; age r %.2f\n", cor(e, md[d, "bmi"], use = "p"), cor(e, X$ord[colnames(L)], use = "p"), cor(e, apply(Ld, 2, median), use = "p"), cor(e, md[d, "age"], use = "p")))
tt <- test("anterior coverage, deduplicated + median normalised (primary)", N, ~ age + sex + efc_ant, "efc_ant", show = TRUE)
test("  same, unnormalised", Ld, ~ age + sex + efc_ant, "efc_ant")
test("  same, all 390 features as delivered", L, ~ age + sex + efc_ant, "efc_ant")
test("  median normalised, adjusted for BMI", N, ~ age + sex + bmi + efc_ant, "efc_ant")
ordx <- data.frame(order = X$ord[colnames(L)], row.names = colnames(L))
test("  median normalised, adjusted for injection order", N, ~ age + sex + order + efc_ant, "efc_ant", extra = ordx)
test("  median normalised, without D25 (coverage 46 %)", N, ~ age + sex + efc_ant, "efc_ant", drop = "D25")
test("  median normalised, without donors below 60 % coverage", N, ~ age + sex + efc_ant, "efc_ant", drop = d[which(e < 60)])
md$efc_rank <- rank(md$efc_ant, na.last = "keep")
test("  median normalised, coverage as rank", N, ~ age + sex + efc_rank, "efc_rank")
test("posterior coverage, median normalised", N, ~ age + sex + efc_post, "efc_post")
test("average coverage, median normalised", N, ~ age + sex + efc_avg, "efc_avg")
test("BMI, median normalised (for comparison)", N, ~ age + sex + bmi, "bmi")
# leave-one-out stability of the FDR<0.1 count
dd <- sub("A$", "", colnames(N)); loo <- sapply(dd[!is.na(md[dd, "efc_ant"])], function(x) { k <- dd != x & !is.na(md[dd, "efc_ant"]); cd <- md[dd[k], ]; cd$sex <- factor(cd$sex); t2 <- topTable(eBayes(lmFit(N[, k], model.matrix(~ age + sex + efc_ant, cd))), coef = "efc_ant", number = Inf); sum(t2$adj.P.Val < 0.1) })
cat(sprintf("leave-one-donor-out FDR<0.1 counts: min %d, median %d, max %d; donors whose removal leaves fewer than 10: %s\n", min(loo), median(loo), max(loo), paste(names(loo)[loo < 10], collapse = ", ")))
sig <- rownames(tt)[tt$adj.P.Val < 0.1]; cat(sprintf("direction among FDR<0.1 features: %d higher with coverage, %d lower\n", sum(tt[sig, "t"] > 0), sum(tt[sig, "t"] < 0)))
cat("##### myocardium targeted metabolomics vs anterior coverage (8 failed injections excluded)\n")
Y <- load_layer("metab", "myo"); LM <- Y$L[, !colnames(Y$L) %in% c("D52M", "D15M", "D47M", "D21M", "D31M", "D35M", "D33M", "D10M")]; NM <- mednorm(dedup(LM, Y$cv))
test("anterior coverage, deduplicated + median normalised", NM, ~ age + sex + efc_ant, "efc_ant")
cat("DONE\n"); sink()
