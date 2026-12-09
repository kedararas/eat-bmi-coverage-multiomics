# Step 6g (written before the run): consistency check of the metabolome/lipidome permutation schemes.
# Question: the gene programs use the Smith procedure (exposure regressed on the covariates, exposure residuals shuffled among donors and added back
#   to the fitted values; Winkler et al. 2014), whereas the published metabolome/lipidome tests used other nulls:
#     targeted metabolites (script 33c) and untargeted features (41c, 64, 68): exposure alone shuffled, covariates fixed;
#     targeted lipids (script 34; also script 32 for BMI): donor rows of the whole covariate block shuffled together.
#   Do the published conclusions change when every layer uses the Smith procedure?
# Specification, written before the run:
#   Each test is recomputed under all three nulls (exposure-only, row-block, Smith) with the same data, model and statistic as the published script,
#   so the published scheme is also reproduced in this run (check against the original logs). Statistics:
#     nominal = count of features with limma p < 0.05 (one-sided, count >= observed);
#     set     = mean t of the 88 LPC/LPE candidate features minus mean t of all features (two-sided, |stat| >= |observed|);
#     LPC, LPE class t (lipid class means; two-sided).
#   Tests (data preparation copied from the published scripts):
#     A targeted metabolites, EAT, dedup + median normalised (33c): coverage; coverage adjusted for BMI; BMI. Myocardium (8 failed injections out): coverage.
#     B targeted lipids, cleaned, not normalised (34): EAT coverage; EAT coverage adjusted for BMI; EAT BMI; myocardium coverage.
#     C untargeted, QC-LOESS drift corrected + quantile normalised (41c/64): EAT coverage (nominal + set); EAT BMI; myocardium coverage; myocardium BMI.
#     D untargeted, drift corrected, no quantile normalisation (68): EAT coverage M0 (~age+sex+x) and M1 (~age+sex+total+x).
#   Permutations: 1000 for A and B, 500 for C and D (as published). Seeds fixed per test.
#   Decision rule, fixed now: a published conclusion "holds" under the Smith procedure if its p stays on the same side of 0.05.
suppressMessages({library(limma); library(parallel)}); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R"))
TG <- file.path(OUT_DIR, "targeted"); U <- file.path(OUT_DIR, "untargeted"); AN <- file.path(OUT_DIR, "annotation"); O <- file.path(OUT_DIR, "permutation_schemes"); dir.create(O, showWarnings = FALSE)
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
sink(file.path(O, "101_metabolome_smith_procedure.log"), split = TRUE); CORES <- 6; res <- list()

# ---- generic tester: M features x samples; cd data frame with columns of covariates and x; stat(M, cd) returns named vector
perm_design <- function(cd, covs, scheme) {
  if (scheme == "exposure") { c2 <- cd; c2$x <- sample(cd$x); return(c2) }
  if (scheme == "block") return(cd[sample(nrow(cd)), , drop = FALSE])
  Z <- model.matrix(as.formula(paste("~", paste(covs, collapse = " + "))), cd); fit <- lm.fit(Z, cd$x)
  c2 <- cd; c2$x <- fit$fitted.values + sample(fit$residuals); c2 }
test <- function(label, M, cd, covs, stat, nperm, seed, sided) {
  o <- stat(M, cd); out <- data.frame(test = label, n = ncol(M), features = nrow(M), stat = names(o), observed = round(unname(o), 3))
  for (sc in c("exposure", "block", "smith")) { set.seed(seed)
    pm <- do.call(rbind, mclapply(seq_len(nperm), function(i) stat(M, perm_design(cd, covs, sc)), mc.cores = CORES, mc.set.seed = TRUE))
    out[[paste0("p_", sc)]] <- sapply(seq_along(o), function(k) if (sided[k] == 1) (1 + sum(pm[, k] >= o[k])) / (nperm + 1) else (1 + sum(abs(pm[, k]) >= abs(o[k]))) / (nperm + 1)) }
  for (k in seq_len(nrow(out))) cat(sprintf("%-62s %-8s n %2d | obs %8.3f | p exposure-only %.3f | p row-block %.3f | p Smith %.3f\n",
    if (k == 1) label else "", out$stat[k], out$n[k], out$observed[k], out$p_exposure[k], out$p_block[k], out$p_smith[k]))
  res[[length(res) + 1]] <<- out; invisible(out) }
design <- function(L, exposure, extra = NULL) { d <- sub("[AM]$", "", colnames(L)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), bmi = md[d, "bmi"], x = md[d, exposure], row.names = colnames(L))
  if (!is.null(extra)) cd <- cbind(cd, extra[colnames(L), , drop = FALSE]); cd }
nomstat <- function(form) function(M, cd) c(nominal = sum(eBayes(lmFit(M, model.matrix(form, cd)))$p.value[, "x"] < 0.05))

# ---- A targeted metabolites (as 33c)
cat("##### A. Targeted metabolites (dedup + median normalised; script 33c used the exposure-only null)\n")
load_layer <- function(layer, tissue) { D <- as.matrix(read.csv(file.path(TG, sprintf("%s_%s_data_with_ids.csv", layer, tissue)), row.names = 1, check.names = FALSE)); L <- log2(D)
  raw <- read.csv(file.path(TG, sprintf("%s_%s_raw_sheet.csv", layer, tissue)), row.names = 1, check.names = FALSE); inj <- read.csv(file.path(TG, sprintf("%s_%s_injections.csv", layer, tissue)))
  q <- as.matrix(raw[, inj$acq[inj$type == "QC"]]); cv <- apply(q, 1, sd) / rowMeans(q); list(L = L, cv = cv) }
dedup <- function(L, cv) { base <- tolower(sub("_(pos|neg)(_[0-9]+)?$", "", rownames(L), ignore.case = TRUE)); L[rownames(L) %in% unlist(lapply(split(rownames(L), base), function(v) v[which.min(cv[v])])), ] }
mednorm <- function(L) sweep(L, 2, apply(L, 2, median))
runA <- function(label, N, exposure, covs, seed) { cd <- design(N, exposure); ok <- complete.cases(cd[, c(covs, "x")]); N <- N[, ok]; cd <- cd[ok, c(covs, "x")]
  test(label, N, cd, covs, nomstat(as.formula(paste("~", paste(c(covs, "x"), collapse = " + ")))), 1000, seed, 1) }
X <- load_layer("metab", "EAT"); NE <- mednorm(dedup(X$L, X$cv))
runA("EAT targeted, anterior coverage [published 99/349, p 0.021]", NE, "efc_ant", c("age", "sex"), 101)
runA("EAT targeted, anterior coverage adjusted for BMI", NE, "efc_ant", c("age", "sex", "bmi"), 102)
runA("EAT targeted, BMI [published 21/349, p 0.22]", NE, "bmi", c("age", "sex"), 103)
Y <- load_layer("metab", "myo"); LM <- Y$L[, !colnames(Y$L) %in% c("D52M", "D15M", "D47M", "D21M", "D31M", "D35M", "D33M", "D10M")]; NM <- mednorm(dedup(LM, Y$cv))
runA("Myocardium targeted, anterior coverage", NM, "efc_ant", c("age", "sex"), 104)

# ---- B targeted lipids (as 34)
cat("\n##### B. Targeted lipids (cleaned, not normalised; script 34 used the row-block null)\n")
lipid_class <- function(n) ifelse(grepl("_AC\\(|carnitine", n, ignore.case = TRUE), "AC", ifelse(grepl("^TAG", n), "TAG", sub("\\(.*$", "", n)))
load_lipid <- function(tissue) { L <- log2(as.matrix(read.csv(file.path(TG, sprintf("lipid_%s_data_with_ids.csv", tissue)), row.names = 1, check.names = FALSE))); cl <- lipid_class(rownames(L))
  nonlipid <- rownames(L)[grepl("^IS_|Dimethylarginine|^Cholesterol$", rownames(L))]; ac <- rownames(L)[cl == "AC"]; L[!rownames(L) %in% c(nonlipid, ac[!grepl("_AC\\(", ac)]), ] }
classmeans <- function(L) { cl <- lipid_class(rownames(L)); do.call(rbind, lapply(split(seq_len(nrow(L)), cl), function(i) colMeans(L[i, , drop = FALSE]))) }
runB <- function(label, L, exposure, covs, seed) { cd <- design(L, exposure); ok <- complete.cases(cd[, c(covs, "x")]); L <- L[, ok]; cd <- cd[ok, c(covs, "x")]; C <- classmeans(L)
  form <- as.formula(paste("~", paste(c(covs, "x"), collapse = " + ")))
  st <- function(M, cd) { X <- model.matrix(form, cd); f <- eBayes(lmFit(M, X)); fc <- eBayes(lmFit(C, X)); c(nominal = sum(f$p.value[, "x"] < 0.05), LPC_t = fc$t["LPC", "x"], LPE_t = fc$t["LPE", "x"]) }
  test(label, L, cd, covs, st, 1000, seed, c(1, 2, 2)) }
E <- load_lipid("EAT"); ML <- load_lipid("myo")
runB("EAT lipids, anterior coverage [published 61/753, p 0.18]", E, "efc_ant", c("age", "sex"), 201)
runB("EAT lipids, anterior coverage adjusted for BMI", E, "efc_ant", c("age", "sex", "bmi"), 202)
runB("EAT lipids, BMI [published 6/753, p 0.69]", E, "bmi", c("age", "sex"), 203)
runB("Myocardium lipids, anterior coverage", ML, "efc_ant", c("age", "sex"), 204)

# ---- C untargeted, primary pipeline (as 41c / 64)
cat("\n##### C. Untargeted (drift corrected + quantile normalised; scripts 41c and 64 used the exposure-only null)\n")
cand <- read.csv(file.path(AN, "EAT_untargeted_candidates_long.csv")); LY <- unique(cand$feature[grepl("GP0105|GP0205", cand$sub_class)])
lm_ <- function(tissue, mode) { X <- read.csv(file.path(U, sprintf("%s_%s_xcms_full.csv", tissue, mode)), check.names = FALSE); R <- read.csv(file.path(U, sprintf("%s_%s_runs.csv", tissue, mode))); M <- as.matrix(X[, R$col]); rownames(M) <- X$feature; list(M = M, R = R) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcl <- function(L, R) { q <- R$type == "QC"; x <- R$idx; out <- L; for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
  pr <- if (is.null(f)) rep(mean(2^L[i, q]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, q])) }; out }
untarg <- function(tissue) { P <- lm_(tissue, "POS"); N <- lm_(tissue, "NEG"); s <- P$R$type == "sample"; LP <- prep(P$M); LN <- prep(N$M)
  C <- rbind(qcl(LP, P$R), qcl(LN, N$R))[, s]; colnames(C) <- P$R$donor_sample[s]; C }
runC <- function(label, M, exposure, covs, seed, set = FALSE, extra = NULL) { cd <- design(M, exposure, extra); ok <- complete.cases(cd[, c(covs, "x")]); M <- M[, ok]; cd <- cd[ok, c(covs, "x")]
  form <- as.formula(paste("~", paste(c(covs, "x"), collapse = " + ")))
  st <- function(M, cd) { f <- eBayes(lmFit(M, model.matrix(form, cd))); v <- c(nominal = sum(f$p.value[, "x"] < 0.05)); if (set) { t <- f$t[, "x"]; v <- c(v, LPC_LPE_set = mean(t[LY]) - mean(t)) }; v }
  test(label, M, cd, covs, st, 500, seed, if (set) c(1, 2) else 1) }
CE <- untarg("EAT"); QE <- log2(normalizeBetweenArrays(2^CE, method = "quantile"))
runC("EAT untargeted, anterior coverage [published 1384/4876, p 0.010; set -2.61, p 0.006]", QE, "efc_ant", c("age", "sex"), 301, set = TRUE)
runC("EAT untargeted, BMI [published 420/4876, p 0.13]", QE, "bmi", c("age", "sex"), 302)
CMy <- untarg("myo"); QM <- log2(normalizeBetweenArrays(2^CMy, method = "quantile"))
runC("Myocardium untargeted, anterior coverage", QM, "efc_ant", c("age", "sex"), 303)
runC("Myocardium untargeted, BMI", QM, "bmi", c("age", "sex"), 304)

# ---- D untargeted, no quantile normalisation, total-intensity adjustment (as 68)
cat("\n##### D. Untargeted EAT, drift corrected, no quantile normalisation (script 68 used the exposure-only null)\n")
tot <- data.frame(total = colMeans(CE), row.names = colnames(CE))
runC("EAT untargeted M0 ~ age + sex + coverage [published 1048, p 0.014; set -1.98, p 0.006]", CE, "efc_ant", c("age", "sex"), 401, set = TRUE)
runC("EAT untargeted M1 ~ age + sex + total + coverage [published 217, p 0.36; set -1.21, p 0.080]", CE, "efc_ant", c("age", "sex", "total"), 402, set = TRUE, extra = tot)

R <- do.call(rbind, res); write.csv(R, file.path(O, "metabolome_permutation_schemes.csv"), row.names = FALSE)
cat("\nDONE\n"); sink()
