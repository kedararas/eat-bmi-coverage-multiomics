# Step 6f (written before the run): does the EAT untargeted coverage result survive adjustment for sample-level composition?
# Processing as the final primary pipeline up to normalisation: half-minimum fill on raw -> QC-LOESS ratio drift correction on raw -> log2; quantile normalisation OFF.
# Models (limma, anterior coverage, 44 donors; 500 label permutations of coverage with covariates held fixed):
#   M0  ~ age + sex + coverage                                   (no normalisation; reference)
#   M1  ~ age + sex + total + coverage, total = per-sample mean log2 intensity after drift correction
#   M2  ~ age + sex + adipocyte score + coverage, in the donors with both RNA and untargeted data (adipocyte marker score from script 99b;
#       a tissue-composition measure independent of the metabolite data)
#   M3  ~ age + sex + total + adipocyte score + coverage (same donors as M2)
# Outcomes: count of coverage-nominal features with permutation p; the 88-feature LPC/LPE set statistic with permutation p; the 14 MSE-confirmed LPC/LPE
#   score against coverage as a partial correlation with the same covariates.
# Interpretation fixed now: total intensity correlates with coverage (r about -0.39), so if lower intensity is itself a consequence of coverage, M1 removes
#   part of a real effect (over-adjustment). A result that persists in M1 and M2 is unlikely to be a composition or dilution artefact; a result that
#   disappears in M1 only is ambiguous, not refuted.
suppressMessages({library(limma); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261101)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R"))
U <- file.path(OUT_DIR, "untargeted"); O <- file.path(OUT_DIR, "annotation"); NPERM <- 500
sink(file.path(O, "68_untargeted_composition_adjustment.log"), split = TRUE)
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
cand <- read.csv(file.path(O, "EAT_untargeted_candidates_long.csv")); LY <- unique(cand$feature[grepl("GP0105|GP0205", cand$sub_class)])
conf <- read.csv(file.path(O, "EAT_lysophospholipid_MSE_check.csv")); CF <- conf$feature[conf$result == "confirmed"]
AS <- read.csv(file.path(OUT_DIR, "composition", "P8_EAT_reference_marker_scores.csv"), row.names = 1)
lm_ <- function(mode) { X <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); R <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(X[, R$col]); rownames(M) <- X$feature; list(M = M, R = R) }
fill <- function(M) { M[M <= 0 | is.na(M)] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; M }
drift <- function(Y, R) { q <- R$type == "QC"; x <- R$idx; out <- Y; for (i in seq_len(nrow(Y))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = Y[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
  pr <- if (is.null(f)) rep(mean(Y[i, q]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- Y[i, ] / pmax(pr, 1e-9) * mean(Y[i, q]) }; out }
P <- lm_("POS"); N <- lm_("NEG"); s <- P$R$type == "sample"
L <- log2(rbind(drift(fill(P$M), P$R), drift(fill(N$M), N$R)))[, s]; colnames(L) <- sub("[AM]$", "", P$R$donor_sample[s])
tot <- colMeans(L); cat(sprintf("total intensity vs anterior coverage r %+.2f (n %d)\n", cor(tot, md[colnames(L), "efc_ant"], use = "p"), sum(!is.na(md[colnames(L), "efc_ant"]))))
cd0 <- data.frame(age = md[colnames(L), "age"], sex = factor(md[colnames(L), "sex"]), x = md[colnames(L), "efc_ant"], total = tot, adip = AS[colnames(L), "Adipocyte"], row.names = colnames(L))
both <- complete.cases(cd0); cat(sprintf("donors with coverage: %d | with coverage and adipocyte score: %d | adipocyte score vs coverage r %+.2f | vs total intensity r %+.2f\n",
  sum(!is.na(cd0$x)), sum(both), cor(cd0$adip[both], cd0$x[both]), cor(cd0$adip[both], cd0$total[both])))
run <- function(lab, covs, need_adip) { ok <- !is.na(cd0$x) & (if (need_adip) !is.na(cd0$adip) else TRUE); cd <- cd0[ok, ]; M <- L[, ok]
  form <- as.formula(paste("~", paste(c("age", "sex", covs, "x"), collapse = " + ")))
  st <- function(cd) { f <- eBayes(lmFit(M, model.matrix(form, cd))); t <- f$t[, "x"]; c(nom = sum(f$p.value[, "x"] < 0.05), set = mean(t[LY]) - mean(t)) }
  o <- st(cd); pm <- do.call(rbind, mclapply(seq_len(NPERM), function(i) { c2 <- cd; c2$x <- sample(cd$x); st(c2) }, mc.cores = 6, mc.set.seed = TRUE))
  Z <- model.matrix(as.formula(paste("~", paste(c("age", "sex", covs), collapse = " + "))), cd); sc <- colMeans(t(scale(t(M[CF, ]))))
  pr <- cor(lm.fit(Z, sc)$residuals, lm.fit(Z, cd$x)$residuals)
  cat(sprintf("%-58s n %d | nominal %4d of %d (perm p %.3f) | LPC/LPE set statistic %+.2f (perm p %.3f) | confirmed LPC/LPE partial r %+.2f\n",
              lab, nrow(cd), o["nom"], nrow(M), (1 + sum(pm[, "nom"] >= o["nom"])) / (NPERM + 1), o["set"], (1 + sum(abs(pm[, "set"]) >= abs(o["set"]))) / (NPERM + 1), pr)) }
cat("\n")
run("M0 ~ age + sex + coverage (no normalisation)", character(0), FALSE)
run("M1 ~ age + sex + total intensity + coverage", "total", FALSE)
run("M0' same as M0, donors with adipocyte score", character(0), TRUE)
run("M2 ~ age + sex + adipocyte score + coverage", "adip", TRUE)
run("M3 ~ age + sex + total + adipocyte score + coverage", c("total", "adip"), TRUE)
cat("DONE\n"); sink()
