# Step 6d (written before the run): does the order "log2 -> QC-LOESS drift correction -> quantile normalisation" distort the EAT untargeted
# coverage results? Quantile normalisation runs across the donor samples only, as in the primary pipeline (script 41c).
# Variant labels are as pre-specified; the final primary pipeline (scripts 41c, 64) is variant H, tested in script 67b.
# Pre-specification
#   Diagnostics: (1) share of imputed (zero/missing -> half-minimum) values among pooled-QC runs and among samples, since imputed QC points would bias the
#     LOESS fit; (2) whether drift is multiplicative (log-scale correction appropriate) - correlation of each feature's QC trend with its mean, raw vs log;
#     (3) per-sample total intensity against coverage before and after each step.
#   Variants (each with limma ~ age + sex + anterior coverage, 44 donors; 500 permutations of coverage):
#     A  primary: log2 -> LOESS on log -> quantile                         (scripts 41c / 64)
#     B  LOESS on the raw scale (QC-RLSC: divide by the fitted QC trend) -> log2 -> quantile
#     C  log2 -> LOESS -> no between-sample normalisation
#     D  log2 -> LOESS -> per-sample median centring
#     E  log2 -> LOESS -> probabilistic quotient normalisation (PQN, reference = median QC profile)
#     F  log2 -> no drift correction -> quantile
#     G  primary, excluding features with >20 % imputed values in either QCs or samples
#   Outcomes per variant: count of coverage-nominal features with permutation p; the 88-feature LPC/LPE set statistic with permutation p; the 14-feature
#     MSE-confirmed LPC/LPE score's correlation with coverage.
#   Reading rule, fixed now: the primary result is "not an artefact of the processing order" if the LPC/LPE set statistic is negative with permutation
#     p < 0.05 in B, D and E (the variants that change the order or replace quantile normalisation).
suppressMessages({library(limma); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261031)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R"))
U <- file.path(OUT_DIR, "untargeted"); O <- file.path(OUT_DIR, "annotation"); NPERM <- 500
sink(file.path(O, "67_untargeted_normalisation_check.log"), split = TRUE)
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
cand <- read.csv(file.path(O, "EAT_untargeted_candidates_long.csv")); LY <- unique(cand$feature[grepl("GP0105|GP0205", cand$sub_class)])
conf <- read.csv(file.path(O, "EAT_lysophospholipid_MSE_check.csv")); CF <- conf$feature[conf$result == "confirmed"]
lm_ <- function(mode) { X <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); R <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(X[, R$col]); rownames(M) <- X$feature; list(M = M, R = R) }
P <- lm_("POS"); N <- lm_("NEG"); stopifnot(identical(P$R$type, N$R$type)); R <- P$R; s <- R$type == "sample"; q <- R$type == "QC"
RAW <- rbind(P$M, N$M); colnames(RAW) <- ifelse(s, R$donor_sample, paste0("QC", R$idx))
imp <- RAW <= 0 | is.na(RAW)
cat(sprintf("features %d | imputed share: QC runs %.2f %% (features with any imputed QC value: %d) | sample runs %.2f %%\n", nrow(RAW), 100 * mean(imp[, q]), sum(rowSums(imp[, q]) > 0), 100 * mean(imp[, s])))
cat(sprintf("   LPC/LPE set: imputed share in QCs %.2f %%, in samples %.2f %%\n", 100 * mean(imp[LY, q]), 100 * mean(imp[LY, s])))
fill <- function(M) { M[M <= 0 | is.na(M)] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; M }
F0 <- fill(RAW)
trend <- function(Y, log_scale) { x <- R$idx; out <- Y; fit <- Y
  for (i in seq_len(nrow(Y))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = Y[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
    pr <- if (is.null(f)) rep(mean(Y[i, q]), length(x)) else predict(f, data.frame(xx = x)); fit[i, ] <- pr
    out[i, ] <- if (log_scale) Y[i, ] - pr + mean(Y[i, q]) else Y[i, ] / pr * mean(Y[i, q]) }
  list(out = out, fit = fit) }
TL <- trend(log2(F0), TRUE); TR <- trend(F0, FALSE)
# multiplicative drift: on the raw scale the QC trend's amplitude should scale with feature intensity; on the log scale it should not
amp <- function(fit, Y) apply(fit[, q], 1, function(v) diff(range(v))); mu <- rowMeans(F0[, q])
cat(sprintf("drift amplitude vs mean intensity (Spearman, across features): raw scale %.2f | log scale %.2f  (multiplicative drift -> high on raw, near 0 on log)\n",
            cor(amp(TR$fit), mu, method = "spearman"), cor(amp(TL$fit), log2(mu), method = "spearman")))
BR <- log2(pmax(TR$out, min(TR$out[TR$out > 0]) / 2))
pqn <- function(L) { Rf <- apply(L[, q, drop = FALSE], 1, median); sweep(L, 2, apply(L - Rf, 2, median)) }
qn <- function(L) normalizeBetweenArrays(L, method = "quantile")
V <- list(A = qn(TL$out[, s]), B = qn(BR[, s]), C = TL$out[, s], D = sweep(TL$out[, s], 2, apply(TL$out[, s], 2, median)), E = pqn(TL$out)[, s], F = qn(log2(F0)[, s]))   # quantile normalisation across donor samples only
keepG <- rowMeans(imp[, q]) <= 0.2 & rowMeans(imp[, s]) <= 0.2; V$G <- V$A[keepG, ]
d <- sub("[AM]$", "", colnames(V$A)); cd0 <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), x = md[d, "efc_ant"]); ok <- complete.cases(cd0)
tot <- colMeans(TL$out[, s]); cat(sprintf("per-sample mean log2 intensity vs coverage: after drift correction r %+.2f; raw-scale drift correction r %+.2f\n", cor(tot[ok], cd0$x[ok]), cor(colMeans(BR[, s])[ok], cd0$x[ok])))
run <- function(lab, M) { M <- M[, ok]; cd <- cd0[ok, ]; ly <- intersect(LY, rownames(M)); cf <- intersect(CF, rownames(M))
  st <- function(cd) { f <- eBayes(lmFit(M, model.matrix(~ age + sex + x, cd))); t <- f$t[, "x"]; c(nom = sum(f$p.value[, "x"] < 0.05), set = mean(t[ly]) - mean(t)) }
  o <- st(cd); pm <- do.call(rbind, mclapply(seq_len(NPERM), function(i) { c2 <- cd; c2$x <- sample(cd$x); st(c2) }, mc.cores = 6, mc.set.seed = TRUE))
  sc <- colMeans(t(scale(t(M[cf, ])))); r <- cor(resid(lm(sc ~ cd$age + cd$sex)), resid(lm(cd$x ~ cd$age + cd$sex)))
  cat(sprintf("%-62s features %4d | nominal %4d (perm p %.3f) | LPC/LPE set statistic %+.2f (perm p %.3f) | confirmed-LPC/LPE score r %+.2f\n", lab, nrow(M), o["nom"],
              (1 + sum(pm[, "nom"] >= o["nom"])) / (NPERM + 1), o["set"], (1 + sum(abs(pm[, "set"]) >= abs(o["set"]))) / (NPERM + 1), r))
  c(set = unname(o["set"]), p = (1 + sum(abs(pm[, "set"]) >= abs(o["set"]))) / (NPERM + 1)) }
lab <- c(A = "A primary: log2 -> LOESS(log) -> quantile", B = "B LOESS on raw scale (QC-RLSC) -> log2 -> quantile", C = "C log2 -> LOESS -> no normalisation",
         D = "D log2 -> LOESS -> median centring", E = "E log2 -> LOESS -> PQN", F = "F log2 -> no drift correction -> quantile", G = "G primary, features with <=20 % imputed values")
cat("\n"); res <- sapply(names(V), function(k) run(lab[k], V[[k]]))
holds <- all(res["set", c("B", "D", "E")] < 0 & res["p", c("B", "D", "E")] < 0.05)
cat(sprintf("\nREADING RULE: the LPC/LPE result %s an artefact of the processing order (B, D, E all negative with permutation p < 0.05: %s)\n", if (holds) "is NOT" else "MAY BE", holds)); cat("DONE\n"); sink()
