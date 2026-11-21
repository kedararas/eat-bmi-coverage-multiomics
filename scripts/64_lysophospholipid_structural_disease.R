# Step 6b (written before the run): does the lysophospholipid result of script 63 hold without donors with structural heart disease?
# Exclusion as in script 96 (out/cardiac_history.csv, structural_disease == "yes").
# Pre-specification
#   Feature set: the 88 EAT untargeted features with at least one LIPID MAPS LPC [GP0105] or LPE [GP0205] candidate (out/annotation, script 63), fixed from that run.
#   Data and model exactly as script 96 S4 / 41c: QC-LOESS drift correction, quantile normalisation across all samples, then limma
#   log2 ~ age + sex + anterior coverage (mask-derived), in (a) all 44 donors with coverage and (b) without structural-disease donors.
#   Primary statistic: set statistic = mean t of the 88 features minus mean t of all 4,876 features (as for the gene programs), with a label-permutation p
#   (1,000 permutations of coverage; two-sided). Secondary: count of the 88 features with P < 0.05 and t < 0, with its own permutation p; Fisher share
#   against all features (descriptive).
#   Targeted lipidome (script 34 model, cleaned EAT lipid species): LPC and LPE class-mean t with permutation p, and the number of LPC/LPE species with t < 0,
#   in the same two donor sets.
#   Decision rule, fixed now: the untargeted lysophospholipid result "holds" without structural-disease donors if the set statistic is negative with
#   permutation p < 0.05 in set (b).
# Untargeted processing (as in script 41c): half-minimum fill on raw intensities -> QC-LOESS ratio drift correction on raw (trend fitted to the
# pooled-QC runs and predicted at every run) -> quantile normalisation on raw -> log2. Matrices are held in log2 between steps; each step operates on 2^L.
suppressMessages({library(limma); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261027)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R"))
O <- file.path(OUT_DIR, "annotation"); U <- file.path(OUT_DIR, "untargeted"); TG <- file.path(OUT_DIR, "targeted"); NPERM <- 1000
sink(file.path(O, "64_lysophospholipid_structural_disease.log"), split = TRUE)
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); ch <- read.csv(file.path(OUT_DIR, "cardiac_history.csv")); EX <- ch$donor[ch$structural_disease == "yes"]
cand <- read.csv(file.path(O, "EAT_untargeted_candidates_long.csv")); LY <- unique(cand$feature[grepl("GP0105|GP0205", cand$sub_class)]); cat(sprintf("lysophospholipid-candidate features: %d\n", length(LY)))
lm_ <- function(mode) { X <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); Rr <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(X[, Rr$col]); rownames(M) <- X$feature; list(M = M, R = Rr) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcl <- function(L, Rr) { qq <- Rr$type == "QC"; x <- Rr$idx; out <- L; for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, qq], xx = x[qq]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL); pr <- if (is.null(f)) rep(mean(2^L[i, qq]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, qq])) }; out }
P <- lm_("POS"); Ng <- lm_("NEG"); s <- P$R$type == "sample"; LP <- prep(P$M); LN <- prep(Ng$M); colnames(LP) <- colnames(LN) <- ifelse(s, P$R$donor_sample, paste0("QC", P$R$idx))
UQ <- log2(normalizeBetweenArrays(2^rbind(qcl(LP, P$R), qcl(LN, Ng$R))[, s], method = "quantile")); stopifnot(all(LY %in% rownames(UQ)))
fitT <- function(M, cd) eBayes(lmFit(M, model.matrix(~ age + sex + x, cd)))
unt <- function(label, drop) { d <- sub("[AM]$", "", colnames(UQ)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), x = md[d, "efc_ant"]); ok <- complete.cases(cd) & !(d %in% drop); M <- UQ[, ok]; cd <- cd[ok, ]
  stat <- function(cd) { f <- fitT(M, cd); t <- f$t[, "x"]; p <- f$p.value[, "x"]; c(set = mean(t[LY]) - mean(t), down = sum(p[LY] < 0.05 & t[LY] < 0), nom = sum(p < 0.05), lynom = sum(p[LY] < 0.05)) }
  o <- stat(cd); pm <- do.call(rbind, mclapply(seq_len(NPERM), function(i) { c2 <- cd; c2$x <- sample(cd$x); stat(c2) }, mc.cores = 6, mc.set.seed = TRUE))
  ps <- (1 + sum(abs(pm[, "set"]) >= abs(o["set"]))) / (NPERM + 1); pd <- (1 + sum(pm[, "down"] >= o["down"])) / (NPERM + 1)
  fe <- fisher.test(matrix(c(o["lynom"], length(LY) - o["lynom"], o["nom"] - o["lynom"], nrow(M) - length(LY) - (o["nom"] - o["lynom"])), 2))
  cat(sprintf("UNTARGETED %-38s n %d | set statistic %+.3f, permutation p %.4f | LPC/LPE features P<0.05 and lower: %d of %d (permutation p %.4f) | nominal overall %d of %d | Fisher OR %.2f, p %.2g\n",
              label, ncol(M), o["set"], ps, o["down"], length(LY), pd, o["nom"], nrow(M), fe$estimate, fe$p.value))
  c(set = unname(o["set"]), p = ps) }
a <- unt("all donors with coverage", character(0)); b <- unt("without structural heart disease", EX)
lipid_class <- function(n) ifelse(grepl("_AC\\(|carnitine", n, ignore.case = TRUE), "AC", ifelse(grepl("^TAG", n), "TAG", sub("\\(.*$", "", n)))
L <- log2(as.matrix(read.csv(file.path(TG, "lipid_EAT_data_with_ids.csv"), row.names = 1, check.names = FALSE))); cl <- lipid_class(rownames(L))
L <- L[!(grepl("^IS_|Dimethylarginine|^Cholesterol$", rownames(L)) | (cl == "AC" & !grepl("_AC\\(", rownames(L)))), ]; cl <- lipid_class(rownames(L))
tgt <- function(label, drop) { d <- sub("[AM]$", "", colnames(L)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), x = md[d, "efc_ant"]); ok <- complete.cases(cd) & !(d %in% drop); M <- L[, ok]; cd <- cd[ok, ]
  C <- rbind(LPC = colMeans(M[cl == "LPC", ]), LPE = colMeans(M[cl == "LPE", ])); tc <- fitT(C, cd)$t[, "x"]; ts <- fitT(M[cl %in% c("LPC", "LPE"), ], cd)$t[, "x"]
  pm <- replicate(NPERM, { c2 <- cd; c2$x <- sample(cd$x); fitT(C, c2)$t[, "x"] }); pp <- sapply(1:2, function(k) (1 + sum(abs(pm[k, ]) >= abs(tc[k]))) / (NPERM + 1))
  cat(sprintf("TARGETED   %-38s n %d | LPC class t %+.2f (permutation p %.3f) | LPE class t %+.2f (permutation p %.3f) | LPC/LPE species with t < 0: %d of %d\n", label, ncol(M), tc[1], pp[1], tc[2], pp[2], sum(ts < 0), length(ts))) }
tgt("all donors with coverage", character(0)); tgt("without structural heart disease", EX)
cat(sprintf("\nDECISION RULE: the untargeted lysophospholipid result %s without structural-disease donors\n", if (b["set"] < 0 && b["p"] < 0.05) "HOLDS" else "DOES NOT HOLD")); cat("DONE\n"); sink()
