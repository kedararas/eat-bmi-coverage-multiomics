# Step 6c (written before the run): do genes that make, consume or recycle lysophospholipids track epicardial fat coverage?
# Motivation: LPC/LPE are lower with higher coverage in the untargeted EAT data (script 63). Readings: faster consumption (autotaxin -> LPA; re-acylation),
# slower production (phospholipase A2), or dilution by composition.
# Pre-specification
#   Genes (11): ENPP2 (autotaxin); PLA2G2A, PLA2G7, PLA2G4A (phospholipases A2); LPCAT1, LPCAT2, LPCAT3, LPCAT4, MBOAT1, MBOAT2 (re-acylation);
#     MFSD2A (LPC transporter).
#   Primary: EAT, 38 transcriptome donors with mask-derived anterior coverage. Expression = TMM log2-CPM (filterByExpr), residualised on age and sex;
#     coverage residualised on age and sex; Pearson r with 95 % CI; label-permutation p (10,000). Bonferroni threshold 0.05/11 = 0.0045.
#   Predictions: consumption -> ENPP2 or LPCAT/MBOAT genes positive with coverage; production -> PLA2 genes negative; composition -> no gene moves.
#   Secondary: (a) the same genes against BMI; (b) coverage adjusted for the reference-derived adipocyte marker score (script 99b); (c) without donors with
#     structural heart disease; (d) in the donors with both data types, each gene against a donor-level LPC/LPE score (mean z of the 14 MSE-confirmed
#     features, script 65; same untargeted processing as script 64).
# Untargeted processing (as in script 41c): half-minimum fill on raw intensities -> QC-LOESS ratio drift correction on raw (trend fitted to the
# pooled-QC runs and predicted at every run) -> quantile normalisation on raw -> log2. Matrices are held in log2 between steps; each step operates on 2^L.
suppressMessages({library(edgeR); library(limma); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261027)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "annotation")
sink(file.path(O, "66_lysophospholipid_genes.log"), split = TRUE)
GENES <- c("ENPP2", "PLA2G2A", "PLA2G7", "PLA2G4A", "LPCAT1", "LPCAT2", "LPCAT3", "LPCAT4", "MBOAT1", "MBOAT2", "MFSD2A")
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); ch <- read.csv(file.path(OUT_DIR, "cardiac_history.csv")); EX <- ch$donor[ch$structural_disease == "yes"]
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE))
sym <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); cd <- md[D, ]; cd$sex <- factor(cd$sex); B <- model.matrix(~ age + sex, cd)
y <- DGEList(cnt[, paste0(D, "A")]); keep <- filterByExpr(y, design = B); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); E <- cpm(y, log = TRUE, prior.count = 2)
g <- sym[match(rownames(E), rownames(cnt))]; idx <- sapply(GENES, function(s) { i <- which(g == s); if (length(i)) i[which.max(rowMeans(E[i, , drop = FALSE]))] else NA })
cat("genes passing the expression filter in EAT:", paste(GENES[!is.na(idx)], collapse = ", "), "| not expressed:", paste(GENES[is.na(idx)], collapse = ", "), "\n")
res <- function(v, M = B) { ok <- !is.na(v); r <- rep(NA, length(v)); r[ok] <- lm.fit(M[ok, , drop = FALSE], v[ok])$residuals; r }
X <- t(apply(E[na.omit(idx), , drop = FALSE], 1, res)); rownames(X) <- GENES[!is.na(idx)]; colnames(X) <- D
test <- function(x, lab, donors = D, cov = NULL) { k <- donors[!is.na(x[donors])]; out <- list()
  for (gn in rownames(X)) { yv <- X[gn, k]; xv <- x[k]; if (!is.null(cov)) { Z <- cbind(1, cov[k]); yv <- lm.fit(Z, yv)$residuals; xv <- lm.fit(Z, xv)$residuals }
    ct <- cor.test(yv, xv); pr <- replicate(10000, cor(yv, sample(xv))); out[[gn]] <- data.frame(analysis = lab, gene = gn, n = length(k), r = ct$estimate, lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value, perm_p = (1 + sum(abs(pr) >= abs(ct$estimate))) / 10001) }
  o <- do.call(rbind, out); cat(sprintf("\n##### %s\n", lab)); for (i in seq_len(nrow(o))) cat(sprintf("   %-8s r %+.2f (%+.2f to %+.2f), p %.4f, permutation p %.4f%s\n", o$gene[i], o$r[i], o$lo[i], o$hi[i], o$p[i], o$perm_p[i], ifelse(o$perm_p[i] < 0.0045, "  *Bonferroni", ""))); o }
cov <- setNames(res(md[D, "efc_ant"]), D); bmi <- setNames(res(md[D, "bmi"]), D)
R1 <- test(cov, "PRIMARY: EAT expression vs anterior coverage (n 38)")
R2 <- test(bmi, "secondary (a): vs BMI (n 39)")
AS <- read.csv(file.path(O, "..", "composition", "P8_EAT_reference_marker_scores.csv"), row.names = 1); ad <- setNames(AS[D, "Adipocyte"], D)
R3 <- test(cov, "secondary (b): vs coverage, adjusted for the adipocyte marker score", cov = ad)
R4 <- test(cov, "secondary (c): vs coverage, without structural heart disease", donors = setdiff(D, EX))
# (d) donor-level LPC/LPE score from the untargeted data
U <- file.path(OUT_DIR, "untargeted"); conf <- read.csv(file.path(O, "EAT_lysophospholipid_MSE_check.csv")); CF <- conf$feature[conf$result == "confirmed"]
lm_ <- function(mode) { Xx <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); Rr <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(Xx[, Rr$col]); rownames(M) <- Xx$feature; list(M = M, R = Rr) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcl <- function(L, Rr) { qq <- Rr$type == "QC"; x <- Rr$idx; out <- L; for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, qq], xx = x[qq]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL); pr <- if (is.null(f)) rep(mean(2^L[i, qq]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, qq])) }; out }
P <- lm_("POS"); Ng <- lm_("NEG"); s <- P$R$type == "sample"; LP <- prep(P$M); LN <- prep(Ng$M); colnames(LP) <- colnames(LN) <- ifelse(s, P$R$donor_sample, paste0("QC", P$R$idx))
UQ <- log2(normalizeBetweenArrays(2^rbind(qcl(LP, P$R), qcl(LN, Ng$R))[, s], method = "quantile")); colnames(UQ) <- sub("[AM]$", "", colnames(UQ))
ls <- colMeans(t(scale(t(UQ[CF, ])))); both <- intersect(D, names(ls)); lsr <- setNames(rep(NA, length(D)), D); lsr[both] <- res(ls[both], B[match(both, D), , drop = FALSE])
cat(sprintf("\nLPC/LPE score (14 confirmed features) vs coverage in the %d donors with both data types: r %+.2f\n", length(both), cor(lsr[both], cov[both], use = "p")))
R5 <- test(lsr, sprintf("secondary (d): EAT expression vs donor LPC/LPE score (n %d)", length(both)), donors = both)
write.csv(rbind(R1, R2, R3, R4, R5), file.path(O, "lysophospholipid_genes.csv"), row.names = FALSE); cat("DONE\n"); sink()
