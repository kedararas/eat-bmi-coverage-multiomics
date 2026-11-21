# Figures, step 1: per-donor quantities needed to draw the manuscript figures. No new test is introduced here:
# every quantity is computed exactly as in the script named beside it, with mask-derived coverage (out/donor_metadata_masks.csv).
#   program scores per donor and tissue            as in 29d (TMM log2-CPM, residualised on age + sex, z-scored, mean over the set)
#   coupling of the EAT inflammatory score          as in 29d section (3): unadjusted, with eight covariates together, leave-one-donor-out
#   marker scores (adipocyte, fibroblast, ...)      as in 24 (VST, z-scored, mean over the markers), 39 donors
#   per-sample untargeted intensity, EAT            as in 41c (QC-LOESS drift corrected, mean log2 over features)
#   lipid class statistics vs anterior coverage     as in 34
# Untargeted processing (as in script 41c): half-minimum fill on raw intensities -> QC-LOESS ratio drift correction on raw (trend fitted to the
# pooled-QC runs and predicted at every run) -> quantile normalisation on raw -> log2. Matrices are held in log2 between steps; each step operates on 2^L.
suppressMessages({library(edgeR); library(limma); library(DESeq2); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261008)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(FIG_DIR, "data"); dir.create(O, recursive = TRUE, showWarnings = FALSE)
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
SETS <- c(HS[c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM")],
  list(FIBROSIS_curated = c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A1","FN1","POSTN","TGFB1","TGFB2","CCN2","LOX","LOXL2","MMP2","MMP9","TIMP1","ACTA2","SERPINE1","THBS1","LUM","DCN","FAP","PDGFRB"),
       ELECTRICAL_curated = c("SCN5A","SCN1B","SCN4B","KCNJ2","KCNJ12","KCNH2","KCNQ1","KCNE1","KCND3","KCNIP2","KCNA5","KCNJ11","ABCC9","KCNJ8","KCNK3","CACNA1C","CACNB2","CACNA2D1","RYR2","ATP2A2","PLN","SLC8A1","CASQ2","CAMK2D","GJA1","GJA5","GJC1","HCN4","HCN2","ANK2","DSP","PKP2","NPPA","NPPB"),
       Macrophage_markers = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"), Tcell_markers = c("CD3D","CD3E","CD2","CD8A","CD4","IL7R","CCL5")))
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); cd <- md[D, ]; cd$sex <- factor(cd$sex); B <- model.matrix(~ age + sex, cd)
zres <- function(tt) { s <- paste0(D, tt); y <- DGEList(cnt[, s]); keep <- filterByExpr(y, design = B); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); E <- cpm(y, log = TRUE, prior.count = 2)
  R <- t(scale(t(E - E %*% B %*% solve(crossprod(B)) %*% t(B)))); colnames(R) <- D; list(Z = R, g = s0[match(rownames(R), rownames(cnt))]) }
ZA <- zres("A"); ZM <- zres("M"); score <- function(Z, S) colMeans(Z$Z[which(Z$g %in% S), , drop = FALSE])
SA <- sapply(SETS, function(S) score(ZA, S)); SM <- sapply(SETS, function(S) score(ZM, S))
res <- function(v) { ok <- !is.na(v); r <- rep(NA, length(v)); r[ok] <- lm.fit(B[ok, , drop = FALSE], v[ok])$residuals; r }
out <- data.frame(donor = D, age = cd$age, sex = cd$sex, bmi = cd$bmi, coverage_anterior = cd$efc_ant, coverage_posterior = cd$efc_post, bmi_resid = res(cd$bmi), coverage_anterior_resid = res(cd$efc_ant))
colnames(SA) <- paste0("EAT_", colnames(SA)); colnames(SM) <- paste0("MYO_", colnames(SM)); write.csv(cbind(out, round(SA, 5), round(SM, 5)), file.path(O, "program_scores_per_donor.csv"), row.names = FALSE)
# coupling robustness, as in 29d (3)
qc <- read.csv(file.path(OUT_DIR, "rna_library_qc.csv"), row.names = 1); qc$nofeat <- qc$N_noFeature_rev / (qc$N_noFeature_rev + qc$counts_rev)
cv <- data.frame(bmi = cd$bmi, brain_death = as.numeric(cd$cod == "Brain Death"), uniqA = qc[paste0(D, "A"), "uniq_pct"], uniqM = qc[paste0(D, "M"), "uniq_pct"], nofA = qc[paste0(D, "A"), "nofeat"], nofM = qc[paste0(D, "M"), "nofeat"],
                 adipo_in_myo = score(ZM, c("ADIPOQ", "PLIN1", "PLIN4", "CIDEC", "LEP")), cm_in_eat = score(ZA, c("MYH7", "TNNT2", "MYL2", "ACTC1", "MB")), row.names = D)
a <- SA[, "EAT_INFLAMMATORY_RESPONSE"]; tg <- c("INFLAMMATORY_RESPONSE", "FIBROSIS_curated", "EPITHELIAL_MESENCHYMAL_TRANSITION", "ELECTRICAL_curated", "OXIDATIVE_PHOSPHORYLATION")
cp <- do.call(rbind, lapply(tg, function(m) { y <- SM[, paste0("MYO_", m)]; ct <- cor.test(a, y); X <- cbind(1, as.matrix(cv)); ra <- lm.fit(X, a)$residuals; ry <- lm.fit(X, y)$residuals; r2 <- cor(ra, ry); df <- length(D) - 2 - ncol(cv)
  se <- 1 / sqrt(df - 1); l <- sapply(seq_along(D), function(i) cor(a[-i], y[-i])); k <- sum(ZM$g %in% SETS[[m]]); bg <- replicate(2000, cor(a, colMeans(ZM$Z[sample(nrow(ZM$Z), k), , drop = FALSE])))
  data.frame(myocardial_score = m, r = ct$estimate, lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value, r_adjusted = r2, adj_lo = tanh(atanh(r2) - 1.96 * se), adj_hi = tanh(atanh(r2) + 1.96 * se), p_adjusted = 2 * pt(-abs(r2 * sqrt(df / (1 - r2^2))), df),
             loo_min = min(l), loo_max = max(l), null_median = median(bg), null_lo = quantile(bg, 0.025), null_hi = quantile(bg, 0.975), null_share = mean(abs(bg) >= abs(ct$estimate)), row.names = NULL) }))
write.csv(cp, file.path(O, "coupling_EAT_inflammatory.csv"), row.names = FALSE); print(cp[, 1:11], digits = 2)
# marker scores, as in 24
sym <- function(e) unname(mapIds(org.Hs.eg.db, keys = e, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
markers <- list(Fibroblast = c("COL1A1","COL1A2","DCN","LUM","PDGFRA","FAP","THY1"), Adipocyte = c("ADIPOQ","LEP","PLIN1","FABP4","CFD","LPL","PPARG"), Cardiomyocyte = c("TNNT2","MYH6","MYH7","ACTC1","TNNI3","MYL2","NPPA"), Macrophage = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"))
mk <- data.frame(donor = D, bmi = cd$bmi)
for (tt in c("A", "M")) { c2 <- cd; rownames(c2) <- paste0(D, tt); c2$age <- c2$age - mean(c2$age); c2$bmi <- c2$bmi - mean(c2$bmi); y <- cnt[, rownames(c2)]; keep <- filterByExpr(DGEList(y), design = model.matrix(~ age + sex + bmi, c2))
  v <- assay(vst(DESeqDataSetFromMatrix(y[keep, ], c2, ~ age + sex + bmi), blind = TRUE)); s <- sym(rownames(v)); k <- !is.na(s) & !duplicated(s); v <- v[k, ]; rownames(v) <- s[k]; z <- t(scale(t(v)))
  for (m in names(markers)) { sc <- colMeans(z[intersect(markers[[m]], rownames(z)), , drop = FALSE]); mk[[paste0(ifelse(tt == "A", "EAT_", "MYO_"), m)]] <- round(sc, 5); cat(sprintf("marker %s %s vs BMI r %+.2f\n", tt, m, cor(sc, cd$bmi))) } }
write.csv(mk, file.path(O, "marker_scores_per_donor.csv"), row.names = FALSE)
# untargeted per-sample intensity, EAT, as in 41c
U <- file.path(OUT_DIR, "untargeted"); lm_ <- function(mode) { X <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); R <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(X[, R$col]); list(M = M, R = R) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcloess <- function(L, R) { q <- R$type == "QC"; x <- R$idx; out <- L; for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, q], xx = x[q]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL)
  pr <- if (is.null(f)) rep(mean(2^L[i, q]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, q])) }; out }
P <- lm_("POS"); N <- lm_("NEG"); s <- P$R$type == "sample"; corr <- rbind(qcloess(prep(P$M), P$R), qcloess(prep(N$M), N$R))[, s]; d <- sub("A$", "", P$R$donor_sample[s])
ui <- data.frame(donor = d, mean_log2_intensity = colMeans(corr), coverage_anterior = md[d, "efc_ant"], bmi = md[d, "bmi"]); write.csv(ui, file.path(O, "untargeted_intensity_EAT.csv"), row.names = FALSE)
cat(sprintf("untargeted EAT mean intensity vs anterior coverage r %.2f (n %d)\n", cor(ui$mean_log2_intensity, ui$coverage_anterior, use = "p"), sum(!is.na(ui$coverage_anterior))))
# lipid class statistics vs anterior coverage, as in 34
T <- file.path(OUT_DIR, "targeted"); lipid_class <- function(n) ifelse(grepl("_AC\\(|carnitine", n, ignore.case = TRUE), "AC", ifelse(grepl("^TAG", n), "TAG", sub("\\(.*$", "", n)))
L <- log2(as.matrix(read.csv(file.path(T, "lipid_EAT_data_with_ids.csv"), row.names = 1, check.names = FALSE))); cl <- lipid_class(rownames(L)); nonl <- rownames(L)[grepl("^IS_|Dimethylarginine|^Cholesterol$", rownames(L))]; ac <- rownames(L)[cl == "AC"]
L <- L[!rownames(L) %in% c(nonl, ac[!grepl("_AC\\(", ac)]), ]; cl <- lipid_class(rownames(L)); CM <- do.call(rbind, lapply(split(seq_len(nrow(L)), cl), function(i) colMeans(L[i, , drop = FALSE])))
lc <- do.call(rbind, lapply(c("efc_ant", "bmi"), function(e) { d <- sub("A$", "", colnames(CM)); c3 <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), x = md[d, e]); ok <- complete.cases(c3)
  tt <- topTable(eBayes(lmFit(CM[, ok], model.matrix(~ age + sex + x, c3[ok, ]))), coef = "x", number = Inf, sort.by = "none"); data.frame(exposure = e, class = rownames(tt), n_species = as.integer(table(cl)[rownames(tt)]), t = tt$t, p = tt$P.Value, fdr = tt$adj.P.Val) }))
write.csv(lc, file.path(O, "lipid_class_tests_EAT.csv"), row.names = FALSE); cat("DONE\n")
