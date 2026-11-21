# Step 2j: per-donor program scores, with mask-derived coverage (out/donor_metadata_masks.csv). Follow-up to 29c at the level of per-donor program scores.
#  (1) Effect sizes: partial correlation (age, sex removed) of each program score with anterior coverage and with BMI, with 95 % confidence intervals,
#      so that a null result can be read as "how large an effect is still compatible with the data".
#  (2) Within-donor coupling: is the inflammatory state of a donor's epicardial fat associated with fibrotic / electrical gene programs in the same donor's myocardium?
#      This link does not depend on how epicardial fat amount is measured.
# Scores: per tissue, TMM log2-CPM of filterByExpr genes, each gene residualised on age + sex and z-scored, score = mean z over the genes of the set.
# Sets are the ones fixed in script 29c; NPPA + NPPB (myocardial stress) is added as a separate two-gene score because the electrical list mixes directions.
# Nulls for (2): (a) Pearson test on donors; (b) background of cross-tissue co-variation, i.e. the same EAT score against 2000 random myocardial gene sets of the same size.
# Pairs tested were written here before the run.
suppressMessages({library(edgeR); library(limma); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "coverage")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
sink(file.path(O, "29d_scores_coupling_masks.log"), split = TRUE)
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
SETS <- c(HS[c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM")],
  list(FIBROSIS_curated = c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A1","FN1","POSTN","TGFB1","TGFB2","CCN2","LOX","LOXL2","MMP2","MMP9","TIMP1","ACTA2","SERPINE1","THBS1","LUM","DCN","FAP","PDGFRB"),
       ELECTRICAL_curated = c("SCN5A","SCN1B","SCN4B","KCNJ2","KCNJ12","KCNH2","KCNQ1","KCNE1","KCND3","KCNIP2","KCNA5","KCNJ11","ABCC9","KCNJ8","KCNK3","CACNA1C","CACNB2","CACNA2D1","RYR2","ATP2A2","PLN","SLC8A1","CASQ2","CAMK2D","GJA1","GJA5","GJC1","HCN4","HCN2","ANK2","DSP","PKP2","NPPA","NPPB"),
       NPPA_NPPB = c("NPPA", "NPPB"), Macrophage_markers = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"), Tcell_markers = c("CD3D","CD3E","CD2","CD8A","CD4","IL7R","CCL5")))
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); cd <- md[D, ]; cd$sex <- factor(cd$sex); B <- model.matrix(~ age + sex, cd)
zres <- function(tt) { s <- paste0(D, tt); y <- DGEList(cnt[, s]); keep <- filterByExpr(y, design = B); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); E <- cpm(y, log = TRUE, prior.count = 2)
  R <- t(scale(t(E - E %*% B %*% solve(crossprod(B)) %*% t(B)))); colnames(R) <- D; list(Z = R, g = s0[match(rownames(R), rownames(cnt))]) }
ZA <- zres("A"); ZM <- zres("M"); score <- function(Z, S) colMeans(Z$Z[which(Z$g %in% S), , drop = FALSE])
SA <- sapply(SETS, function(S) score(ZA, S)); SM <- sapply(SETS, function(S) score(ZM, S))
ci <- function(x, y) { ok <- !is.na(x) & !is.na(y); ct <- cor.test(x[ok], y[ok]); sprintf("%+.2f (%+.2f to %+.2f), p %.3f", ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value) }
res <- function(v) { ok <- !is.na(v); r <- rep(NA, length(v)); r[ok] <- lm.fit(B[ok, , drop = FALSE], v[ok])$residuals; r }
cov_r <- res(cd$efc_ant); bmi_r <- res(cd$bmi)
cat(sprintf("donors %d (coverage available in %d). Scores and exposures are residualised on age and sex.\n", length(D), sum(!is.na(cd$efc_ant))))
cat("\n##### (1) Program score vs anterior coverage and vs BMI: r (95 % CI), p\n")
for (nm in c("EAT", "myocardium")) { S <- if (nm == "EAT") SA else SM; cat(sprintf("--- %s\n   %-34s %-36s %-36s\n", nm, "set", "anterior coverage (n 38)", "BMI (n 39)"))
  for (k in colnames(S)) cat(sprintf("   %-34s %-36s %-36s\n", k, ci(cov_r, S[, k]), ci(bmi_r, S[, k]))) }
cat("\n##### (1b) same, without D57 (BMI 48.8)\n"); w <- D != "D57"
for (nm in c("EAT", "myocardium")) { S <- if (nm == "EAT") SA else SM; cat(sprintf("--- %s\n", nm)); for (k in c("INFLAMMATORY_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "FIBROSIS_curated", "ELECTRICAL_curated", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS")) cat(sprintf("   %-34s %-36s %-36s\n", k, ci(cov_r[w], S[w, k]), ci(bmi_r[w], S[w, k]))) }
cat("\n##### (2) Within-donor coupling: EAT program score vs myocardial program score (n 39)\n")
cat("   columns: r (95 % CI), p | background r of the same EAT score against 2000 random myocardial sets of equal size: median, 2.5-97.5 % | share of random sets with |r| at least as large\n")
pairs <- expand.grid(eat = c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "Macrophage_markers", "ADIPOGENESIS"), myo = c("FIBROSIS_curated", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "ELECTRICAL_curated", "NPPA_NPPB", "INFLAMMATORY_RESPONSE", "OXIDATIVE_PHOSPHORYLATION"), stringsAsFactors = FALSE)
OUT <- list(); for (i in seq_len(nrow(pairs))) { a <- SA[, pairs$eat[i]]; m <- SM[, pairs$myo[i]]; k <- sum(ZM$g %in% SETS[[pairs$myo[i]]]); bg <- replicate(2000, cor(a, colMeans(ZM$Z[sample(nrow(ZM$Z), k), , drop = FALSE]))); ct <- cor.test(a, m)
  OUT[[i]] <- data.frame(eat = pairs$eat[i], myo = pairs$myo[i], r = ct$estimate, lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value, bg_median = median(bg), bg_lo = quantile(bg, 0.025), bg_hi = quantile(bg, 0.975), bg_share = mean(abs(bg) >= abs(ct$estimate)), row.names = NULL) }
OUT <- do.call(rbind, OUT); for (m in unique(OUT$myo)) { cat(sprintf("--- myocardium: %s\n", m)); o <- OUT[OUT$myo == m, ]
  for (i in seq_len(nrow(o))) cat(sprintf("   EAT %-28s r %+.2f (%+.2f to %+.2f), p %.3f | background %+.2f, %+.2f to %+.2f | share %.3f\n", o$eat[i], o$r[i], o$lo[i], o$hi[i], o$p[i], o$bg_median[i], o$bg_lo[i], o$bg_hi[i], o$bg_share[i])) }
write.csv(OUT, file.path(O, "cross_tissue_coupling_masks.csv"), row.names = FALSE)
cat("\n##### (2b) same-program coupling across tissues, for reference: r (95 % CI), p\n"); for (k in colnames(SA)) cat(sprintf("   %-34s %s\n", k, ci(SA[, k], SM[, k])))
# (3) Robustness of the coupling. A shared donor-level state (agonal inflammation, RNA quality) or tissue admixture could produce the same pattern, so each is added as a covariate.
qc <- read.csv(file.path(OUT_DIR, "rna_library_qc.csv"), row.names = 1); qc$nofeat <- qc$N_noFeature_rev / (qc$N_noFeature_rev + qc$counts_rev)
adipo_in_myo <- score(ZM, c("ADIPOQ", "PLIN1", "PLIN4", "CIDEC", "LEP")); cm_in_eat <- score(ZA, c("MYH7", "TNNT2", "MYL2", "ACTC1", "MB"))
cv <- data.frame(bmi = cd$bmi, htn = cd$htn, cad = cd$cad, diabetes = cd$diabetes, brain_death = as.numeric(cd$cod == "Brain Death"), uniqA = qc[paste0(D, "A"), "uniq_pct"], uniqM = qc[paste0(D, "M"), "uniq_pct"], nofA = qc[paste0(D, "A"), "nofeat"], nofM = qc[paste0(D, "M"), "nofeat"], adipo_in_myo = adipo_in_myo, cm_in_eat = cm_in_eat, cov = cd$efc_ant, row.names = D)
pc <- function(a, m, vars, keep = rep(TRUE, length(D))) { X <- cbind(1, as.matrix(cv[, vars, drop = FALSE])); ok <- keep & complete.cases(X); if (length(vars)) { a <- lm.fit(X[ok, , drop = FALSE], a[ok])$residuals; m <- lm.fit(X[ok, , drop = FALSE], m[ok])$residuals } else { a <- a[ok]; m <- m[ok] }
  r <- cor(a, m); df <- sum(ok) - 2 - length(vars); tt <- r * sqrt(df / (1 - r^2)); sprintf("%+.2f (n %d, p %.3f)", r, sum(ok), 2 * pt(-abs(tt), df)) }
cat(sprintf("\n##### (3) Robustness of the coupling of the EAT inflammatory-response score with myocardial scores: partial r (n, p)\n   admixture indicators: adipocyte-marker score in the myocardial library vs EAT inflammatory score r %+.2f; cardiomyocyte-marker score in the EAT library vs EAT inflammatory score r %+.2f\n",
            cor(adipo_in_myo, SA[, "INFLAMMATORY_RESPONSE"]), cor(cm_in_eat, SA[, "INFLAMMATORY_RESPONSE"])))
adj <- list("age + sex only (as above)" = character(0), "+ BMI" = "bmi", "+ BMI, hypertension, CAD, diabetes" = c("bmi", "htn", "cad", "diabetes"), "+ cause of death (brain death vs other)" = "brain_death", "+ unique-mapping % of both libraries" = c("uniqA", "uniqM"),
            "+ no-feature read fraction of both libraries" = c("nofA", "nofM"), "+ admixture indicators" = c("adipo_in_myo", "cm_in_eat"), "+ anterior coverage" = "cov", "+ all of the above except comorbidities" = c("bmi", "brain_death", "uniqA", "uniqM", "nofA", "nofM", "adipo_in_myo", "cm_in_eat"))
tg <- c("INFLAMMATORY_RESPONSE", "FIBROSIS_curated", "EPITHELIAL_MESENCHYMAL_TRANSITION", "ELECTRICAL_curated", "OXIDATIVE_PHOSPHORYLATION"); a <- SA[, "INFLAMMATORY_RESPONSE"]
cat(sprintf("   %-46s %s\n", "adjustment", paste(sprintf("%-24s", sub("EPITHELIAL_MESENCHYMAL_TRANSITION", "EMT", sub("OXIDATIVE_PHOSPHORYLATION", "OXPHOS", tg))), collapse = "")))
for (k in names(adj)) cat(sprintf("   %-46s %s\n", k, paste(sprintf("%-24s", sapply(tg, function(m) pc(a, SM[, m], adj[[k]]))), collapse = "")))
cat(sprintf("   %-46s %s\n", "without D57", paste(sprintf("%-24s", sapply(tg, function(m) pc(a, SM[, m], character(0), keep = D != "D57"))), collapse = "")))
cat(sprintf("   %-46s %s\n", "Spearman", paste(sprintf("%-24s", sapply(tg, function(m) sprintf("%+.2f", cor(a, SM[, m], method = "spearman")))), collapse = "")))
cat(sprintf("   %-46s %s\n", "leave-one-donor-out range of r", paste(sprintf("%-24s", sapply(tg, function(m) { l <- sapply(seq_along(D), function(i) cor(a[-i], SM[-i, m])); sprintf("%+.2f to %+.2f", min(l), max(l)) })), collapse = "")))
cat("DONE\n"); sink()
