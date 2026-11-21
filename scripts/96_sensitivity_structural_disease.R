# Sensitivity analysis (written before the run): do the main results hold without donors with recorded structural heart disease?
# Exclusion, fixed before the run (out/cardiac_history.csv, from the donor workbook's 'Original' sheet): recorded myocardial infarction or ischaemic disease, heart failure or
# cardiomyopathy, or left-ventricular ejection fraction below 0.40. Transcriptome set: D01, D02, D06, D07, D11, D48 removed (39 -> 33; 32 with coverage).
# Metabolite set: D01, D02, D06, D07, D09, D40, D48 removed (47 -> 40).
# Results repeated, each exactly as in the script named:
#   S1 coverage vs gene programs, both tissues (29c): limma-voom set statistic, Smith donor permutation, mask-derived anterior coverage
#   S2 BMI vs gene programs in epicardial fat (28b): same statistic and permutation
#   S3 coupling of the inflammatory-response score between epicardial fat and myocardium (29d)
#   S4 anterior coverage vs the EAT targeted metabolome (33c, deduplicated + median normalised) and untargeted metabolome (41c, drift corrected + quantile normalised)
# 1,000 permutations for S1, S2 and S4 targeted; 500 for untargeted. Full-cohort values are in the logs of the scripts named.
# Untargeted processing (as in script 41c): half-minimum fill on raw intensities -> QC-LOESS ratio drift correction on raw (trend fitted to the
# pooled-QC runs and predicted at every run) -> quantile normalisation on raw -> log2. Matrices are held in log2 between steps; each step operates on 2^L.
suppressMessages({library(edgeR); library(limma); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261009)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "sensitivity"); dir.create(O, showWarnings = FALSE)
sink(file.path(O, "96_sensitivity_structural_disease.log"), split = TRUE); NPERM <- 1000
md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); ch <- read.csv(file.path(OUT_DIR, "cardiac_history.csv")); EX <- ch$donor[ch$structural_disease == "yes"]; cat("excluded donors:", EX, "\n")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
SETS <- c(HS[c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM")],
  list(FIBROSIS_curated = c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A1","FN1","POSTN","TGFB1","TGFB2","CCN2","LOX","LOXL2","MMP2","MMP9","TIMP1","ACTA2","SERPINE1","THBS1","LUM","DCN","FAP","PDGFRB"),
       ELECTRICAL_curated = c("SCN5A","SCN1B","SCN4B","KCNJ2","KCNJ12","KCNH2","KCNQ1","KCNE1","KCND3","KCNIP2","KCNA5","KCNJ11","ABCC9","KCNJ8","KCNK3","CACNA1C","CACNB2","CACNA2D1","RYR2","ATP2A2","PLN","SLC8A1","CASQ2","CAMK2D","GJA1","GJA5","GJC1","HCN4","HCN2","ANK2","DSP","PKP2","NPPA","NPPB"),
       Macrophage_markers = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"), Tcell_markers = c("CD3D","CD3E","CD2","CD8A","CD4","IL7R","CCL5"), Fibroblast_markers = c("COL1A1","COL1A2","DCN","LUM","PDGFRA","FAP","THY1")))
D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); D <- setdiff(D39, EX)
prog <- function(tt, expo, donors) { donors <- donors[!is.na(md[donors, expo])]; cd <- md[donors, ]; cd$sex <- factor(cd$sex); base <- model.matrix(~ age + sex, cd); X <- cbind(base, x = cd[[expo]])
  y <- DGEList(cnt[, paste0(donors, tt)]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); v <- voom(y, X); g <- s0[match(rownames(v), rownames(cnt))]; ok <- !is.na(g)
  st <- function(Xp) { t <- eBayes(lmFit(v, Xp))$t[ok, "x"]; sapply(SETS, function(S) mean(t[g[ok] %in% S]) - mean(t)) }; ft <- eBayes(lmFit(v, X)); obs <- st(X); f0 <- lm.fit(base, cd[[expo]])
  nul <- do.call(cbind, mclapply(seq_len(NPERM), function(i) { Xp <- X; Xp[, "x"] <- f0$fitted.values + sample(f0$residuals); st(Xp) }, mc.cores = 6, mc.set.seed = TRUE))
  p <- sapply(names(obs), function(k) (1 + sum(abs(nul[k, ] - median(nul[k, ])) >= abs(obs[k] - median(nul[k, ])))) / (NPERM + 1))
  data.frame(tissue = ifelse(tt == "A", "EAT", "myocardium"), exposure = expo, n = length(donors), set = names(obs), stat = round(obs, 3), perm_p = round(p, 4), genes_fdr10 = sum(topTable(ft, coef = "x", number = Inf)$adj.P.Val < 0.1), row.names = NULL) }
R <- rbind(prog("A", "efc_ant", D), prog("M", "efc_ant", D), prog("A", "bmi", D)); write.csv(R, file.path(O, "programs_without_structural_disease.csv"), row.names = FALSE)
for (k in list(c("EAT", "efc_ant"), c("myocardium", "efc_ant"), c("EAT", "bmi"))) { r <- R[R$tissue == k[1] & R$exposure == k[2], ]; o <- r[order(r$perm_p), ]
  cat(sprintf("\n%s %s vs gene programs: %s, n %d | genes at FDR<0.1 %d | sets with permutation p < 0.05: %d of %d | lowest: %s\n", ifelse(k[2] == "bmi", "S2", "S1"), k[2], k[1], r$n[1], r$genes_fdr10[1], sum(r$perm_p < 0.05), nrow(r), paste(sprintf("%s %+.2f p %.3f", o$set[1:3], o$stat[1:3], o$perm_p[1:3]), collapse = "; ")))
  if (k[2] == "bmi") for (s in c("ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE")) cat(sprintf("   %-28s mean-t %+.3f, permutation p %.3f\n", s, r$stat[r$set == s], r$perm_p[r$set == s])) }
# S3 coupling
cd <- md[D, ]; cd$sex <- factor(cd$sex); B <- model.matrix(~ age + sex, cd)
zres <- function(tt) { y <- DGEList(cnt[, paste0(D, tt)]); keep <- filterByExpr(y, design = B); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); E <- cpm(y, log = TRUE, prior.count = 2); Z <- t(scale(t(E - E %*% B %*% solve(crossprod(B)) %*% t(B)))); list(Z = Z, g = s0[match(rownames(Z), rownames(cnt))]) }
ZA <- zres("A"); ZM <- zres("M"); sc <- function(Z, S) colMeans(Z$Z[which(Z$g %in% S), , drop = FALSE]); a <- sc(ZA, SETS$INFLAMMATORY_RESPONSE)
cat("\nS3 coupling of the EAT inflammatory-response score with myocardial scores, n", length(D), "\n")
for (m in c("INFLAMMATORY_RESPONSE", "FIBROSIS_curated", "ELECTRICAL_curated", "OXIDATIVE_PHOSPHORYLATION")) { ct <- cor.test(a, sc(ZM, SETS[[m]])); cat(sprintf("   myocardial %-28s r %+.2f (%+.2f to %+.2f), p %.4f\n", m, ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value)) }
# S4 metabolome
T <- file.path(OUT_DIR, "targeted"); Dm <- as.matrix(read.csv(file.path(T, "metab_EAT_data_with_ids.csv"), row.names = 1, check.names = FALSE)); L <- log2(Dm); raw <- read.csv(file.path(T, "metab_EAT_raw_sheet.csv"), row.names = 1, check.names = FALSE); inj <- read.csv(file.path(T, "metab_EAT_injections.csv"))
q <- as.matrix(raw[, inj$acq[inj$type == "QC"]]); cv <- apply(q, 1, sd) / rowMeans(q); base <- tolower(sub("_(pos|neg)(_[0-9]+)?$", "", rownames(L), ignore.case = TRUE)); L <- L[rownames(L) %in% unlist(lapply(split(rownames(L), base), function(v) v[which.min(cv[v])])), ]; N <- sweep(L, 2, apply(L, 2, median))
lim <- function(label, M, nperm, adj_bmi = FALSE) { d <- sub("[AM]$", "", colnames(M)); c2 <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), bmi = md[d, "bmi"], x = md[d, "efc_ant"]); ok <- complete.cases(c2) & !(d %in% EX); M <- M[, ok]; c2 <- c2[ok, ]
  form <- if (adj_bmi) ~ age + sex + bmi + x else ~ age + sex + x; f <- function(c3) topTable(eBayes(lmFit(M, model.matrix(form, c3))), coef = "x", number = Inf, sort.by = "none"); tt <- f(c2); obs <- sum(tt$P.Value < 0.05)
  pm <- unlist(mclapply(seq_len(nperm), function(i) { c3 <- c2; c3$x <- sample(c2$x); sum(f(c3)$P.Value < 0.05) }, mc.cores = 6, mc.set.seed = TRUE))
  cat(sprintf("S4 %-62s n %2d | nominal %4d of %d | FDR<0.1 %4d (min FDR %.3f) | permutation p %.3f\n", label, ncol(M), obs, nrow(M), sum(tt$adj.P.Val < 0.1), min(tt$adj.P.Val), (1 + sum(pm >= obs)) / (nperm + 1))) }
cat("\n"); lim("EAT targeted metabolome, anterior coverage", N, NPERM); lim("EAT targeted metabolome, anterior coverage, adjusted for BMI", N, NPERM, adj_bmi = TRUE)
U <- file.path(OUT_DIR, "untargeted"); lm_ <- function(mode) { X <- read.csv(file.path(U, sprintf("EAT_%s_xcms_full.csv", mode)), check.names = FALSE); Rr <- read.csv(file.path(U, sprintf("EAT_%s_runs.csv", mode))); M <- as.matrix(X[, Rr$col]); rownames(M) <- X$feature; list(M = M, R = Rr) }
prep <- function(M) { M[M <= 0] <- NA; mn <- apply(M, 1, min, na.rm = TRUE); for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- mn[i] / 2; log2(M) }
qcl <- function(L, Rr) { qq <- Rr$type == "QC"; x <- Rr$idx; out <- L; for (i in seq_len(nrow(L))) { f <- tryCatch(suppressWarnings(loess(y ~ xx, data = data.frame(y = 2^L[i, qq], xx = x[qq]), span = 0.9, degree = 1, control = loess.control(surface = "direct"))), error = function(e) NULL); pr <- if (is.null(f)) rep(mean(2^L[i, qq]), length(x)) else predict(f, data.frame(xx = x)); out[i, ] <- log2(2^L[i, ] / pmax(pr, 1e-9) * mean(2^L[i, qq])) }; out }
P <- lm_("POS"); Ng <- lm_("NEG"); s <- P$R$type == "sample"; LP <- prep(P$M); LN <- prep(Ng$M); colnames(LP) <- colnames(LN) <- ifelse(s, P$R$donor_sample, paste0("QC", P$R$idx)); corr <- rbind(qcl(LP, P$R), qcl(LN, Ng$R))[, s]
lim("EAT untargeted metabolome, anterior coverage", log2(normalizeBetweenArrays(2^corr, method = "quantile")), 500); cat("DONE\n"); sink()
