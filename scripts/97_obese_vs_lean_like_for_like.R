# Sensitivity analysis (written before the run): the P8 epicardial fat data analysed the way the group-contrast cohort GSE179455 (JCI Insight 2021) was,
# to see whether the difference in the inflammatory result between the studies is a matter of design (groups vs continuous BMI).
# In GSE179455, as reanalysed in script 81 (7 lean vs 7 obese/overweight, ~ sex + group, group labels permuted): inflammatory response p 0.004,
# TNF-alpha signalling 0.006, interferon-gamma 0.030, interferon-alpha 0.19.
# Pre-specification
#   Tissue: epicardial fat, 39 donors (D55 removed).
#   Primary contrast: obese (BMI >= 30) vs lean (BMI < 25), overweight donors left out; model ~ age + sex + group.
#   Variants: (a) ~ sex + group, without age, as in script 81; (b) obese + overweight (BMI >= 25) vs lean; (c) primary contrast without D57 and D10 (BMI > 41).
#   Programs: INFLAMMATORY_RESPONSE, TNFA_SIGNALING_VIA_NFKB, INTERFERON_GAMMA_RESPONSE, INTERFERON_ALPHA_RESPONSE (the four at issue), plus IL6_JAK_STAT3_SIGNALING,
#             EPITHELIAL_MESENCHYMAL_TRANSITION, ADIPOGENESIS, FATTY_ACID_METABOLISM, OXIDATIVE_PHOSPHORYLATION for context.
#   Statistic and null as in scripts 80 to 82: limma-voom t for the group term; mean t of the set minus mean t of all genes; group labels permuted among donors
#   (1,000 permutations); two-sided p. The inflammatory question is four tests; Bonferroni threshold 0.0125.
suppressMessages({library(edgeR); library(limma); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261010)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "sensitivity"); dir.create(O, showWarnings = FALSE)
sink(file.path(O, "97_obese_vs_lean_like_for_like.log"), split = TRUE); NPERM <- 1000
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")); H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
KEY <- c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "IL6_JAK_STAT3_SIGNALING", "EPITHELIAL_MESENCHYMAL_TRANSITION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION"); HS <- HS[KEY]
D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); RES <- list()
run <- function(label, donors, obese, form) { cd <- md[donors, ]; cd$sex <- factor(cd$sex); cd$grp <- as.numeric(obese); X <- model.matrix(form, cd)
  y <- DGEList(cnt[, paste0(donors, "A")]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); v <- voom(y, X); g <- s0[match(rownames(v), rownames(cnt))]; ok <- !is.na(g)
  st <- function(Xp) { t <- eBayes(lmFit(v, Xp))$t[ok, "grp"]; sapply(HS, function(S) mean(t[g[ok] %in% S]) - mean(t)) }; obs <- st(X); ft <- eBayes(lmFit(v, X))
  nul <- do.call(cbind, mclapply(seq_len(NPERM), function(i) { Xp <- X; Xp[, "grp"] <- sample(X[, "grp"]); st(Xp) }, mc.cores = 6, mc.set.seed = TRUE))
  p <- sapply(KEY, function(k) (1 + sum(abs(nul[k, ] - median(nul[k, ])) >= abs(obs[k] - median(nul[k, ])))) / (NPERM + 1)); z <- (obs - rowMeans(nul)) / apply(nul, 1, sd)
  cat(sprintf("\n--- %s | obese-side %d vs lean %d | BMI %.1f-%.1f vs %.1f-%.1f | genes at FDR<0.1 (limma-voom) %d\n", label, sum(obese), sum(!obese), min(cd$bmi[obese]), max(cd$bmi[obese]), min(cd$bmi[!obese]), max(cd$bmi[!obese]), sum(topTable(ft, coef = "grp", number = Inf)$adj.P.Val < 0.1)))
  for (k in KEY) cat(sprintf("   %-34s mean-t %+.3f, z %+.2f, permutation p %.3f %s\n", k, obs[k], z[k], p[k], ifelse(p[k] < 0.0125, "**", ifelse(p[k] < 0.05, "*", ""))))
  RES[[length(RES) + 1]] <<- data.frame(analysis = label, n_obese = sum(obese), n_lean = sum(!obese), set = KEY, mean_t = round(obs, 3), z = round(z, 2), perm_p = round(p, 4), row.names = NULL) }
b <- md[D39, "bmi"]; names(b) <- D39; ol <- D39[b >= 30 | b < 25]; cat(sprintf("39 donors: lean (BMI < 25) %d, overweight %d, obese (>= 30) %d\n", sum(b < 25), sum(b >= 25 & b < 30), sum(b >= 30)))
run("PRIMARY: obese vs lean, ~ age + sex + group", ol, b[ol] >= 30, ~ age + sex + grp)
run("(a) obese vs lean, ~ sex + group (no age, as in script 81)", ol, b[ol] >= 30, ~ sex + grp)
run("(b) obese + overweight vs lean, ~ age + sex + group", D39, b >= 25, ~ age + sex + grp)
o2 <- ol[b[ol] <= 41]; run("(c) obese vs lean without D57 and D10, ~ age + sex + group", o2, b[o2] >= 30, ~ age + sex + grp)
write.csv(do.call(rbind, RES), file.path(O, "obese_vs_lean_like_for_like.csv"), row.names = FALSE); cat("DONE\n"); sink()
