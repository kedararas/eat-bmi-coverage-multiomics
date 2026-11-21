# Step 2h: are the BMI gene programs of the primary model supported when the null shuffles donors instead of genes?
# fgsea p-values permute genes and ignore gene-gene correlation. This script applies a sample-permutation test to BMI on the primary 39-donor set.
# Tests, written before the run:
#   T1 the three primary programs (ADIPOGENESIS, OXIDATIVE_PHOSPHORYLATION, FATTY_ACID_METABOLISM) in EAT: expected negative with BMI
#   T2 the secondary programs (INFLAMMATORY_RESPONSE, INTERFERON_GAMMA_RESPONSE, INTERFERON_ALPHA_RESPONSE, TNFA_SIGNALING_VIA_NFKB, EMT) in EAT
#   T3 OXIDATIVE_PHOSPHORYLATION in myocardium: expected negative
#   Each on three donor sets: all 39; without D57; without the two donors with BMI > 41 (D57, D10).
# Model ~ age + sex + BMI, limma-voom. Null: Smith permutation of BMI (Winkler et al. 2014, NeuroImage 92:381; BMI residualised on age and sex, residuals shuffled among donors, added back to the fitted values, full model refitted), 2,000 permutations.
# Two statistics per set: (a) mean t of the set minus mean t of all genes (as in scripts 29c and 80); (b) the GSEA enrichment score on the genes ranked by t
# (fgsea::calcGseaStat, weight 1), i.e. the fgsea statistic with a sample-permutation null. Two-sided p, centred on the permutation median, as in script 29c.
# All 50 Hallmark sets are computed and written; the log prints the pre-specified ones. Ranking metric is the limma-voom t, not the DESeq2 statistic of the primary model.
suppressMessages({library(edgeR); library(limma); library(fgsea); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261002)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "rna")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
sink(file.path(O, "28b_bmi_sample_permutation.log"), split = TRUE); NPERM <- 2000
cat(sprintf("%s | limma %s | edgeR %s | fgsea %s | msigdbr %s | org.Hs.eg.db %s\n", R.version.string, packageVersion("limma"), packageVersion("edgeR"), packageVersion("fgsea"), packageVersion("msigdbr"), packageVersion("org.Hs.eg.db")))
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
cat(sprintf("Hallmark: %d sets, MSigDB version field: %s\n", length(HS), paste(unique(H$db_version), collapse = ",")))
D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55")
key <- c("ADIPOGENESIS", "OXIDATIVE_PHOSPHORYLATION", "FATTY_ACID_METABOLISM", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "EPITHELIAL_MESENCHYMAL_TRANSITION")
run <- function(tt, donors, label) {
  s <- paste0(donors, tt); cd <- md[donors, ]; cd$sex <- factor(cd$sex); base <- model.matrix(~ age + sex, cd); X <- cbind(base, x = cd$bmi)
  y <- DGEList(cnt[, s]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); v <- voom(y, X)
  g <- s0[match(rownames(v), rownames(cnt))]; ft <- eBayes(lmFit(v, X)); nosym <- sum(is.na(g))
  # one row per symbol, fixed before any permutation: the row with the highest mean expression
  o <- order(-ft$Amean); u <- o[!is.na(g[o]) & !duplicated(g[o])]; gu <- g[u]; idx <- lapply(HS, function(S) which(gu %in% S))
  st <- function(t) { t <- t[u]; od <- order(-t); rk <- t[od]; pos <- integer(length(t)); pos[od] <- seq_along(t)
    c(sapply(idx, function(i) mean(t[i]) - mean(t)), sapply(idx, function(i) calcGseaStat(rk, sort(pos[i]), gseaParam = 1))) }
  obs <- st(ft$t[, "x"]); fit0 <- lm.fit(base, cd$bmi); rs <- fit0$residuals; fv <- fit0$fitted.values
  perm <- replicate(NPERM, { Xp <- X; Xp[, "x"] <- fv + sample(rs); st(eBayes(lmFit(v, Xp))$t[, "x"]) })
  p <- sapply(seq_along(obs), function(k) (1 + sum(abs(perm[k, ] - median(perm[k, ])) >= abs(obs[k] - median(perm[k, ])))) / (NPERM + 1)); n <- length(HS)
  tt0 <- topTable(ft, coef = "x", number = Inf, sort.by = "none")
  data.frame(tissue = ifelse(tt == "A", "EAT", "myocardium"), donors = label, n = length(donors), set = names(HS), n_genes = lengths(idx), mean_t = round(obs[1:n], 3), mean_t_perm_p = round(p[1:n], 4),
             ES = round(obs[(n + 1):(2 * n)], 3), ES_perm_p = round(p[(n + 1):(2 * n)], 4), genes_tested = nrow(v), genes_without_symbol = nosym, symbols_ranked = length(u), genes_fdr10 = sum(tt0$adj.P.Val < 0.1), row.names = NULL) }
sets <- list("all 39" = D39, "without D57" = setdiff(D39, "D57"), "without D57 and D10" = D39[md[D39, "bmi"] <= 41])
jobs <- list(); for (tt in c("A", "M")) for (nm in names(sets)) jobs <- c(jobs, list(list(tt, sets[[nm]], nm)))
RNGkind("L'Ecuyer-CMRG"); RES <- parallel::mclapply(jobs, function(j) { sink(nullfile()); o <- run(j[[1]], j[[2]], j[[3]]); sink(); o }, mc.cores = 6)
for (o in RES) { cat(sprintf("\n--- %s | BMI | %s (n %d) | genes tested %d, of which without a symbol %d; symbols ranked %d | genes at FDR<0.1 (limma-voom) %d | Hallmark sets with permutation p < 0.05: mean-t %d, ES %d of %d\n",
    o$tissue[1], o$donors[1], o$n[1], o$genes_tested[1], o$genes_without_symbol[1], o$symbols_ranked[1], o$genes_fdr10[1], sum(o$mean_t_perm_p < 0.05), sum(o$ES_perm_p < 0.05), nrow(o)))
  for (k in key) { r <- o[o$set == k, ]; cat(sprintf("   %-34s (%3d genes) mean-t %+.3f, permutation p %.4f | ES %+.3f, permutation p %.4f\n", k, r$n_genes, r$mean_t, r$mean_t_perm_p, r$ES, r$ES_perm_p)) } }
write.csv(do.call(rbind, RES), file.path(O, "bmi_program_sample_permutation.csv"), row.names = FALSE); cat("DONE\n"); sink()
