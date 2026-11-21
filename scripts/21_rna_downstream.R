# Step 2b: pathway enrichment, sex check, module scores, EAT-myocardium co-variation, composition scores.
suppressMessages({library(fgsea); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "rna")
md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1); qc <- read.csv(file.path(OUT_DIR, "rna_library_qc.csv"), row.names = 1)
sink(file.path(O, "21_rna_downstream.log"), split = TRUE)
de <- function(tag, t) read.csv(file.path(O, sprintf("DE_%s_%s.csv", tag, t)))
sym <- function(e) { s <- mapIds(org.Hs.eg.db, keys = e, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"); unname(s) }
# ---- A. primary gene lists and sensitivity models
for (t in c("A", "M")) {
  d <- de("primary", t)
  so <- d$ensembl[which(d$padj < 0.1)]
  cat(sprintf("[A] tissue %s: %d genes FDR<0.1 | genes tested %d\n", t, length(so), sum(!is.na(d$padj))))
  top <- d[order(d$pvalue), ][1:12, ]; cat("    top genes:", paste(sprintf("%s(%+.3f)", ifelse(is.na(sym(top$ensembl)), top$ensembl, sym(top$ensembl)), top$log2FoldChange), collapse = " "), "\n")
  for (sens in c("htn_cad_fam1", "htn_cad", "noD55", "obese_vs_normal", "primary_altfilter")) { s <- de(sens, t); ss <- s$ensembl[which(s$padj < 0.1)]; mm <- merge(d, s, by = "ensembl")
    cat(sprintf("    sensitivity %-18s: %4d genes FDR<0.1, %4d of the primary %d retained | LFC r with primary %.2f (over genes significant in primary: %.2f)\n", sens, length(ss), length(intersect(ss, so)), length(so),
                cor(mm$log2FoldChange.x, mm$log2FoldChange.y, use = "p"), cor(mm$log2FoldChange.x[mm$ensembl %in% so], mm$log2FoldChange.y[mm$ensembl %in% so], use = "p"))) }
}
# ---- B. GSEA
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name)
K <- tryCatch(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY"), error = function(e) NULL); G <- tryCatch(msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"), error = function(e) NULL)
rank_of <- function(d) { d <- d[!is.na(d$pvalue), ]; d$symbol <- sym(d$ensembl); d <- d[!is.na(d$symbol), ]; d <- d[order(d$pvalue), ]; d <- d[!duplicated(d$symbol), ]
  r <- sign(d$log2FoldChange) * -log10(pmax(d$pvalue, 1e-300)); names(r) <- d$symbol; sort(r, decreasing = TRUE) }
gs <- list()
for (t in c("A", "M")) for (tag in c("primary", "efc_ant", "noD55")) {
  r <- rank_of(de(tag, t)); f <- fgsea(HS, r, minSize = 10, eps = 0); f <- f[order(f$pval), ]; gs[[paste(tag, t)]] <- f
  write.csv(as.data.frame(f[, c("pathway", "pval", "padj", "ES", "NES", "size")]), file.path(O, sprintf("GSEA_Hallmark_%s_%s.csv", tag, t)), row.names = FALSE)
  cat(sprintf("[B] GSEA Hallmark %s tissue %s: %d sets FDR<0.1 | OXPHOS NES %.2f (padj %.1e) | inflammatory NES %.2f | IFN-gamma %.2f | EMT %.2f | adipogenesis %.2f | fatty acid %.2f\n", tag, t, sum(f$padj < 0.1),
              f$NES[f$pathway == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"], f$padj[f$pathway == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"], f$NES[f$pathway == "HALLMARK_INFLAMMATORY_RESPONSE"], f$NES[f$pathway == "HALLMARK_INTERFERON_GAMMA_RESPONSE"],
              f$NES[f$pathway == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"], f$NES[f$pathway == "HALLMARK_ADIPOGENESIS"], f$NES[f$pathway == "HALLMARK_FATTY_ACID_METABOLISM"]))
  if (tag == "primary") {
    for (X in list(list(K, "KEGG_OXIDATIVE_PHOSPHORYLATION"), list(G, "GOBP_OXIDATIVE_PHOSPHORYLATION"))) if (!is.null(X[[1]])) { S <- split(X[[1]]$gene_symbol, X[[1]]$gs_name); ff <- fgsea(S[X[[2]]], r, eps = 0); cat(sprintf("    %s NES %.2f (p %.1e)\n", X[[2]], ff$NES, ff$pval)) } }
}
for (t in c("A", "M")) { m <- merge(as.data.frame(gs[[paste("primary", t)]][, c("pathway", "NES")]), as.data.frame(gs[[paste("efc_ant", t)]][, c("pathway", "NES")]), by = "pathway")
  b <- de("primary", t); e <- de("efc_ant", t); g <- merge(b, e, by = "ensembl")
  cat(sprintf("[B] BMI vs anterior coverage, tissue %s: Hallmark NES correlation %.2f (%d sets) | per-gene Wald statistic correlation %.2f, log2FC correlation %.2f (%d genes)\n", t, cor(m$NES.x, m$NES.y), nrow(m), cor(g$stat.x, g$stat.y, use = "p"), cor(g$log2FoldChange.x, g$log2FoldChange.y, use = "p"), nrow(g))) }
# ---- C. expression matrices, sex check
V <- lapply(c(A = "A", M = "M"), function(t) { v <- as.matrix(read.csv(gzfile(file.path(O, sprintf("vst_%s.csv.gz", t))), row.names = 1, check.names = FALSE)); s <- sym(rownames(v)); k <- !is.na(s) & !duplicated(s); v <- v[k, ]; rownames(v) <- s[k]; colnames(v) <- sub("[AM]$", "", colnames(v)); v })
for (t in c("A", "M")) { v <- V[[t]]; y <- colMeans(v[intersect(c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY"), rownames(v)), , drop = FALSE]); x <- v["XIST", ]; call <- ifelse(x > mean(range(x)) & y < mean(range(y)), "Female", ifelse(x < mean(range(x)) & y > mean(range(y)), "Male", "ambiguous"))
  cat(sprintf("[C] sex check tissue %s: %d libraries, concordant with recorded sex %d, ambiguous %d, discordant %d\n", t, length(call), sum(call == md[names(call), "sex"]), sum(call == "ambiguous"), sum(call != "ambiguous" & call != md[names(call), "sex"]))) }
# ---- D. module scores and co-variation
donors <- colnames(V$A); stopifnot(identical(donors, colnames(V$M)))
Z <- lapply(V, function(v) t(scale(t(v)))); score <- function(z, genes) colMeans(z[intersect(genes, rownames(z)), , drop = FALSE], na.rm = TRUE)
keep8 <- paste0("HALLMARK_", c("OXIDATIVE_PHOSPHORYLATION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "EPITHELIAL_MESENCHYMAL_TRANSITION", "FATTY_ACID_METABOLISM", "ADIPOGENESIS", "TNFA_SIGNALING_VIA_NFKB", "GLYCOLYSIS"))
SA <- sapply(HS, function(g) score(Z$A, g)); SM <- sapply(HS, function(g) score(Z$M, g))
pc <- function(x, y, C = NULL) { ok <- complete.cases(cbind(x, y, C)); x <- x[ok]; y <- y[ok]; k <- 0
  if (!is.null(C)) { C <- as.matrix(C)[ok, , drop = FALSE]; x <- resid(lm(x ~ C)); y <- resid(lm(y ~ C)); k <- ncol(C) }
  r <- cor(x, y); df <- length(x) - 2 - k; c(r = r, p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df), n = length(x)) }
bmi <- md[donors, "bmi"]; efc <- md[donors, "efc_ant"]
pairs <- expand.grid(EAT = keep8, CARDIAC = keep8, stringsAsFactors = FALSE)
R <- t(apply(pairs, 1, function(p) c(raw = pc(SA[, p[1]], SM[, p[2]]), bmi = pc(SA[, p[1]], SM[, p[2]], cbind(bmi)), efc = pc(SA[, p[1]], SM[, p[2]], cbind(efc)), both = pc(SA[, p[1]], SM[, p[2]], cbind(bmi, efc)))))
P <- cbind(pairs, round(R, 6)); P <- P[order(-abs(P$bmi.r)), ]; write.csv(P, file.path(O, "coupling_64pairs.csv"), row.names = FALSE)
cat(sprintf("[D] donors in coupling: %d | 64 pairs: BMI-adjusted p < 0.05/64 for %d pairs; BH FDR<0.05 for %d pairs\n", length(donors), sum(P$bmi.p < 0.05 / 64), sum(p.adjust(P$bmi.p, "BH") < 0.05)))
print(head(data.frame(EAT = sub("HALLMARK_", "", P$EAT), CARDIAC = sub("HALLMARK_", "", P$CARDIAC), r_raw = round(P$raw.r, 3), r_bmi = round(P$bmi.r, 3), p_bmi = signif(P$bmi.p, 3), r_efc = round(P$efc.r, 3), n_efc = P$efc.n, r_both = round(P$both.r, 3)), 8))
# composition scores
markers <- list(Macrophage = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"), Tcell = c("CD3D","CD3E","CD2","CD8A","CD4","IL7R","CCL5"), Bcell = c("CD19","MS4A1","CD79A","CD79B"),
                Endothelial = c("PECAM1","VWF","CDH5","CLDN5","FLT1","KDR"), Fibroblast = c("COL1A1","COL1A2","DCN","LUM","PDGFRA","FAP","THY1"), Adipocyte = c("ADIPOQ","LEP","PLIN1","FABP4","CFD","LPL","PPARG"), Cardiomyocyte = c("TNNT2","MYH6","MYH7","ACTC1","TNNI3","MYL2","NPPA"))
CA <- sapply(markers, function(g) score(Z$A, g)); CM <- sapply(markers, function(g) score(Z$M, g))
for (t in c("A", "M")) { C <- if (t == "A") CA else CM; r <- t(sapply(colnames(C), function(k) unlist(cor.test(C[, k], bmi)[c("estimate", "p.value")]))); r <- data.frame(cell = rownames(r), r = round(r[, 1], 3), p = signif(r[, 2], 3), fdr = signif(p.adjust(r[, 2], "BH"), 3))
  cat("[D] marker scores vs BMI, tissue", t, ":", paste(sprintf("%s r %+.2f (FDR %.2f)", r$cell, r$r, r$fdr), collapse = "; "), "\n") }
cat(sprintf("[D] myocardium: cardiomyocyte score vs OXPHOS score r %.2f | EAT: macrophage score vs inflammatory score r %.2f | marker overlap with Hallmark sets: fibroblast in EMT %d/7, adipocyte in ADIPOGENESIS %d/7, cardiomyocyte in OXPHOS %d/7\n",
            cor(CM[, "Cardiomyocyte"], SM[, "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]), cor(CA[, "Macrophage"], SA[, "HALLMARK_INFLAMMATORY_RESPONSE"]), sum(markers$Fibroblast %in% HS$HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION), sum(markers$Adipocyte %in% HS$HALLMARK_ADIPOGENESIS), sum(markers$Cardiomyocyte %in% HS$HALLMARK_OXIDATIVE_PHOSPHORYLATION)))
cat(sprintf("[D] cardiomyocyte score vs BMI in myocardium r %.2f\n", cor(CM[, "Cardiomyocyte"], bmi)))
cc <- c("Macrophage", "Tcell", "Endothelial", "Fibroblast"); COMP <- cbind(bmi, CA[, cc], CM[, cc])
lead <- list(c("EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE"), c("INTERFERON_GAMMA_RESPONSE", "INTERFERON_GAMMA_RESPONSE"), c("GLYCOLYSIS", "GLYCOLYSIS"), c("INFLAMMATORY_RESPONSE", "INFLAMMATORY_RESPONSE"), c("INTERFERON_GAMMA_RESPONSE", "INFLAMMATORY_RESPONSE"))
tech <- cbind(uniqA = qc[paste0(donors, "A"), "uniq_pct"], uniqM = qc[paste0(donors, "M"), "uniq_pct"], detA = qc[paste0(donors, "A"), "detected_genes"], detM = qc[paste0(donors, "M"), "detected_genes"], depA = log10(qc[paste0(donors, "A"), "counts_rev"]), depM = log10(qc[paste0(donors, "M"), "counts_rev"]))
cod <- model.matrix(~ factor(ifelse(md[donors, "cod"] %in% c("Brain Death", "Head Trauma"), md[donors, "cod"], "other")))[, -1, drop = FALSE]
for (p in lead) { a <- SA[, paste0("HALLMARK_", p[1])]; c2 <- SM[, paste0("HALLMARK_", p[2])]
  loo <- sapply(seq_along(donors), function(i) pc(a[-i], c2[-i], cbind(bmi[-i]))["r"])
  cat(sprintf("[D] %s (EAT) vs %s (myocardium): raw %.2f | BMI %.2f (p %.1e) | EFC %.2f | BMI+EFC %.2f | BMI+composition %.2f (p %.3f) | BMI+library QC %.2f | BMI+cause of death %.2f | BMI+HTN+CAD %.2f | BMI+age+sex %.2f | without D55 %.2f | leave-one-out range %.2f to %.2f\n", p[1], p[2],
              pc(a, c2)["r"], pc(a, c2, cbind(bmi))["r"], pc(a, c2, cbind(bmi))["p"], pc(a, c2, cbind(efc))["r"], pc(a, c2, cbind(bmi, efc))["r"], pc(a, c2, COMP)["r"], pc(a, c2, COMP)["p"], pc(a, c2, cbind(bmi, tech))["r"], pc(a, c2, cbind(bmi, cod))["r"],
              pc(a, c2, cbind(bmi, md[donors, "htn"], md[donors, "cad"]))["r"], pc(a, c2, cbind(bmi, md[donors, "age"], md[donors, "sex"] == "Male"))["r"], pc(a[donors != "D55"], c2[donors != "D55"], cbind(bmi[donors != "D55"]))["r"], min(loo), max(loo))) }
same <- sapply(names(HS), function(s) pc(SA[, s], SM[, s], cbind(bmi))["r"]); names(same) <- sub("HALLMARK_", "", names(HS))
cat(sprintf("[D] all 50 Hallmark sets, same set in both tissues, BMI-adjusted r: median %.2f, min %.2f, max %.2f (%s); sets with r >= 0.60: %d\n", median(same), min(same), max(same), names(which.max(same)), sum(same >= 0.6)))
cat("    top 8:", paste(sprintf("%s %.2f", names(sort(same, decreasing = TRUE))[1:8], sort(same, decreasing = TRUE)[1:8]), collapse = "; "), "\n")
# nulls
common <- intersect(rownames(Z$A), rownames(Z$M)); zA <- Z$A[common, ]; zM <- Z$M[common, ]
u <- replicate(1000, { g <- sample(common, 200); pc(colMeans(zA[g, ]), colMeans(zM[g, ]), cbind(bmi))["r"] })
cat(sprintf("[D] null 1, uniform random 200-gene sets (same genes both tissues, 1000 draws), BMI-adjusted r: median %.2f, 95th %.2f, 99th %.2f, max %.2f\n", median(u), quantile(u, .95), quantile(u, .99), max(u)))
cA <- cor(t(zA[sample(common, 300), ]), t(zA)); co <- apply(cA, 1, function(r) { g <- names(sort(r, decreasing = TRUE))[1:200]; pc(colMeans(zA[g, ]), colMeans(zM[g, ]), cbind(bmi))["r"] })
cat(sprintf("[D] null 2, co-expressed sets (seed gene + its 199 most correlated genes in EAT, scored in both tissues, 300 seeds), BMI-adjusted r: median %.2f, 95th %.2f, max %.2f, share >= 0.66: %.3f\n", median(co), quantile(co, .95), max(co), mean(co >= 0.66)))
cM <- cor(t(zM[sample(common, 300), ]), t(zM)); co2 <- apply(cM, 1, function(r) { g <- names(sort(r, decreasing = TRUE))[1:200]; pc(colMeans(zA[g, ]), colMeans(zM[g, ]), cbind(bmi))["r"] })
cat(sprintf("[D] null 3, co-expressed sets defined in myocardium (300 seeds): median %.2f, 95th %.2f, max %.2f, share >= 0.66: %.3f\n", median(co2), quantile(co2, .95), max(co2), mean(co2 >= 0.66)))
pcA <- prcomp(t(zA))$x[, 1:3]; pcM <- prcomp(t(zM))$x[, 1:3]; cat("[D] cross-tissue correlation of the leading principal components (EAT PC i vs myocardium PC j):\n"); print(round(cor(pcA, pcM), 2))
write.csv(data.frame(donor = donors, SA[, keep8], check.names = FALSE), file.path(O, "module_scores_EAT.csv"), row.names = FALSE); write.csv(data.frame(donor = donors, SM[, keep8], check.names = FALSE), file.path(O, "module_scores_myo.csv"), row.names = FALSE)
cat("DONE\n"); sink()
