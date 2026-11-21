# Replication of the P8 epicardial-fat BMI result in GSE263644 (bulk RNA-seq, 20 CABG patients, epicardial + thymic fat; PMID 38902687).
# Pre-specified tests, written before looking at any replication result:
#   T1 direction of the Hallmark programs that are robust in P8 (OXPHOS, adipogenesis, fatty-acid metabolism: expected negative with BMI)
#   T2 direction of the programs that are NOT robust in P8 (interferon-gamma/alpha, inflammatory response, EMT: positive in the P8 primary model)
#   T3 P8 gene sets (genes up / down with BMI in P8 epicardial fat) tested as sets in the replication ranking
#   T4 genome-wide agreement of per-gene BMI statistics, and sign agreement among P8-significant genes
#   Control: the same tests in thymic fat of the same patients. Null: BMI permuted among patients within sequencing batch (limma-voom, 500 permutations).
# Model: ~ batch + sex + diabetes + BMI. Age is not deposited for this dataset.
suppressMessages({library(DESeq2); library(edgeR); library(limma); library(fgsea); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "replication"); R <- file.path(OUT_DIR, "rna")
sink(file.path(O, "80_replication_GSE263644.log"), split = TRUE); NPERM <- 500
C <- read.delim(gzfile(file.path(PUBLIC_DIR, "GSE263644", "GSE263644_counts.tsv.gz")), check.names = FALSE); M <- rowsum(as.matrix(C[, -1]), C$gene_name); M <- round(M); storage.mode(M) <- "integer"
sm <- read.csv(file.path(O, "GSE263644_sample_table.csv"), check.names = FALSE); rownames(sm) <- sm$col; sm$diab <- factor(sm[["diabetes diagnosis"]]); sm$sglt2 <- factor(sm[["sglt2i use"]]); sm$sex <- factor(sm$sex); sm$batch <- factor(sm$batch)
sym <- function(e) unname(mapIds(org.Hs.eg.db, keys = e, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
p8 <- function(f) { d <- read.csv(file.path(R, f)); d$symbol <- sym(d$ensembl); d <- d[!is.na(d$symbol) & !is.na(d$stat), ]; d <- d[order(d$pvalue), ]; d[!duplicated(d$symbol), ] }
P <- list(primary39 = p8("DE_qcpass39_primary_A.csv"), noD57 = p8("DE_qcpass39_influence_without_D57_n_38__A.csv"), noD57D10 = p8(grep("without_the_t.*_A.csv", list.files(R), value = TRUE)[1]))
rank_of <- function(d) sort(setNames(sign(d$log2FoldChange) * -log10(pmax(d$pvalue, 1e-300)), d$symbol), decreasing = TRUE)
NES8 <- lapply(P, function(d) { f <- fgsea(HS, rank_of(d), minSize = 10, eps = 0); setNames(f$NES, f$pathway) })
up <- P$primary39$symbol[which(P$primary39$padj < 0.1 & P$primary39$log2FoldChange > 0)]; dn <- P$primary39$symbol[which(P$primary39$padj < 0.1 & P$primary39$log2FoldChange < 0)]
upR <- P$noD57$symbol[which(P$noD57$padj < 0.1 & P$noD57$log2FoldChange > 0)]; dnR <- P$noD57$symbol[which(P$noD57$padj < 0.1 & P$noD57$log2FoldChange < 0)]
cat(sprintf("P8 gene sets (symbols): primary n=39 up %d, down %d | without D57 up %d, down %d\n", length(up), length(dn), length(upR), length(dnR)))
key <- c("OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB")
markers <- list(Fibroblast = c("COL1A1","COL1A2","DCN","LUM","PDGFRA","FAP","THY1"), Adipocyte = c("ADIPOQ","LEP","PLIN1","FABP4","CFD","LPL","PPARG"), Macrophage = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"))
for (tis in c("epicardial adipose tissue", "thymic adipose tissue")) {
  cat("\n################", tis, "\n"); cd <- sm[sm$tissue == tis, ]; cd$bmi_c <- cd$bmi - mean(cd$bmi); y <- M[, rownames(cd)]
  cat(sprintf("samples %d | BMI %.1f-%.1f | batch S %d, X %d | women %d | diabetes %d | SGLT2i %d\n", nrow(cd), min(cd$bmi), max(cd$bmi), sum(cd$batch == "S"), sum(cd$batch == "X"), sum(cd$sex == "Female"), sum(cd$diab == "Yes"), sum(cd$sglt2 == "Yes")))
  des <- ~ batch + sex + diab + bmi_c; X <- model.matrix(des, cd); keep <- filterByExpr(DGEList(y), design = X)
  dds <- DESeq(DESeqDataSetFromMatrix(y[keep, ], cd, des), quiet = TRUE); r <- as.data.frame(results(dds, name = "bmi_c")); r$symbol <- rownames(r); write.csv(r, file.path(O, sprintf("DE_GSE263644_%s_BMI.csv", gsub(" ", "_", tis))), row.names = FALSE)
  cat(sprintf("DESeq2: genes tested %d | FDR<0.1 %d | nominal p<0.05 %d (%.1f %%)\n", sum(!is.na(r$padj)), sum(r$padj < 0.1, na.rm = TRUE), sum(r$pvalue < 0.05, na.rm = TRUE), 100 * mean(r$pvalue < 0.05, na.rm = TRUE)))
  rr <- r[!is.na(r$pvalue), ]; rk <- sort(setNames(sign(rr$log2FoldChange) * -log10(pmax(rr$pvalue, 1e-300)), rr$symbol), decreasing = TRUE); f <- fgsea(c(HS, list(P8_up = up, P8_down = dn, P8_up_noD57 = upR, P8_down_noD57 = dnR)), rk, minSize = 10, eps = 0)
  ne <- setNames(f$NES, f$pathway); pv <- setNames(f$padj, f$pathway); pp <- setNames(f$pval, f$pathway)
  cat("T1/T2 Hallmark NES in the replication (fgsea p):\n"); for (k in key) cat(sprintf("   %-36s replication %+.2f (p %.1e) | P8 primary %+.2f | P8 without D57 %+.2f | P8 without D57 and D10 %+.2f\n", k, ne[k], pp[k], NES8$primary39[k], NES8$noD57[k], NES8$noD57D10[k]))
  hk <- intersect(names(HS), names(ne)); cat(sprintf("   NES correlation over the 50 Hallmark sets: with P8 primary %.2f | with P8 without D57 %.2f | with P8 without D57 and D10 %.2f | Hallmark sets FDR<0.1 in replication: %d\n", cor(ne[hk], NES8$primary39[hk]), cor(ne[hk], NES8$noD57[hk]), cor(ne[hk], NES8$noD57D10[hk]), sum(pv[hk] < 0.1)))
  cat(sprintf("T3 P8 gene sets in the replication ranking: P8_up NES %+.2f (p %.1e); P8_down NES %+.2f (p %.1e) | sets from the model without D57: up %+.2f (p %.1e); down %+.2f (p %.1e)\n", ne["P8_up"], pp["P8_up"], ne["P8_down"], pp["P8_down"], ne["P8_up_noD57"], pp["P8_up_noD57"], ne["P8_down_noD57"], pp["P8_down_noD57"]))
  # limma-voom statistics and permutation null
  dg <- calcNormFactors(DGEList(y[keep, ])); v <- voom(dg, X); tfun <- function(Xp) { ft <- eBayes(lmFit(v, Xp)); ft$t[, "bmi_c"] }
  stat <- function(t) { g <- names(t); a <- P$primary39; a <- a[a$symbol %in% g, ]; sg <- a[which(a$padj < 0.1), ]
    c(genome_r = cor(t[a$symbol], a$stat), sign_agree = mean(sign(t[sg$symbol]) == sign(sg$stat)), set_contrast = mean(t[intersect(up, g)]) - mean(t[intersect(dn, g)]),
      sapply(key, function(k) mean(t[intersect(HS[[k]], g)]) - mean(t))) }
  obs <- stat(tfun(X)); perm <- replicate(NPERM, { Xp <- X; for (b in levels(cd$batch)) { i <- which(cd$batch == b); Xp[i, "bmi_c"] <- sample(X[i, "bmi_c"]) }; stat(tfun(Xp)) })
  cat(sprintf("limma-voom check: correlation of voom t with DESeq2 Wald %.3f | shared genes with P8 %d | P8-significant genes present %d\n", cor(tfun(X)[rr$symbol], rr$stat), sum(P$primary39$symbol %in% rownames(v)), sum(P$primary39$symbol[which(P$primary39$padj < 0.1)] %in% rownames(v))))
  cat("T4 and permutation null (BMI shuffled within batch, 500 permutations): observed | null median [2.5 %, 97.5 %] | two-sided permutation p\n")
  for (k in names(obs)) { nl <- perm[k, ]; p2 <- (1 + sum(abs(nl - median(nl)) >= abs(obs[k] - median(nl)))) / (NPERM + 1); cat(sprintf("   %-36s %+.3f | %+.3f [%+.3f, %+.3f] | p %.3f\n", k, obs[k], median(nl), quantile(nl, .025), quantile(nl, .975), p2)) }
  # sensitivity models (DESeq2), reported at pathway level
  sens <- list("without diabetes term" = ~ batch + sex + bmi_c, "plus SGLT2 inhibitor use" = ~ batch + sex + diab + sglt2 + bmi_c, "batch S only" = ~ sex + diab + bmi_c)
  for (nm in names(sens)) { c2 <- if (nm == "batch S only") cd[cd$batch == "S", ] else cd; c2$bmi_c <- c2$bmi - mean(c2$bmi); y2 <- M[, rownames(c2)]; k2 <- filterByExpr(DGEList(y2), design = model.matrix(sens[[nm]], c2))
    r2 <- as.data.frame(results(DESeq(DESeqDataSetFromMatrix(y2[k2, ], c2, sens[[nm]]), quiet = TRUE), name = "bmi_c")); r2$symbol <- rownames(r2); r2 <- r2[!is.na(r2$pvalue), ]; f2 <- fgsea(c(HS[key], list(P8_up = up, P8_down = dn)), sort(setNames(sign(r2$log2FoldChange) * -log10(pmax(r2$pvalue, 1e-300)), r2$symbol), decreasing = TRUE), minSize = 10, eps = 0); n2 <- setNames(f2$NES, f2$pathway)
    cat(sprintf("sensitivity, %-24s (n %d): OXPHOS %+.2f | adipogenesis %+.2f | fatty acid %+.2f | EMT %+.2f | IFN-gamma %+.2f | inflammatory %+.2f | P8_up %+.2f | P8_down %+.2f\n", nm, nrow(c2), n2["OXIDATIVE_PHOSPHORYLATION"], n2["ADIPOGENESIS"], n2["FATTY_ACID_METABOLISM"], n2["EPITHELIAL_MESENCHYMAL_TRANSITION"], n2["INTERFERON_GAMMA_RESPONSE"], n2["INFLAMMATORY_RESPONSE"], n2["P8_up"], n2["P8_down"])) }
  vs <- assay(vst(dds, blind = TRUE)); z <- t(scale(t(vs)))
  for (m in names(markers)) { s <- colMeans(z[intersect(markers[[m]], rownames(z)), , drop = FALSE]); ft <- summary(lm(s ~ batch + sex + diab + bmi_c, cd))$coefficients["bmi_c", ]; cat(sprintf("marker score %-10s vs BMI (adjusted): t %+.2f, p %.3f | partial r %+.2f\n", m, ft["t value"], ft["Pr(>|t|)"], ft["t value"] / sqrt(ft["t value"]^2 + nrow(cd) - 5))) }
  top <- rr[order(rr$pvalue), ][1:12, ]; cat("top genes in the replication:", paste(sprintf("%s(%+.2f)", top$symbol, top$stat), collapse = " "), "\n")
  lead <- c("SPP1", "FAP", "THY1", "MS4A6E", "ALDH1A3", "CHIA", "ISG15", "ADIPOQ", "PPARG", "PLIN1", "CIDEA", "COL1A1"); a <- P$primary39; rownames(a) <- a$symbol
  cat("P8 lead genes: symbol (P8 Wald -> replication Wald):", paste(sprintf("%s (%+.1f -> %s)", lead, a[lead, "stat"], ifelse(lead %in% rr$symbol, sprintf("%+.1f", rr$stat[match(lead, rr$symbol)]), "not tested")), collapse = "; "), "\n")
}
cat("DONE\n"); sink()
