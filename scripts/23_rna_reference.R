# Step 2d: reference-genome sensitivity. Primary model on the T2T-CHM13 count matrix (featureCounts, unstranded, multimappers counted) vs the Ensembl/STAR result.
suppressMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "rna")
md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
sink(file.path(O, "23_rna_reference.log"), split = TRUE)
x <- read.delim(CHM13_COUNTS, skip = 2, check.names = FALSE); cat("CHM13 table:", dim(x), "| id examples:", head(x$NAME, 3), "| non-integer cells:", sum(as.matrix(x[, -(1:2)]) %% 1 != 0), "\n")
ids <- sub("\\..*$", "", x$NAME); M <- as.matrix(x[, -(1:2)]); M <- rowsum(M, ids); storage.mode(M) <- "integer"; cat("unique gene ids:", nrow(M), "| ENSG-style:", sum(grepl("^ENSG", rownames(M))), "| library sizes (M): min", round(min(colSums(M)) / 1e6, 1), "max", round(max(colSums(M)) / 1e6, 1), "\n")
for (tt in c("A", "M")) { s <- grep(paste0(tt, "$"), colnames(M), value = TRUE); d <- sub("[AM]$", "", s); cd <- md[d, ]; rownames(cd) <- s; cd$sex <- factor(cd$sex); cd$age <- cd$age - mean(cd$age); cd$bmi <- cd$bmi - mean(cd$bmi)
  y <- M[, s]; keep <- filterByExpr(DGEList(y), design = model.matrix(~ age + sex + bmi, cd)); dds <- DESeq(DESeqDataSetFromMatrix(y[keep, ], cd, ~ age + sex + bmi), quiet = TRUE); r <- as.data.frame(results(dds, name = "bmi")); r$ensembl <- rownames(r)
  write.csv(r, file.path(O, sprintf("DE_chm13_%s.csv", tt)), row.names = FALSE); p <- read.csv(file.path(O, sprintf("DE_primary_%s.csv", tt))); m <- merge(p, r, by = "ensembl"); sp <- p$ensembl[which(p$padj < 0.1)]; sr <- r$ensembl[which(r$padj < 0.1)]
  rk <- function(z) sign(z$log2FoldChange) * -log10(z$pvalue)
  cat(sprintf("tissue %s: CHM13 %d genes FDR<0.1 (Ensembl %d); shared %d | genes in both %d | LFC r %.2f | Wald r %.2f | ranked-statistic Spearman %.2f | among Ensembl-significant genes: same sign in CHM13 %.3f\n", tt, length(sr), length(sp), length(intersect(sr, sp)), nrow(m),
              cor(m$log2FoldChange.x, m$log2FoldChange.y, use = "p"), cor(m$stat.x, m$stat.y, use = "p"), cor(rk(data.frame(log2FoldChange = m$log2FoldChange.x, pvalue = m$pvalue.x)), rk(data.frame(log2FoldChange = m$log2FoldChange.y, pvalue = m$pvalue.y)), use = "p", method = "spearman"),
              mean(sign(m$log2FoldChange.x[m$ensembl %in% sp]) == sign(m$log2FoldChange.y[m$ensembl %in% sp]), na.rm = TRUE))) }
cat("DONE\n"); sink()
