# Step 2 repeated for coverage, with mask-derived coverage values (donor_metadata_masks.csv).
# DESeq2, as in script 20: coverage alone (anterior, posterior), the mutual-adjustment model ~ age + sex + BMI + anterior coverage, and BMI alone on the same donors.
# Donors: QC-pass set (D55 removed) with coverage, n = 38. Written before the run.
suppressMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); OUT <- file.path(OUT_DIR, "rna")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1)
sink(file.path(OUT, "20c_rna_coverage_masks.log"), split = TRUE)
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); D <- D[!is.na(md[D, "efc_ant"])]
cat(sprintf("donors %d | BMI vs anterior coverage r %.2f | BMI vs posterior r %.2f\n", length(D), cor(md[D, "bmi"], md[D, "efc_ant"]), cor(md[D, "bmi"], md[D, "efc_post"])))
fit <- function(tag, tt, design, coefs) { cd <- md[D, ]; rownames(cd) <- paste0(D, tt); cd$sex <- factor(cd$sex); for (v in c("age", "bmi", "efc_ant", "efc_post")) cd[[v]] <- cd[[v]] - mean(cd[[v]])
  y <- cnt[, rownames(cd)]; keep <- filterByExpr(DGEList(y), design = model.matrix(design, cd)); dds <- DESeq(DESeqDataSetFromMatrix(y[keep, ], cd, design), quiet = TRUE)
  lapply(setNames(coefs, coefs), function(k) { r <- as.data.frame(results(dds, name = k)); r$ensembl <- rownames(r); write.csv(r, file.path(OUT, sprintf("DE_masks_%s_%s_%s.csv", tag, k, tt)), row.names = FALSE); r }) }
sg <- function(r) r$ensembl[which(r$padj < 0.1)]
for (tt in c("A", "M")) {
  a <- fit("alone", tt, ~ age + sex + efc_ant, "efc_ant")$efc_ant; p <- fit("alone", tt, ~ age + sex + efc_post, "efc_post")$efc_post; b <- fit("alone", tt, ~ age + sex + bmi, "bmi")$bmi; j <- fit("joint", tt, ~ age + sex + bmi + efc_ant, c("bmi", "efc_ant"))
  both <- intersect(sg(j$bmi), sg(j$efc_ant)); m <- merge(j$bmi, j$efc_ant, by = "ensembl"); mm <- merge(b, a, by = "ensembl"); opp <- sum(sign(m$stat.x[m$ensembl %in% both]) != sign(m$stat.y[m$ensembl %in% both]))
  cat(sprintf("tissue %s (n=%d): anterior coverage alone %d genes at FDR<0.1; posterior alone %d; BMI alone (same donors) %d\n", tt, length(D), length(sg(a)), length(sg(p)), length(sg(b))))
  cat(sprintf("   joint model ~ age + sex + BMI + anterior coverage: BMI %d genes, coverage %d; both %d, of which opposite sign %d\n", length(sg(j$bmi)), length(sg(j$efc_ant)), length(both), opp))
  cat(sprintf("   Wald statistic correlation, joint BMI vs joint coverage: %+.2f | marginal BMI vs marginal coverage: %+.2f\n", cor(m$stat.x, m$stat.y, use = "p"), cor(mm$stat.x, mm$stat.y, use = "p")))
  m2 <- merge(b, j$bmi, by = "ensembl"); m3 <- merge(a, j$efc_ant, by = "ensembl"); cat(sprintf("   marginal vs joint Wald correlation: BMI %.2f; coverage %.2f\n", cor(m2$stat.x, m2$stat.y, use = "p"), cor(m3$stat.x, m3$stat.y, use = "p"))) }
cat("DONE\n"); sink()
