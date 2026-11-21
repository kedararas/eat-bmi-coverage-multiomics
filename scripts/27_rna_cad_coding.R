# Step 2f: hypertension/CAD-adjusted BMI model on the 39-donor set under three codings of "Y* (family)" CAD (D57 among RNA-seq donors; D30 has no RNA-seq).
#   confirmed: entries 'Y* (family)' are not CAD (CAD = recorded diagnosis: "Y" or "Y* (mild)"); for comparison
#   assumed:   entries 'Y* (family)' are CAD (the coding used in the paper: the donor had CAD, family history noted in addition)
#   dropped:   D57 treated as unknown and left out of the adjusted model
suppressMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "rna")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
md$cad_confirmed <- md$cad; md$cad_assumed <- md$cad; md[c("D30", "D57"), "cad_assumed"] <- 1; md$cad_dropped <- md$cad; md[c("D30", "D57"), "cad_dropped"] <- NA
sink(file.path(O, "27_rna_cad_coding.log"), split = TRUE); D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55")
cat("D57: BMI", md["D57", "bmi"], "(highest of the RNA-seq donors:", md["D57", "bmi"] == max(md[D39, "bmi"]), ") | hypertension", md["D57", "htn"], "| anterior coverage", md["D57", "efc_ant"], "\n")
fit <- function(tt, v) { s <- grep(paste0(tt, "$"), colnames(cnt), value = TRUE); d <- sub("[AM]$", "", s); cd <- md[d, ]; rownames(cd) <- s; cd$cadv <- cd[[v]]; ok <- d %in% D39 & complete.cases(cd[, c("age", "sex", "bmi", "htn", "cadv")]); cd <- cd[ok, ]; cd$sex <- factor(cd$sex); cd$age <- cd$age - mean(cd$age); cd$bmi <- cd$bmi - mean(cd$bmi)
  y <- cnt[, rownames(cd)]; keep <- filterByExpr(DGEList(y), design = model.matrix(~ age + sex + htn + cadv + bmi, cd)); dds <- DESeq(DESeqDataSetFromMatrix(y[keep, ], cd, ~ age + sex + htn + cadv + bmi), quiet = TRUE); r <- as.data.frame(results(dds, name = "bmi")); r$ensembl <- rownames(r)
  list(r = r, n = nrow(cd), ncad = sum(cd$cadv), rbc = cor(cd$bmi, cd$cadv), cadsig = sum(results(dds, name = "cadv")$padj < 0.1, na.rm = TRUE), htnsig = sum(results(dds, name = "htn")$padj < 0.1, na.rm = TRUE)) }
for (tt in c("A", "M")) { p <- read.csv(file.path(O, sprintf("DE_qcpass39_primary_%s.csv", tt))); sp <- p$ensembl[which(p$padj < 0.1)]
  for (v in c("cad_confirmed", "cad_assumed", "cad_dropped")) { f <- fit(tt, v); sg <- f$r$ensembl[which(f$r$padj < 0.1)]; m <- merge(p, f$r, by = "ensembl"); write.csv(f$r, file.path(O, sprintf("DE_qcpass39_htn_%s_%s.csv", v, tt)), row.names = FALSE)
    cat(sprintf("tissue %s | %-13s | n %d, CAD yes %d, BMI-CAD r %.2f | BMI genes FDR<0.1: %4d; of the %d primary genes retained: %3d | BMI effect correlation with primary (Wald) %.2f | genes associated with CAD itself: %d; with hypertension: %d\n", tt, sub("cad_", "", v), f$n, f$ncad, f$rbc, length(sg), length(sp), length(intersect(sg, sp)), cor(m$stat.x, m$stat.y, use = "p"), f$cadsig, f$htnsig)) } }
cat("DONE\n"); sink()
