# Step 2: differential expression from the STAR reverse-strand counts, all 40 donors (the 39-donor primary set is in script 24).
# Model per tissue: ~ age + sex + BMI (age, BMI centred), DESeq2, BH FDR.
suppressMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); OUT <- file.path(OUT_DIR, "rna")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE))
md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
md$cad_fam1 <- md$cad; md[c("D30", "D57"), "cad_fam1"] <- 1      # alternative coding: "Y* (family)" read as CAD present
sink(file.path(OUT, "20_rna_de.log"), split = TRUE)
cat("counts:", dim(cnt), "| R", R.version.string, "| DESeq2", as.character(packageVersion("DESeq2")), "\n")
summ <- list()
fit <- function(tag, tissue, design, coef, donors = NULL, filter = "filterByExpr", extra = NULL) {
  s <- grep(paste0(tissue, "$"), colnames(cnt), value = TRUE); d <- sub("[AM]$", "", s)
  cd <- md[d, ]; rownames(cd) <- s; cd$donor <- d
  if (!is.null(extra)) cd <- extra(cd)
  vars <- all.vars(design); ok <- complete.cases(cd[, vars, drop = FALSE]); if (!is.null(donors)) ok <- ok & cd$donor %in% donors
  cd <- cd[ok, ]; cd$sex <- factor(cd$sex); for (v in intersect(vars, c("age", "bmi", "efc_ant", "efc_post"))) cd[[v]] <- cd[[v]] - mean(cd[[v]])
  y <- cnt[, rownames(cd)]; mm <- model.matrix(design, cd)
  keep <- if (filter == "filterByExpr") filterByExpr(DGEList(y), design = mm) else rowSums(y >= 10) >= 8
  dds <- DESeqDataSetFromMatrix(y[keep, ], cd, design); dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, name = coef)); r$ensembl <- rownames(r)
  write.csv(r, file.path(OUT, sprintf("DE_%s_%s.csv", tag, tissue)), row.names = FALSE)
  out <- data.frame(model = tag, tissue = tissue, n = nrow(cd), genes_tested = sum(!is.na(r$padj)), fdr10 = sum(r$padj < 0.1, na.rm = TRUE), fdr05 = sum(r$padj < 0.05, na.rm = TRUE),
                    up10 = sum(r$padj < 0.1 & r$log2FoldChange > 0, na.rm = TRUE), down10 = sum(r$padj < 0.1 & r$log2FoldChange < 0, na.rm = TRUE))
  print(out); summ[[length(summ) + 1]] <<- out
  invisible(dds)
}
noD55 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55")
for (tt in c("A", "M")) {
  dds <- fit("primary", tt, ~ age + sex + bmi, "bmi")
  vs <- assay(vst(dds, blind = TRUE)); write.csv(round(vs, 4), gzfile(file.path(OUT, sprintf("vst_%s.csv.gz", tt))))
  fit("primary_altfilter", tt, ~ age + sex + bmi, "bmi", filter = "count10in8")
  fit("bmi_only", tt, ~ bmi, "bmi")
  fit("htn_cad", tt, ~ age + sex + htn + cad + bmi, "bmi")
  fit("htn_cad_fam1", tt, ~ age + sex + htn + cad_fam1 + bmi, "bmi")
  fit("noD55", tt, ~ age + sex + bmi, "bmi", donors = noD55)
  fit("efc_ant", tt, ~ age + sex + efc_ant, "efc_ant")
  fit("efc_post", tt, ~ age + sex + efc_post, "efc_post")
  fit("joint_bmi", tt, ~ age + sex + efc_ant + bmi, "bmi")
  fit("joint_efc", tt, ~ age + sex + bmi + efc_ant, "efc_ant")
  fit("bmi_efcdonors", tt, ~ age + sex + bmi, "bmi", donors = rownames(md)[!is.na(md$efc_ant)])
  fit("obese_vs_normal", tt, ~ age + sex + grp, "grp_obese_vs_normal",
      extra = function(cd) { cd$grp <- factor(ifelse(cd$bmi >= 30, "obese", ifelse(cd$bmi >= 18.5 & cd$bmi < 25, "normal", NA)), levels = c("normal", "obese")); cd })
}
write.csv(do.call(rbind, summ), file.path(OUT, "DE_summary.csv"), row.names = FALSE)
cat("DONE\n"); sink()
