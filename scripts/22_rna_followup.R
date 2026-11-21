# Step 2c: follow-up checks on the transcriptome results.
#  (a) deposited GEO sample characteristics vs the donor workbook; (b) RNA integrity and the shared EAT-myocardium axis; (c) the right null for cross-set pairs;
#  (d) BMI vs coverage effect correlation on identical donors, raw and shrunken; (e) what the shared axis is.
suppressMessages({library(DESeq2); library(org.Hs.eg.db); library(msigdbr); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE))
source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "rna"); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1); qc <- read.csv(file.path(OUT_DIR, "rna_library_qc.csv"), row.names = 1)
sink(file.path(O, "22_rna_followup.log"), split = TRUE)
g <- read.csv(file.path(OUT_DIR, "public", "GSE334029_sample_characteristics.csv"), check.names = FALSE); rownames(g) <- g$library
d <- g[["donor id"]]; yn <- function(v) ifelse(v == "yes", 1, ifelse(v == "no", 0, NA))
cat(sprintf("[a] GEO samples %d | age agrees %d | sex agrees %d | BMI agrees %d | anterior coverage agrees %d (missing in both %d) | hypertension agrees %d | diabetes agrees %d | CAD agrees with the family-history-only = no coding %d, with family = yes %d\n", nrow(g),
            sum(as.numeric(g$age) == md[d, "age"]), sum(tolower(md[d, "sex"]) == g$Sex), sum(abs(as.numeric(g$bmi) - md[d, "bmi"]) < 0.051), sum(abs(suppressWarnings(as.numeric(g[["anterior eat_coverage_percent"]])) - md[d, "efc_ant"]) < 0.006, na.rm = TRUE), sum(is.na(md[d, "efc_ant"])),
            sum(yn(g$hypertension) == md[d, "htn"] | (is.na(yn(g$hypertension)) & is.na(md[d, "htn"]))), sum(yn(g$diabetes) == md[d, "diabetes"] | (is.na(yn(g$diabetes)) & is.na(md[d, "diabetes"]))),
            sum(yn(g[["coronary artery_disease"]]) == md[d, "cad"] | (is.na(yn(g[["coronary artery_disease"]])) & is.na(md[d, "cad"]))), sum(yn(g[["coronary artery_disease"]]) == ifelse(d %in% c("D30", "D57"), 1, md[d, "cad"]) | (is.na(yn(g[["coronary artery_disease"]])) & is.na(md[d, "cad"])))))
cat("    GEO values for non-plain entries:", paste(sprintf("%s CAD=%s HTN=%s", g$library[d %in% c("D14", "D46", "D57")], g[["coronary artery_disease"]][d %in% c("D14", "D46", "D57")], g$hypertension[d %in% c("D14", "D46", "D57")]), collapse = "; "), "\n")
rin <- setNames(as.numeric(g[["rna integrity_number"]]), g$library); donors <- sort(unique(d)); rA <- rin[paste0(donors, "A")]; rM <- rin[paste0(donors, "M")]
cat(sprintf("[b] RIN: EAT %.1f-%.1f (median %.1f); myocardium %.1f-%.1f (median %.1f); missing %d | EAT vs myocardium RIN across donors r %.2f | RIN vs BMI: EAT r %.2f, myocardium r %.2f | RIN vs unique mapping %%: EAT r %.2f, myocardium r %.2f\n",
            min(rA), max(rA), median(rA), min(rM), max(rM), median(rM), sum(is.na(rin)), cor(rA, rM), cor(rA, md[donors, "bmi"]), cor(rM, md[donors, "bmi"]), cor(rA, qc[paste0(donors, "A"), "uniq_pct"]), cor(rM, qc[paste0(donors, "M"), "uniq_pct"])))
sym <- function(e) unname(mapIds(org.Hs.eg.db, keys = e, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
V <- lapply(c(A = "A", M = "M"), function(t) { v <- as.matrix(read.csv(gzfile(file.path(O, sprintf("vst_%s.csv.gz", t))), row.names = 1, check.names = FALSE)); s <- sym(rownames(v)); k <- !is.na(s) & !duplicated(s); v <- v[k, ]; rownames(v) <- s[k]; colnames(v) <- sub("[AM]$", "", colnames(v)); v })
stopifnot(identical(colnames(V$A), donors)); Z <- lapply(V, function(v) t(scale(t(v)))); H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name)
score <- function(z, genes) colMeans(z[intersect(genes, rownames(z)), , drop = FALSE]); SA <- sapply(HS, function(x) score(Z$A, x)); SM <- sapply(HS, function(x) score(Z$M, x))
pc <- function(x, y, C = NULL) { ok <- complete.cases(cbind(x, y, C)); x <- x[ok]; y <- y[ok]; if (!is.null(C)) { C <- as.matrix(C)[ok, , drop = FALSE]; x <- resid(lm(x ~ C)); y <- resid(lm(y ~ C)) }; cor(x, y) }
bmi <- md[donors, "bmi"]; lead <- list(c("EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE"), c("INTERFERON_GAMMA_RESPONSE", "INTERFERON_GAMMA_RESPONSE"), c("GLYCOLYSIS", "GLYCOLYSIS"), c("INFLAMMATORY_RESPONSE", "INFLAMMATORY_RESPONSE"))
for (p in lead) { a <- SA[, paste0("HALLMARK_", p[1])]; c2 <- SM[, paste0("HALLMARK_", p[2])]
  cat(sprintf("[b] %s / %s: BMI-adjusted %.2f | + RIN of both tissues %.2f | + RIN, unique mapping %%, detected genes of both tissues %.2f | EAT score vs EAT RIN r %.2f, myocardium score vs myocardium RIN r %.2f\n", p[1], p[2], pc(a, c2, cbind(bmi)), pc(a, c2, cbind(bmi, rA, rM)),
              pc(a, c2, cbind(bmi, rA, rM, qc[paste0(donors, "A"), "uniq_pct"], qc[paste0(donors, "M"), "uniq_pct"], qc[paste0(donors, "A"), "detected_genes"], qc[paste0(donors, "M"), "detected_genes"])), cor(a, rA), cor(c2, rM))) }
common <- intersect(rownames(Z$A), rownames(Z$M)); zA <- Z$A[common, ]; zM <- Z$M[common, ]
n1 <- replicate(1000, { x <- sample(common, 200); pc(colMeans(zA[x, ]), colMeans(zM[x, ]), cbind(bmi)) }); n2 <- replicate(1000, { x <- sample(common, 200); y <- sample(common, 200); pc(colMeans(zA[x, ]), colMeans(zM[y, ]), cbind(bmi)) })
cat(sprintf("[c] null, same 200 random genes in both tissues: median %.2f, 95th %.2f, 99th %.2f | null, different random genes in each tissue: median %.2f, 95th %.2f, 99th %.2f, min %.2f\n", median(n1), quantile(n1, .95), quantile(n1, .99), median(n2), quantile(n2, .95), quantile(n2, .99), min(n2)))
n3 <- replicate(1000, { x <- sample(common, 200); pc(colMeans(zA[x, ]), colMeans(zM[x, ]), cbind(bmi, rA, rM)) }); cat(sprintf("    same-gene null after also adjusting for RIN of both tissues: median %.2f, 95th %.2f, 99th %.2f\n", median(n3), quantile(n3, .95), quantile(n3, .99)))
mA <- colMeans(zA); mM <- colMeans(zM); cat(sprintf("[e] mean z-score over all genes per donor: EAT vs myocardium r %.2f (this is the shared global axis a random gene set picks up)\n", cor(mA, mM)))
pA <- prcomp(t(zA)); pM <- prcomp(t(zM)); cat(sprintf("    PC1 variance share: EAT %.2f, myocardium %.2f | EAT PC1 vs myocardium PC1 r %.2f\n", summary(pA)$importance[2, 1], summary(pM)$importance[2, 1], cor(pA$x[, 1], pM$x[, 1])))
co <- function(x, lab) cat(sprintf("    %s vs: RIN %.2f | unique mapping %.2f | detected genes %.2f | log depth %.2f | BMI %.2f | age %.2f | male %.2f | brain death %.2f\n", lab, cor(x[[1]], x[[2]]), cor(x[[1]], x[[3]]), cor(x[[1]], x[[4]]), cor(x[[1]], x[[5]]), cor(x[[1]], bmi), cor(x[[1]], md[donors, "age"]), cor(x[[1]], md[donors, "sex"] == "Male"), cor(x[[1]], md[donors, "cod"] == "Brain Death")))
co(list(pA$x[, 1], rA, qc[paste0(donors, "A"), "uniq_pct"], qc[paste0(donors, "A"), "detected_genes"], log10(qc[paste0(donors, "A"), "counts_rev"])), "EAT PC1"); co(list(pM$x[, 1], rM, qc[paste0(donors, "M"), "uniq_pct"], qc[paste0(donors, "M"), "detected_genes"], log10(qc[paste0(donors, "M"), "counts_rev"])), "myocardium PC1")
ct <- c(Macrophage = "CD68", Tcell = "CD3E", Hemoglobin = "HBB", Neutrophil = "S100A8", Stress = "FOS", Hypoxia = "VEGFA", Interferon = "ISG15", Proliferation = "MKI67"); ct <- ct[ct %in% common]
cat("    same single gene in both tissues, across donors, r:", paste(sprintf("%s(%s) %.2f", names(ct), ct, sapply(ct, function(x) cor(zA[x, ], zM[x, ]))), collapse = "; "), "\n")
gr <- sapply(sample(common, 3000), function(x) cor(zA[x, ], zM[x, ])); cat(sprintf("    single-gene EAT-myocardium correlation across donors, 3000 random genes: median %.2f, share > 0.3: %.2f, share > 0.5: %.2f\n", median(gr), mean(gr > 0.3), mean(gr > 0.5)))
# (d) BMI vs coverage on the same 38 donors
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE))
for (t in c("A", "M")) { b <- read.csv(file.path(O, sprintf("DE_bmi_efcdonors_%s.csv", t))); e <- read.csv(file.path(O, sprintf("DE_efc_ant_%s.csv", t))); p <- read.csv(file.path(O, sprintf("DE_primary_%s.csv", t))); m <- merge(b, e, by = "ensembl"); m2 <- merge(p, e, by = "ensembl")
  sh <- function(r) { r <- r[!is.na(r$log2FoldChange) & !is.na(r$lfcSE), ]; a <- ashr::ash(r$log2FoldChange, r$lfcSE, mixcompdist = "normal", method = "shrink"); setNames(ashr::get_pm(a), r$ensembl) }
  sb <- sh(b); se <- sh(e); k <- intersect(names(sb), names(se)); sp <- sh(p); k2 <- intersect(names(sp), names(se))
  cat(sprintf("[d] tissue %s, BMI vs anterior coverage per-gene effects: same 38 donors: Wald r %.2f, raw LFC r %.2f, ashr-shrunken LFC r %.2f | primary n=40 BMI vs n=38 coverage: Wald r %.2f, raw LFC r %.2f, shrunken r %.2f | Spearman of Wald (same donors) %.2f\n", t,
              cor(m$stat.x, m$stat.y, use = "p"), cor(m$log2FoldChange.x, m$log2FoldChange.y, use = "p"), cor(sb[k], se[k]), cor(m2$stat.x, m2$stat.y, use = "p"), cor(m2$log2FoldChange.x, m2$log2FoldChange.y, use = "p"), cor(sp[k2], se[k2]), cor(m$stat.x, m$stat.y, use = "p", method = "spearman"))) }
cat("DONE\n"); sink()
