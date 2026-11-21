# Step 2i: is epicardial fat coverage (local adiposity), rather than BMI, associated with inflammatory, fibrotic and electrical-remodelling gene programs
# in epicardial fat and in the underlying myocardium?
# Exposure: coverage computed from the mask files (out/coverage/coverage_from_masks.csv; coverage = 100 x (1 - sum of tissue-mask pixels / heart-mask pixels)).
# Anterior coverage is primary (tissue was sampled from the anterior LV); posterior as comparison. 38 donors with coverage and both libraries passing QC.
# Models: ~ age + sex + coverage, and ~ age + sex + BMI + coverage. Program-level statistic: mean limma-voom t of the set minus mean t of all genes.
# Null: Smith permutation of coverage (Winkler et al. 2014; residual on the other covariates shuffled among donors, added back to the fitted values, full model
# refitted), 500 permutations (runs executed in parallel). Sets fixed before the run: Hallmark programs, two curated lists written here (fibrosis; cardiac
# electrical genes), and marker sets. Jobs: anterior alone, anterior adjusted for BMI, posterior alone; both tissues.
suppressMessages({library(edgeR); library(limma); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "coverage")
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
mk <- read.csv(file.path(OUT_DIR, "coverage", "coverage_from_masks.csv")); mk <- mk[grepl("^D", mk$donor) & mk$donor != "D16", ]; rownames(mk) <- mk$donor; rec <- md[, c("efc_ant", "efc_post")]
has <- intersect(rownames(md), rownames(mk)); md[has, "efc_ant"] <- mk[has, "ant_cov_sum"]; md[has, "efc_post"] <- mk[has, "pos_cov_sum"]; md$efc_avg <- (md$efc_ant + md$efc_post) / 2
sink(file.path(O, "29c_coverage_from_masks.log"), split = TRUE); NPERM <- 500
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
SETS <- c(HS[c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM")],
  list(FIBROSIS_curated = c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A1","FN1","POSTN","TGFB1","TGFB2","CCN2","LOX","LOXL2","MMP2","MMP9","TIMP1","ACTA2","SERPINE1","THBS1","LUM","DCN","FAP","PDGFRB"),
       ELECTRICAL_curated = c("SCN5A","SCN1B","SCN4B","KCNJ2","KCNJ12","KCNH2","KCNQ1","KCNE1","KCND3","KCNIP2","KCNA5","KCNJ11","ABCC9","KCNJ8","KCNK3","CACNA1C","CACNB2","CACNA2D1","RYR2","ATP2A2","PLN","SLC8A1","CASQ2","CAMK2D","GJA1","GJA5","GJC1","HCN4","HCN2","ANK2","DSP","PKP2","NPPA","NPPB"),
       Macrophage_markers = c("CD68","CD163","MRC1","MARCO","MSR1","CD14","ITGAM","LYZ","CSF1R"), Tcell_markers = c("CD3D","CD3E","CD2","CD8A","CD4","IL7R","CCL5"), Fibroblast_markers = c("COL1A1","COL1A2","DCN","LUM","PDGFRA","FAP","THY1")))
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); D <- D[!is.na(md[D, "efc_ant"])]
cat(sprintf("donors %d | anterior coverage %.1f-%.1f (median %.1f) | posterior %.1f-%.1f | BMI vs anterior coverage r %.2f | anterior vs posterior r %.2f | donors below 65 %% anterior coverage: %s\n", length(D), min(md[D, "efc_ant"]), max(md[D, "efc_ant"]), median(md[D, "efc_ant"]), min(md[D, "efc_post"]), max(md[D, "efc_post"]),
            cor(md[D, "bmi"], md[D, "efc_ant"]), cor(md[D, "efc_ant"], md[D, "efc_post"]), paste(D[md[D, "efc_ant"] < 65], round(md[D[md[D, "efc_ant"] < 65], "efc_ant"]), collapse = ", ")))
cat(sprintf("mask-derived vs donor-workbook values, %d donors: anterior r %.3f, posterior r %.3f | anterior changed by > 1 point: %s\n", length(D), cor(md[D, "efc_ant"], rec[D, "efc_ant"]), cor(md[D, "efc_post"], rec[D, "efc_post"]), paste(D[abs(md[D, "efc_ant"] - rec[D, "efc_ant"]) > 1], collapse = " ")))
RES <- list()
run <- function(tt, expo, adjust_bmi, donors = D, label = "") {
  s <- paste0(donors, tt); cd <- md[donors, ]; cd$sex <- factor(cd$sex); cd$x <- cd[[expo]]
  base <- if (adjust_bmi) model.matrix(~ age + sex + bmi, cd) else model.matrix(~ age + sex, cd); X <- cbind(base, x = cd$x)
  y <- DGEList(cnt[, s]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); v <- voom(y, X); g <- s0[match(rownames(v), rownames(cnt))]
  tf <- function(Xp) eBayes(lmFit(v, Xp))$t[, "x"]; st <- function(t) { ok <- !is.na(g); t <- t[ok]; gg <- g[ok]; sapply(SETS, function(S) mean(t[gg %in% S]) - mean(t)) }
  ft <- eBayes(lmFit(v, X)); tt0 <- topTable(ft, coef = "x", number = Inf, sort.by = "none"); obs <- st(ft$t[, "x"])
  fit0 <- lm.fit(base, cd$x); rs <- fit0$residuals; fv <- fit0$fitted.values; perm <- replicate(NPERM, { Xp <- X; Xp[, "x"] <- fv + sample(rs); st(tf(Xp)) })
  p <- sapply(names(obs), function(k) (1 + sum(abs(perm[k, ] - median(perm[k, ])) >= abs(obs[k] - median(perm[k, ])))) / (NPERM + 1))
  out <- data.frame(tissue = ifelse(tt == "A", "EAT", "myocardium"), exposure = expo, bmi_adjusted = adjust_bmi, label = label, n = length(donors), set = names(obs), n_genes = sapply(SETS, function(S) sum(g %in% S)), stat = round(obs, 3), perm_p = round(p, 3), genes_fdr10 = sum(tt0$adj.P.Val < 0.1), row.names = NULL)
  out }
show <- function(o) { cat(sprintf("\n--- %s | %s%s | n %d | genes at FDR<0.1 (limma-voom): %d %s\n", o$tissue[1], o$exposure[1], ifelse(o$bmi_adjusted[1], ", BMI-adjusted", ""), o$n[1], o$genes_fdr10[1], o$label[1])); for (i in seq_len(nrow(o))) cat(sprintf("   %-34s (%3d genes) mean-t %+.3f | permutation p %.3f %s\n", o$set[i], o$n_genes[i], o$stat[i], o$perm_p[i], ifelse(o$perm_p[i] < 0.05, "*", ""))) }
lo <- D[md[D, "efc_ant"] >= 65]
jobs <- list(); for (tt in c("A", "M")) jobs <- c(jobs, list(list(tt, "efc_ant", FALSE, D, "| mask-derived coverage"), list(tt, "efc_ant", TRUE, D, "| mask-derived coverage"), list(tt, "efc_post", FALSE, D, "| mask-derived coverage")))
RNGkind("L'Ecuyer-CMRG"); RES <- parallel::mclapply(jobs, function(j) { sink(nullfile()); o <- run(j[[1]], j[[2]], j[[3]], donors = j[[4]], label = j[[5]]); sink(); o }, mc.cores = 6)
for (o in RES) show(o)
write.csv(do.call(rbind, RES), file.path(O, "coverage_program_tests_masks.csv"), row.names = FALSE); cat("DONE\n"); sink()
