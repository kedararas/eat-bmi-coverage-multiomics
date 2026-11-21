# Replication of the P8 epicardial-fat adiposity result in two further public cohorts with lean / obese labels only.
#   GSE179455 (PMID 34283808): 19 epicardial fat samples; lean 7, obese/overweight 7, type 2 diabetic 5; two sequencing platforms.
#   GSE125856 (PMID 30996144): 10 cardiac-surgery patients, epicardial + mediastinal + subcutaneous fat; lean 5, obese 5; chosen by the authors for high vs low UCP1.
# Same pre-specified tests as script 80 (T1 metabolic programs expected lower in obese; T2 inflammatory / interferon / EMT; T3 P8 gene sets; T4 per-gene agreement).
# Contrast: obese vs lean (positive = higher in obese). Sex is not deposited and is inferred from XIST and RPS4Y1. Null: group labels permuted among patients (limma-voom).
suppressMessages({library(DESeq2); library(edgeR); library(limma); library(fgsea); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261001)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "replication"); R <- file.path(OUT_DIR, "rna"); IN <- PUBLIC_DIR
sink(file.path(O, "81_replication_categorical.log"), split = TRUE)
sym <- function(e) unname(mapIds(org.Hs.eg.db, keys = e, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
a <- read.csv(file.path(R, "DE_qcpass39_primary_A.csv")); a$symbol <- sym(a$ensembl); a <- a[!is.na(a$symbol) & !is.na(a$stat), ]; a <- a[order(a$pvalue), ]; a <- a[!duplicated(a$symbol), ]; rownames(a) <- a$symbol
up <- a$symbol[which(a$padj < 0.1 & a$log2FoldChange > 0)]; dn <- a$symbol[which(a$padj < 0.1 & a$log2FoldChange < 0)]
key <- c("FATTY_ACID_METABOLISM", "ADIPOGENESIS", "OXIDATIVE_PHOSPHORYLATION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB")
ALL <- list()
analyse <- function(tag, M, cd, covars = "sex", nperm = 1000) {
  cat(sprintf("\n################ %s\nsamples %d: lean %d, obese %d | inferred sex: %s | library size (M) %.1f-%.1f\n", tag, nrow(cd), sum(cd$grp == "lean"), sum(cd$grp == "obese"), paste(names(table(cd$sex)), table(cd$sex), collapse = ", "), min(colSums(M)) / 1e6, max(colSums(M)) / 1e6))
  print(table(group = cd$grp, sex = cd$sex)); if ("batch" %in% colnames(cd)) print(table(group = cd$grp, batch = cd$batch))
  covars <- covars[sapply(covars, function(v) length(unique(cd[[v]])) > 1)]; des <- as.formula(paste("~", paste(c(covars, "grp"), collapse = " + "))); X <- model.matrix(des, cd); cf <- "grpobese"
  if (qr(X)$rank < ncol(X)) { cat("design not full rank with", covars, "- dropping covariates\n"); des <- ~ grp; X <- model.matrix(des, cd) }
  cat("model:", deparse(des), "\n"); keep <- filterByExpr(DGEList(M), design = X); y <- M[keep, ]
  r <- as.data.frame(results(DESeq(DESeqDataSetFromMatrix(y, cd, des), quiet = TRUE), name = "grp_obese_vs_lean")); r$symbol <- rownames(r); rr <- r[!is.na(r$pvalue), ]; write.csv(r, file.path(O, sprintf("DE_%s_obese_vs_lean.csv", gsub("[^A-Za-z0-9]+", "_", tag))), row.names = FALSE)
  cat(sprintf("DESeq2: genes tested %d | FDR<0.1 %d | nominal p<0.05 %.1f %%\n", sum(!is.na(r$padj)), sum(r$padj < 0.1, na.rm = TRUE), 100 * mean(rr$pvalue < 0.05)))
  f <- fgsea(c(HS, list(P8_up = up, P8_down = dn)), sort(setNames(sign(rr$log2FoldChange) * -log10(pmax(rr$pvalue, 1e-300)), rr$symbol), decreasing = TRUE), minSize = 10, eps = 0); ne <- setNames(f$NES, f$pathway)
  v <- voom(calcNormFactors(DGEList(y)), X); tf <- function(Xp) eBayes(lmFit(v, Xp))$t[, cf]
  stat <- function(t) { g <- names(t); s <- a[intersect(a$symbol[which(a$padj < 0.1)], g), ]; c(set_contrast = mean(t[intersect(up, g)]) - mean(t[intersect(dn, g)]), sign_agree = mean(sign(t[s$symbol]) == sign(s$stat)), genome_r = cor(t[intersect(g, a$symbol)], a[intersect(g, a$symbol), "stat"]), sapply(key, function(k) mean(t[intersect(HS[[k]], g)]) - mean(t))) }
  obs <- stat(tf(X)); gcol <- which(colnames(X) == cf); strata <- if ("batch" %in% colnames(cd) && length(unique(cd$batch)) > 1) cd$batch else rep("a", nrow(cd))
  perm <- replicate(nperm, { Xp <- X; for (b in unique(strata)) { i <- which(strata == b); Xp[i, gcol] <- sample(X[i, gcol]) }; stat(tf(Xp)) })
  out <- data.frame(cohort = tag, test = names(obs), NES = c(NA, NA, NA, ne[key]), observed = obs, null_median = apply(perm, 1, median), p_two_sided = sapply(names(obs), function(k) (1 + sum(abs(perm[k, ] - median(perm[k, ])) >= abs(obs[k] - median(perm[k, ])))) / (nperm + 1)),
                    p_lower = sapply(names(obs), function(k) (1 + sum(perm[k, ] <= obs[k])) / (nperm + 1)), p_upper = sapply(names(obs), function(k) (1 + sum(perm[k, ] >= obs[k])) / (nperm + 1)), n = nrow(cd))
  cat(sprintf("P8 gene sets by fgsea: P8_down NES %+.2f, P8_up NES %+.2f | P8-significant genes present %d\n", ne["P8_down"], ne["P8_up"], sum(a$symbol[which(a$padj < 0.1)] %in% rownames(v))))
  cat("test: fgsea NES | observed mean-t statistic | null median | sample-permutation p (two-sided)\n"); for (i in seq_len(nrow(out))) cat(sprintf("   %-34s %6s | %+.3f | %+.3f | p %.3f\n", out$test[i], ifelse(is.na(out$NES[i]), "", sprintf("%+.2f", out$NES[i])), out$observed[i], out$null_median[i], out$p_two_sided[i]))
  lead <- c("CHIA", "ADIPOQ", "CIDEA", "PPARG", "SPP1", "THY1", "FAP", "ISG15", "COL1A1", "ALDH1A3"); cat("lead genes, P8 Wald -> here:", paste(sprintf("%s %+.1f -> %s", lead, a[lead, "stat"], ifelse(lead %in% rr$symbol, sprintf("%+.1f", rr$stat[match(lead, rr$symbol)]), "n.t.")), collapse = "; "), "\n")
  ALL[[tag]] <<- out; invisible(out) }
sexcall <- function(M) { cpm <- t(t(M) / colSums(M)) * 1e6; yg <- intersect(c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY"), rownames(M)); y <- colSums(cpm[yg, , drop = FALSE]); x <- if ("XIST" %in% rownames(M)) cpm["XIST", ] else rep(NA, ncol(M))
  cat(sprintf("   sex inference: %d Y-linked genes available; XIST %s; summed Y CPM sorted: %s\n", length(yg), ifelse("XIST" %in% rownames(M), "available", "absent from the table"), paste(round(sort(y), 1), collapse = " ")))
  if (length(yg) == 0 && "XIST" %in% rownames(M)) { cat("   no Y-linked genes in the table; using XIST CPM (sorted):", paste(round(sort(x), 1), collapse = " "), "\n"); return(setNames(ifelse(x > 10, "F", "M"), colnames(M))) }
  setNames(ifelse(y > 5, "M", "F"), colnames(M)) }
# ---- GSE179455
C <- read.delim(gzfile(file.path(IN, "GSE179455", "GSE179455_RawCounts.tsv.gz")), check.names = FALSE); cat("GSE179455 table:", dim(C), "| non-integer cells:", sum(as.matrix(C[, -(1:2)]) %% 1 != 0), "\n")
M <- rowsum(round(as.matrix(C[, -(1:2)])), ifelse(is.na(C$symbol) | C$symbol == "", C$ensembl, C$symbol)); storage.mode(M) <- "integer"
cd <- data.frame(row.names = colnames(M), status = sub("_.*$", "", colnames(M)), pid = sub("^.*_P?", "", colnames(M))); cd$sex <- factor(sexcall(M)[rownames(cd)]); cd$batch <- factor(ifelse(cd$pid %in% c("46", "54"), "HiSeq4000", "NovaSeq"))
cat("status:", paste(names(table(cd$status)), table(cd$status)), "| platform by status:\n"); print(table(cd$status, cd$batch))
k <- cd$status %in% c("Lean", "Obese"); c1 <- droplevels(cd[k, ]); c1$grp <- factor(ifelse(c1$status == "Obese", "obese", "lean"), levels = c("lean", "obese")); analyse("GSE179455 epicardial fat, obese/overweight vs lean", M[, rownames(c1)], c1)
k2 <- k & cd$batch == "NovaSeq"; c2 <- droplevels(cd[k2, ]); c2$grp <- factor(ifelse(c2$status == "Obese", "obese", "lean"), levels = c("lean", "obese")); analyse("GSE179455 epicardial fat, NovaSeq samples only", M[, rownames(c2)], c2)
# ---- GSE125856
lean <- c("17", "18", "21", "28", "30"); obese <- c("3", "33", "34", "46", "55"); cad <- c("17", "28", "30", "33", "46", "55"); ucp_high <- c("17", "18", "3", "46", "55")
for (dep in c("EAT", "MAT", "SAT")) { X0 <- read.csv(gzfile(file.path(IN, "GSE125856", sprintf("GSE125856_%s_ALL_GEO.csv.gz", dep))), check.names = FALSE); sc <- grep(paste0("^", substr(dep, 1, 1), "[0-9]+$"), colnames(X0), value = TRUE)
  gn <- as.character(X0[[1]]); ok <- !is.na(gn) & gn != "" & complete.cases(X0[, sc]); X0 <- X0[ok, ]; gn <- gn[ok]; M2 <- rowsum(round(as.matrix(X0[, sc])), gn); storage.mode(M2) <- "integer"; id <- sub("^[EMS]", "", sc)
  c3 <- data.frame(row.names = sc, pid = id, grp = factor(ifelse(id %in% obese, "obese", "lean"), levels = c("lean", "obese")), cad = factor(id %in% cad), ucp1 = factor(id %in% ucp_high)); c3$sex <- factor(sexcall(M2)[sc])
  if (dep == "EAT") { cat("\nGSE125856 non-integer cells:", sum(as.matrix(X0[, sc]) %% 1 != 0, na.rm = TRUE), "| CAD by group:\n"); print(table(c3$grp, cad = c3$cad)); cat("UCP1-high by group:\n"); print(table(c3$grp, ucp1_high = c3$ucp1)) }
  analyse(sprintf("GSE125856 %s, obese vs lean", c(EAT = "epicardial fat", MAT = "mediastinal fat", SAT = "subcutaneous fat")[dep]), M2, c3, nperm = 1000) }
res <- do.call(rbind, ALL); write.csv(res, file.path(O, "replication_categorical_summary.csv"), row.names = FALSE); cat("DONE\n"); sink()
