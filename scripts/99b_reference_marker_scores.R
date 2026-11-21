# Composition, step 2 (written before the run): cell-group marker scores in P8 bulk epicardial fat, with markers taken from the single-nucleus reference of
# Puluca et al. 2026 (Zenodo 10.5281/zenodo.22911326). Replaces the fraction estimates of script 99, which did not transfer to bulk data.
# Scores compare donors with each other and make no claim about absolute cell fractions.
# Pre-specification
#   Groups and markers exactly as in script 99: nine groups; per group the genes with signature CPM >= 20 and at least 2-fold above the highest other group,
#     top 60 by that ratio; mitochondrial, ribosomal-protein genes, MALAT1 and NEAT1 excluded; genes must be present in the P8 table.
#   Score: as in scripts 29d / 94 (TMM log2-CPM, each gene residualised on age and sex and z-scored across the 39 donors, mean over the group's markers).
#   Check 1, in the reference: the same score computed on whole-sample pseudobulk of the 20 reference subjects, with markers chosen without the subject scored
#     (leave one subject out), against that subject's true share of counts. A group is usable if r >= 0.6.
#   Check 2, in P8: coherence of each marker set (mean pairwise correlation of its genes across donors) against 1,000 random sets of the same size; a group whose
#     coherence is not above the 95th percentile of random sets is reported as not coherent in bulk and its tests are not interpreted.
#   Primary tests (9; Bonferroni threshold 0.0056): Adipocyte, IAC and ISC scores, each against BMI, mask-derived anterior coverage and recorded CAD
#     (CAD: entries 'Y* (family)' coded as CAD; permutation p for CAD). Background: 2,000 random gene sets of the same size.
#   Secondary: the other six groups against BMI; primary scores against BMI without D57 and D10; ADIPOGENESIS and FATTY_ACID_METABOLISM scores against BMI with and
#     without adjustment for the Adipocyte score, computed after removing from each program the genes that are also Adipocyte markers.
suppressMessages({library(edgeR); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261011)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "composition")
sink(file.path(O, "99b_reference_marker_scores.log"), split = TRUE)
P <- as.matrix(read.csv(gzfile(file.path(O, "puluca_pseudobulk_sample_by_celltype.csv.gz")), row.names = 1, check.names = FALSE)); nn <- read.csv(file.path(O, "puluca_nuclei_per_sample_celltype.csv"))
GRP <- c(AC = "Adipocyte", IAC = "IAC", SC = "Stromal", ISC = "ISC", MP = "Macrophage", TC = "Lymphocyte", BC = "Lymphocyte", EC = "Endothelial", LEC = "Endothelial", PC = "Mural", SMC = "Mural", NC = "Other", GC = "Other", MC = "Other")
smp <- sub("\\|.*$", "", colnames(P)); ct <- sub("^.*\\|", "", colnames(P)); grp <- GRP[ct]; G <- unique(GRP); S <- unique(smp); CG <- list(); NG <- matrix(0, length(S), length(G), dimnames = list(S, G))
for (g in G) { CG[[g]] <- sapply(S, function(s) { k <- which(smp == s & grp == g); if (length(k)) rowSums(P[, k, drop = FALSE]) else rep(0, nrow(P)) }); rownames(CG[[g]]) <- rownames(P); for (s in S) NG[s, g] <- sum(nn$Freq[which(nn$sample == s & GRP[as.character(nn$celltype)] == g)]) }
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); md$cad2 <- md$cad; md[c("D30", "D57"), "cad2"] <- 1
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")); cd <- md[D, ]; cd$sex <- factor(cd$sex); B <- model.matrix(~ age + sex, cd)
y <- DGEList(cnt[, paste0(D, "A")]); keep <- filterByExpr(y, design = B); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); E <- cpm(y, log = TRUE, prior.count = 2); Z <- t(scale(t(E - E %*% B %*% solve(crossprod(B)) %*% t(B)))); colnames(Z) <- D; gz <- s0[match(rownames(Z), rownames(cnt))]
U <- intersect(unique(gz[!is.na(gz)]), rownames(P)); U <- U[!grepl("^MT-|^RPL[0-9]|^RPS[0-9]|^MALAT1$|^NEAT1$", U)]; cpm1 <- function(M) t(t(M) / colSums(M)) * 1e6
sig <- function(use) sapply(G, function(g) { k <- use[NG[use, g] >= 50]; rowMeans(cpm1(CG[[g]][U, k, drop = FALSE])) })
mlist <- function(Sg) setNames(lapply(G, function(g) { oth <- apply(Sg[, G != g, drop = FALSE], 1, max); r <- (Sg[, g] + 1) / (oth + 1); k <- which(Sg[, g] >= 20 & r >= 2); names(sort(r[k], decreasing = TRUE))[seq_len(min(60, length(k)))] }), G)
# check 1: reference, leave one subject out
tot <- sapply(S, function(s) rowSums(sapply(G, function(g) CG[[g]][U, s]))); Lr <- log2(cpm1(tot) + 1); Zr <- t(scale(t(Lr))); Zr[is.na(Zr)] <- 0
truth <- t(sapply(S, function(s) sapply(G, function(g) sum(CG[[g]][U, s])))); truth <- truth / rowSums(truth); sref <- truth * NA
for (s in S) { m <- mlist(sig(setdiff(S, s))); for (g in G) sref[s, g] <- mean(Zr[m[[g]], s]) }
val <- data.frame(group = G, r_reference = sapply(G, function(g) cor(sref[, g], truth[, g]))); M <- mlist(sig(S)); val$n_markers <- lengths(M)
# check 2: coherence in P8
coh <- function(genes) { i <- which(gz %in% genes); if (length(i) < 3) return(NA); r <- cor(t(Z[i, ])); mean(r[upper.tri(r)]) }
val$coherence_P8 <- sapply(G, function(g) coh(M[[g]])); val$coherence_random_p95 <- sapply(G, function(g) quantile(replicate(1000, { i <- sample(nrow(Z), length(M[[g]])); r <- cor(t(Z[i, ])); mean(r[upper.tri(r)]) }), 0.95))
val$usable <- val$r_reference >= 0.6 & val$coherence_P8 > val$coherence_random_p95
cat("##### checks (usable = r in reference >= 0.6 and coherent in P8)\n"); print(format(val, digits = 2), row.names = FALSE); write.csv(val, file.path(O, "marker_score_checks.csv"), row.names = FALSE)
write.csv(data.frame(group = rep(G, lengths(M)), gene = unlist(M)), file.path(O, "reference_marker_genes.csv"), row.names = FALSE); for (g in c("Adipocyte", "IAC", "ISC")) cat(sprintf("   %s markers: %s\n", g, paste(head(M[[g]], 20), collapse = ", ")))
sc <- function(genes) colMeans(Z[which(gz %in% genes), , drop = FALSE]); SC <- sapply(G, function(g) sc(M[[g]])); write.csv(round(SC, 4), file.path(O, "P8_EAT_reference_marker_scores.csv"))
res <- function(v) { okk <- !is.na(v); r <- rep(NA, length(v)); r[okk] <- lm.fit(B[okk, , drop = FALSE], v[okk])$residuals; r }
expo <- list(BMI = res(cd$bmi), coverage = res(cd$efc_ant), CAD = cd$cad2, BMI_noD57D10 = ifelse(cd$bmi > 41, NA, res(cd$bmi))); OUT <- list()
tst <- function(g, e) { yv <- SC[, g]; x <- expo[[e]]; okk <- !is.na(x); ctt <- cor.test(yv[okk], x[okk]); k <- sum(gz %in% M[[g]]); bg <- replicate(2000, cor(colMeans(Z[sample(nrow(Z), k), okk, drop = FALSE]), x[okk]))
  pp <- if (e == "CAD") { pr <- replicate(10000, cor(yv[okk], sample(x[okk]))); (1 + sum(abs(pr) >= abs(ctt$estimate))) / 10001 } else NA; u <- val$usable[val$group == g]
  OUT[[length(OUT) + 1]] <<- data.frame(group = g, exposure = e, r = ctt$estimate, lo = ctt$conf.int[1], hi = ctt$conf.int[2], p = ctt$p.value, perm_p = pp, n = sum(okk), random_set_share = mean(abs(bg) >= abs(ctt$estimate)), usable = u)
  cat(sprintf("   %-11s vs %-13s r %+.2f (%+.2f to %+.2f), p %.4f%s, n %d | random sets with larger |r| %.3f%s\n", g, e, ctt$estimate, ctt$conf.int[1], ctt$conf.int[2], ctt$p.value, ifelse(is.na(pp), "", sprintf(", permutation p %.4f", pp)), sum(okk), mean(abs(bg) >= abs(ctt$estimate)), ifelse(u, "", "  [not usable]"))) }
cat("\n##### primary tests (Bonferroni threshold 0.0056)\n"); for (g in c("Adipocyte", "IAC", "ISC")) for (e in c("BMI", "coverage", "CAD")) tst(g, e)
cat("\n##### secondary\n"); for (g in setdiff(G, c("Adipocyte", "IAC", "ISC"))) tst(g, "BMI"); for (g in c("Adipocyte", "IAC", "ISC")) tst(g, "BMI_noD57D10")
H <- msigdbr(species = "Homo sapiens", collection = "H"); pc <- function(yv, x, z) { ry <- resid(lm(yv ~ z)); rx <- resid(lm(x ~ z)); r <- cor(ry, rx); df <- length(yv) - 3; c(r, 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df)) }
for (nm in c("ADIPOGENESIS", "FATTY_ACID_METABOLISM")) { gs <- H$gene_symbol[H$gs_name == paste0("HALLMARK_", nm)]; ov <- intersect(gs, M$Adipocyte); yv <- sc(setdiff(gs, M$Adipocyte)); c0 <- cor.test(yv, expo$BMI); c1 <- pc(yv, expo$BMI, SC[, "Adipocyte"])
  cat(sprintf("   %s score (%d genes shared with Adipocyte markers removed) vs BMI: r %+.2f (p %.3f); adjusted for the Adipocyte score: r %+.2f (p %.3f) | score vs Adipocyte score r %+.2f\n", nm, length(ov), c0$estimate, c0$p.value, c1[1], c1[2], cor(yv, SC[, "Adipocyte"]))) }
cat(sprintf("   score correlations: IAC vs ISC %+.2f | IAC vs Adipocyte %+.2f | Adipocyte vs Macrophage %+.2f | Adipocyte vs Stromal %+.2f\n", cor(SC[, "IAC"], SC[, "ISC"]), cor(SC[, "IAC"], SC[, "Adipocyte"]), cor(SC[, "Adipocyte"], SC[, "Macrophage"]), cor(SC[, "Adipocyte"], SC[, "Stromal"])))
write.csv(do.call(rbind, OUT), file.path(O, "P8_reference_marker_score_tests.csv"), row.names = FALSE); cat("DONE\n"); sink()
