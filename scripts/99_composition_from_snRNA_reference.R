# Composition, step 1 (written before the run): cell-type composition of P8 bulk epicardial fat estimated against the single-nucleus reference of
# Puluca et al. 2026 (Zenodo 10.5281/zenodo.22911326; myocardium-associated epicardial fat, 20 subjects, 116,844 nuclei, 14 annotated clusters).
# Questions: (1) is the lower adipogenic signal with BMI a change in composition (less mature-adipocyte signal)? (2) do the inflammatory adipocyte (IAC) and
# stromal (ISC) states of that paper vary with BMI, coverage or recorded coronary disease when estimated from full signatures instead of 5 to 7 markers?
# Pre-specification
#   Reference: pseudobulk counts per subject and cluster (out/composition/puluca_pseudobulk_sample_by_celltype.csv.gz), clusters merged into 9 groups:
#     Adipocyte (AC), IAC, Stromal (SC), ISC, Macrophage (MP), Lymphocyte (TC, BC), Endothelial (EC, LEC), Mural (PC, SMC), Other (NC, GC, MC).
#     A subject contributes to a group's signature if it has at least 50 nuclei of that group. Signature = mean CPM over contributing subjects.
#   Genes: symbols present in both data sets; mitochondrial (MT-), ribosomal protein (RPL, RPS) genes and MALAT1/NEAT1 removed (nuclear vs whole-cell bias).
#   Markers: per group, genes with signature CPM >= 20 and at least 2-fold above the highest other group, top 60 by that ratio.
#   Estimation: non-negative least squares on the markers, bulk CPM ~ signatures, each gene divided by its mean signature; fractions = weights / sum.
#     These are shares of RNA signal, not cell fractions: adipocyte nuclei are under-recovered and nuclear and whole-tissue RNA differ. Only comparisons between donors are used.
#   Validation before any P8 test: leave-one-subject-out in the reference (signatures and markers from the other 19; the left-out subject's total pseudobulk is
#     deconvolved and compared with its true share of counts per group). A group is called estimable if r >= 0.6 across the 20 subjects.
#   P8: 39 donors, epicardial fat, STAR counts summed per symbol, CPM. Fractions and exposures residualised on age and sex.
#   Primary tests (9; Bonferroni threshold 0.0056): Adipocyte, IAC and ISC fractions, each against BMI, mask-derived anterior coverage and recorded CAD
#     (CAD: entries 'Y* (family)' coded as CAD; permutation p for CAD).
#   Secondary: the other groups against BMI; primary fractions against BMI without D57 and D10; agreement of fractions with the marker scores of script 94;
#     ADIPOGENESIS score against BMI with and without adjustment for the Adipocyte fraction.
suppressMessages({library(edgeR); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)}); set.seed(20261010)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "composition")
sink(file.path(O, "99_composition_from_snRNA_reference.log"), split = TRUE)
P <- as.matrix(read.csv(gzfile(file.path(O, "puluca_pseudobulk_sample_by_celltype.csv.gz")), row.names = 1, check.names = FALSE)); nn <- read.csv(file.path(O, "puluca_nuclei_per_sample_celltype.csv"))
GRP <- c(AC = "Adipocyte", IAC = "IAC", SC = "Stromal", ISC = "ISC", MP = "Macrophage", TC = "Lymphocyte", BC = "Lymphocyte", EC = "Endothelial", LEC = "Endothelial", PC = "Mural", SMC = "Mural", NC = "Other", GC = "Other", MC = "Other")
smp <- sub("\\|.*$", "", colnames(P)); ct <- sub("^.*\\|", "", colnames(P)); grp <- GRP[ct]; G <- unique(GRP); S <- unique(smp)
CG <- list(); NG <- matrix(0, length(S), length(G), dimnames = list(S, G))
for (g in G) { CG[[g]] <- sapply(S, function(s) { k <- which(smp == s & grp == g); if (length(k)) rowSums(P[, k, drop = FALSE]) else rep(0, nrow(P)) }); rownames(CG[[g]]) <- rownames(P)
  for (s in S) NG[s, g] <- sum(nn$Freq[which(nn$sample == s & GRP[as.character(nn$celltype)] == g)]) }   # labels with no nuclei in this object (CM, EC2) are ignored
cat("reference: subjects", length(S), "| nuclei per group:", paste(G, colSums(NG), collapse = ", "), "\n")
# P8 bulk
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); md$cad2 <- md$cad; md[c("D30", "D57"), "cad2"] <- 1
D <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55"); s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
ok <- !is.na(s0); Bk <- rowsum(cnt[ok, paste0(D, "A")], s0[ok]); colnames(Bk) <- D
U <- intersect(rownames(Bk), rownames(P)); U <- U[!grepl("^MT-|^RPL[0-9]|^RPS[0-9]|^MALAT1$|^NEAT1$", U)]; cat("genes in both data sets after exclusions:", length(U), "\n")
cpm1 <- function(M) t(t(M) / colSums(M)) * 1e6; Bc <- cpm1(Bk[U, ])
sig <- function(use) { sapply(G, function(g) { k <- use[NG[use, g] >= 50]; if (!length(k)) return(rep(NA, length(U))); rowMeans(cpm1(CG[[g]][U, k, drop = FALSE])) }) }
markers <- function(Sg) { unique(unlist(lapply(colnames(Sg), function(g) { oth <- apply(Sg[, colnames(Sg) != g, drop = FALSE], 1, max); r <- (Sg[, g] + 1) / (oth + 1); k <- which(Sg[, g] >= 20 & r >= 2); names(sort(r[k], decreasing = TRUE))[seq_len(min(60, length(k)))] }))) }
nnls <- function(A, b) { k <- ncol(A); f <- function(w) sum((A %*% w - b)^2); gr <- function(w) as.vector(2 * crossprod(A, A %*% w - b)); o <- optim(rep(1 / k, k), f, gr, method = "L-BFGS-B", lower = 0, control = list(maxit = 5000, factr = 1e5)); o$par }
decon <- function(Sg, m, B) { sc <- rowMeans(Sg[m, ]); A <- Sg[m, ] / sc; W <- apply(B[m, , drop = FALSE] / sc, 2, function(b) nnls(A, b)); rownames(W) <- colnames(Sg); t(t(W) / colSums(W)) }
# validation: leave one subject out
truth <- t(sapply(S, function(s) sapply(G, function(g) sum(CG[[g]][U, s])))); truth <- truth / rowSums(truth); est <- truth * NA
for (s in S) { Sg <- sig(setdiff(S, s)); m <- markers(Sg); tot <- matrix(rowSums(sapply(G, function(g) CG[[g]][U, s])), ncol = 1, dimnames = list(U, s)); est[s, ] <- decon(Sg, m, cpm1(tot))[, 1] }
val <- data.frame(group = G, r = sapply(G, function(g) cor(est[, g], truth[, g])), mean_true = colMeans(truth), mean_est = colMeans(est), mean_abs_err = colMeans(abs(est - truth))); val$estimable <- val$r >= 0.6
cat("\n##### validation, leave-one-subject-out in the reference (true = share of counts)\n"); print(format(val, digits = 2), row.names = FALSE); write.csv(val, file.path(O, "validation_leave_one_subject_out.csv"), row.names = FALSE)
# P8
Sg <- sig(S); m <- markers(Sg); cat("\nmarkers used:", length(m), "| per group:", paste(G, sapply(G, function(g) { oth <- apply(Sg[, G != g], 1, max); sum(m %in% names(which(Sg[, g] >= 20 & (Sg[, g] + 1) / (oth + 1) >= 2))) }), collapse = ", "), "\n")
Fr <- t(decon(Sg, m, Bc)); write.csv(round(Fr, 4), file.path(O, "P8_EAT_fractions.csv")); cat("P8 estimated shares, mean (range):", paste(sprintf("%s %.2f (%.2f-%.2f)", G, colMeans(Fr), apply(Fr, 2, min), apply(Fr, 2, max)), collapse = "; "), "\n")
cd <- md[D, ]; cd$sex <- factor(cd$sex); Bm <- model.matrix(~ age + sex, cd); res <- function(v) { okk <- !is.na(v); r <- rep(NA, length(v)); r[okk] <- lm.fit(Bm[okk, , drop = FALSE], v[okk])$residuals; r }
expo <- list(BMI = res(cd$bmi), coverage = res(cd$efc_ant), CAD = cd$cad2, BMI_noD57D10 = ifelse(cd$bmi > 41, NA, res(cd$bmi))); OUT <- list()
tst <- function(g, e) { y <- res(Fr[, g]); x <- expo[[e]]; okk <- !is.na(x); ct <- cor.test(y[okk], x[okk]); pp <- if (e == "CAD") { pr <- replicate(10000, cor(y[okk], sample(x[okk]))); (1 + sum(abs(pr) >= abs(ct$estimate))) / 10001 } else NA
  OUT[[length(OUT) + 1]] <<- data.frame(group = g, exposure = e, r = ct$estimate, lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value, perm_p = pp, n = sum(okk), estimable = val$estimable[val$group == g])
  cat(sprintf("   %-11s vs %-13s r %+.2f (%+.2f to %+.2f), p %.4f%s, n %d%s\n", g, e, ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value, ifelse(is.na(pp), "", sprintf(", permutation p %.4f", pp)), sum(okk), ifelse(val$estimable[val$group == g], "", "  [group not estimable in validation]"))) }
cat("\n##### primary tests (Bonferroni threshold 0.0056)\n"); for (g in c("Adipocyte", "IAC", "ISC")) for (e in c("BMI", "coverage", "CAD")) tst(g, e)
cat("\n##### secondary\n"); for (g in setdiff(G, c("Adipocyte", "IAC", "ISC"))) tst(g, "BMI"); for (g in c("Adipocyte", "IAC", "ISC")) tst(g, "BMI_noD57D10")
mk <- read.csv(file.path(FIG_DIR, "data", "marker_scores_per_donor.csv")); rownames(mk) <- mk$donor
cat(sprintf("\n   agreement with marker scores (script 94): Adipocyte share vs adipocyte score r %+.2f | Stromal + ISC share vs fibroblast score r %+.2f | Macrophage share vs macrophage score r %+.2f\n", cor(Fr[, "Adipocyte"], mk[D, "EAT_Adipocyte"]), cor(Fr[, "Stromal"] + Fr[, "ISC"], mk[D, "EAT_Fibroblast"]), cor(Fr[, "Macrophage"], mk[D, "EAT_Macrophage"])))
sc <- read.csv(file.path(FIG_DIR, "data", "program_scores_per_donor.csv")); rownames(sc) <- sc$donor; ad <- sc[D, "EAT_ADIPOGENESIS"]; fa <- sc[D, "EAT_FATTY_ACID_METABOLISM"]; af <- res(Fr[, "Adipocyte"])
pc <- function(y, x, z) { ry <- resid(lm(y ~ z)); rx <- resid(lm(x ~ z)); r <- cor(ry, rx); df <- length(y) - 3; c(r, 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df)) }
for (nm in c("ADIPOGENESIS", "FATTY_ACID_METABOLISM")) { y <- if (nm == "ADIPOGENESIS") ad else fa; c0 <- cor.test(y, expo$BMI); c1 <- pc(y, expo$BMI, af)
  cat(sprintf("   %s score vs BMI: r %+.2f (p %.3f); adjusted for the Adipocyte share: r %+.2f (p %.3f) | score vs Adipocyte share r %+.2f\n", nm, c0$estimate, c0$p.value, c1[1], c1[2], cor(y, af))) }
write.csv(do.call(rbind, OUT), file.path(O, "P8_composition_tests.csv"), row.names = FALSE); cat("DONE\n"); sink()
