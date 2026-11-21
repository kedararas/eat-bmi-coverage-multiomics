# Step 8c (written before the run): combined test of the obesity signature of epicardial fat across cohorts.
# Claim under test: adipogenic and fatty-acid programs are lower with adiposity in epicardial fat, consistently across independent cohorts.
# Pre-specification
#   Programs: ADIPOGENESIS and FATTY_ACID_METABOLISM are the two primary tests (Bonferroni threshold 0.025). OXIDATIVE_PHOSPHORYLATION is secondary
#             (not supported within P8 under donor permutation, script 28b) and is reported for completeness.
#   Cohorts, primary analysis: ALL four epicardial fat cohorts with an adiposity contrast, including the one that disagreed, so that no cohort is selected on its result:
#             P8 (39 donors, continuous BMI, ~ age + sex + BMI), GSE263644 (20 patients, continuous BMI, ~ batch + sex + diabetes + BMI),
#             GSE179455 (7 lean vs 7 obese/overweight, ~ sex + group), GSE125856 epicardial fat (5 lean vs 5 obese, ~ group; patients selected on UCP1; sex not deposited).
#   Sensitivity: (a) without GSE125856; (b) the three external cohorts only, i.e. without P8 (out-of-sample confirmation of the P8 result);
#                (b2) the external cohorts without GSE125856;
#                (c) P8 without its two donors above BMI 41 (D57, D10), with all external cohorts; (d) GSE179455 restricted to the NovaSeq samples (7 vs 5).
#   Statistic per cohort: limma-voom moderated t for the adiposity term; set statistic = mean t of the set minus mean t of all genes (as in scripts 28b, 29c, 80, 81).
#             Standardised per cohort against its own donor-permutation null: z = (observed - mean of null) / SD of null. Models and permutation schemes are those of
#             the original scripts (P8: Smith permutation of BMI; GSE263644: BMI shuffled within batch; categorical cohorts: group shuffled, within platform for GSE179455).
#   Combination: Z = sum(sqrt(n_c) * z_c) / sqrt(sum(n_c)), n_c = number of donors. Null of Z: the same combination of independently permuted cohorts (2,000 draws).
#   p-value: one-sided in the pre-specified direction (lower with adiposity), p = (1 + #{Z_null <= Z_obs}) / (N + 1); the two-sided value is printed as well.
suppressMessages({library(edgeR); library(limma); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi); library(parallel)}); RNGkind("L'Ecuyer-CMRG"); set.seed(20261003)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "replication"); IN <- PUBLIC_DIR
sink(file.path(O, "82_combined_cohorts.log"), split = TRUE); NPERM <- 2000; KEY <- c("ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION")
H <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(H$gene_symbol, H$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS)); HS <- HS[KEY]
setstat <- function(t, g) sapply(HS, function(S) mean(t[g %in% S]) - mean(t))
# generic: v = voom object, g = symbol per row (NA allowed), X = design, col = adiposity column, permfun(X) returns a permuted design
cohort <- function(tag, M, X, col, permfun, g = rownames(M)) {
  y <- DGEList(M); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); v <- voom(y, X); g <- g[keep]; ok <- !is.na(g)
  tf <- function(Xp) setstat(eBayes(lmFit(v, Xp))$t[ok, col], g[ok]); obs <- tf(X)
  nul <- do.call(cbind, mclapply(seq_len(NPERM), function(i) tf(permfun(X)), mc.cores = 6, mc.set.seed = TRUE))
  z <- (obs - rowMeans(nul)) / apply(nul, 1, sd); zn <- (nul - rowMeans(nul)) / apply(nul, 1, sd)
  p2 <- sapply(KEY, function(k) (1 + sum(abs(nul[k, ] - median(nul[k, ])) >= abs(obs[k] - median(nul[k, ])))) / (NPERM + 1))
  cat(sprintf("%-46s n %2d | genes %5d | %s\n", tag, ncol(M), sum(ok), paste(sprintf("%s mean-t %+.3f, z %+.2f, two-sided p %.3f", c("adipogenesis", "fatty acid", "OXPHOS"), obs, z, p2), collapse = " | ")))
  list(tag = tag, n = ncol(M), z = z, zn = zn) }
# ---- P8
cnt <- as.matrix(read.csv(gzfile(file.path(OUT_DIR, "rna_counts_folded_60623.csv.gz")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
s0 <- unname(mapIds(org.Hs.eg.db, keys = rownames(cnt), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")); D39 <- setdiff(unique(sub("[AM]$", "", colnames(cnt))), "D55")
p8 <- function(tag, donors) { cd <- md[donors, ]; cd$sex <- factor(cd$sex); base <- model.matrix(~ age + sex, cd); X <- cbind(base, x = cd$bmi); f0 <- lm.fit(base, cd$bmi)
  cohort(tag, cnt[, paste0(donors, "A")], X, "x", function(X) { X[, "x"] <- f0$fitted.values + sample(f0$residuals); X }, g = s0) }
C <- list(P8 = p8("P8, 39 donors", D39), P8r = p8("P8 without D57 and D10 (37 donors)", D39[md[D39, "bmi"] <= 41]))
# ---- GSE263644
T <- read.delim(gzfile(file.path(IN, "GSE263644", "GSE263644_counts.tsv.gz")), check.names = FALSE); M <- round(rowsum(as.matrix(T[, -1]), T$gene_name)); storage.mode(M) <- "integer"
sm <- read.csv(file.path(O, "GSE263644_sample_table.csv"), check.names = FALSE); rownames(sm) <- sm$col; sm <- sm[sm$tissue == "epicardial adipose tissue", ]; sm$diab <- factor(sm[["diabetes diagnosis"]]); sm$sex <- factor(sm$sex); sm$batch <- factor(sm$batch); sm$bmi_c <- sm$bmi - mean(sm$bmi)
C$G263 <- cohort("GSE263644 epicardial fat, BMI", M[, rownames(sm)], model.matrix(~ batch + sex + diab + bmi_c, sm), "bmi_c", function(X) { for (b in levels(sm$batch)) { i <- which(sm$batch == b); X[i, "bmi_c"] <- sample(X[i, "bmi_c"]) }; X })
# ---- GSE179455
T <- read.delim(gzfile(file.path(IN, "GSE179455", "GSE179455_RawCounts.tsv.gz")), check.names = FALSE); M <- rowsum(round(as.matrix(T[, -(1:2)])), ifelse(is.na(T$symbol) | T$symbol == "", T$ensembl, T$symbol)); storage.mode(M) <- "integer"
cd <- data.frame(row.names = colnames(M), status = sub("_.*$", "", colnames(M)), pid = sub("^.*_P?", "", colnames(M))); cpm <- t(t(M) / colSums(M)) * 1e6
cd$sex <- factor(ifelse(colSums(cpm[intersect(c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY"), rownames(M)), , drop = FALSE]) > 5, "M", "F")); cd$batch <- factor(ifelse(cd$pid %in% c("46", "54"), "HiSeq4000", "NovaSeq"))
cat2 <- function(tag, M, cd, form) { cd <- droplevels(cd); cd$grp <- factor(ifelse(cd$status == "Obese", "obese", "lean"), levels = c("lean", "obese")); X <- model.matrix(form, cd); st <- if (length(unique(cd$batch)) > 1) cd$batch else rep("a", nrow(cd))
  cohort(tag, M[, rownames(cd)], X, "grpobese", function(X) { for (b in unique(st)) { i <- which(st == b); X[i, "grpobese"] <- sample(X[i, "grpobese"]) }; X }) }
k <- cd$status %in% c("Lean", "Obese"); C$G179 <- cat2("GSE179455 epicardial fat, obese vs lean", M, cd[k, ], ~ sex + grp); C$G179n <- cat2("GSE179455, NovaSeq samples only", M, cd[k & cd$batch == "NovaSeq", ], ~ sex + grp)
# ---- GSE125856 epicardial fat
X0 <- read.csv(gzfile(file.path(IN, "GSE125856", "GSE125856_EAT_ALL_GEO.csv.gz")), check.names = FALSE); sc <- grep("^E[0-9]+$", colnames(X0), value = TRUE); gn <- as.character(X0[[1]]); ok <- !is.na(gn) & gn != "" & complete.cases(X0[, sc])
M2 <- rowsum(round(as.matrix(X0[ok, sc])), gn[ok]); storage.mode(M2) <- "integer"; c3 <- data.frame(row.names = sc, status = ifelse(sub("^E", "", sc) %in% c("3", "33", "34", "46", "55"), "Obese", "Lean"), batch = "a")
C$G125 <- cat2("GSE125856 epicardial fat, obese vs lean", M2, c3, ~ grp)
# ---- combination
comb <- function(label, ids) { n <- sapply(C[ids], `[[`, "n"); w <- sqrt(n) / sqrt(sum(n)); Z <- Reduce(`+`, Map(function(c, wi) wi * c$z, C[ids], w)); Zn <- Reduce(`+`, Map(function(c, wi) wi * c$zn, C[ids], w))
  p1 <- sapply(KEY, function(k) (1 + sum(Zn[k, ] <= Z[k])) / (NPERM + 1)); p2 <- sapply(KEY, function(k) (1 + sum(abs(Zn[k, ]) >= abs(Z[k]))) / (NPERM + 1))
  cat(sprintf("%-58s cohorts %d, donors %3d | %s\n", label, length(ids), sum(n), paste(sprintf("%s Z %+.2f, one-sided p %.4f (two-sided %.4f)", c("adipogenesis", "fatty acid", "OXPHOS"), Z, p1, p2), collapse = " | ")))
  data.frame(analysis = label, cohorts = length(ids), donors = sum(n), program = KEY, Z = round(Z, 3), p_one_sided = p1, p_two_sided = p2, row.names = NULL) }
cat("\nper-cohort standardised statistics (z): negative = lower with adiposity\n"); for (c in C) cat(sprintf("   %-46s %s\n", c$tag, paste(sprintf("%+.2f", c$z), collapse = "  ")))
cat("\ncombined tests (primary programs: adipogenesis and fatty-acid metabolism, Bonferroni threshold 0.025)\n")
R <- rbind(comb("PRIMARY: all four cohorts", c("P8", "G263", "G179", "G125")), comb("(a) without GSE125856", c("P8", "G263", "G179")), comb("(b) external cohorts only (without P8)", c("G263", "G179", "G125")),
           comb("(b2) external without GSE125856", c("G263", "G179")), comb("(c) P8 without D57 and D10, all external", c("P8r", "G263", "G179", "G125")), comb("(d) all four, GSE179455 NovaSeq only", c("P8", "G263", "G179n", "G125")))
write.csv(R, file.path(O, "combined_cohorts.csv"), row.names = FALSE); cat("DONE\n"); sink()
