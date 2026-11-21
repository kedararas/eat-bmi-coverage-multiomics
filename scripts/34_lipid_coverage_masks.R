# Step 3e: targeted lipidomics vs epicardial fat coverage, with mask-derived coverage.
# Question: does the lipid part of the coverage-metabolome association (lysophosphatidylcholines and lysophosphatidylethanolamines) hold when the targeted
# lipid species and classes are tested directly?
# Tests, written before the run:
#   T1 EAT lipid species (cleaned as in script 32) vs anterior coverage: count of nominal species against a permutation null (1,000; donor rows of the
#      covariate block permuted together, as in script 32); FDR counts.
#   T2 EAT lipid class means (20 classes) vs anterior coverage; LPC and LPE are the two pre-specified classes (permutation p for each).
#   Variants: per-sample median normalisation; adjusted for BMI; without D01; posterior coverage; recorded (donor-workbook) coverage for comparison; myocardium.
# Model log2(value) ~ age + sex + exposure (limma). Mask-derived coverage from out/donor_metadata_masks.csv.
suppressMessages(library(limma)); set.seed(20261002)
args <- commandArgs(trailingOnly = FALSE); here <- dirname(gsub("~+~", " ", sub("--file=", "", args[grep("--file=", args)]), fixed = TRUE)); source(file.path(here, "config.R")); O <- file.path(OUT_DIR, "targeted")
MK <- read.csv(file.path(OUT_DIR, "donor_metadata_masks.csv"), row.names = 1); REC <- read.csv(file.path(OUT_DIR, "donor_metadata.csv"), row.names = 1)
sink(file.path(O, "34_lipid_coverage_masks.log"), split = TRUE); NPERM <- 1000; res <- list()
lipid_class <- function(n) ifelse(grepl("_AC\\(|carnitine", n, ignore.case = TRUE), "AC", ifelse(grepl("^TAG", n), "TAG", sub("\\(.*$", "", n)))
load_lipid <- function(tissue) { L <- log2(as.matrix(read.csv(file.path(O, sprintf("lipid_%s_data_with_ids.csv", tissue)), row.names = 1, check.names = FALSE))); cl <- lipid_class(rownames(L))
  nonlipid <- rownames(L)[grepl("^IS_|Dimethylarginine|^Cholesterol$", rownames(L))]; ac <- rownames(L)[cl == "AC"]; L[!rownames(L) %in% c(nonlipid, ac[!grepl("_AC\\(", ac)]), ] }
mednorm <- function(L) sweep(L, 2, apply(L, 2, median))
classmeans <- function(L) { cl <- lipid_class(rownames(L)); do.call(rbind, lapply(split(seq_len(nrow(L)), cl), function(i) colMeans(L[i, , drop = FALSE]))) }
run <- function(label, L, md, exposure = "efc_ant", adj_bmi = FALSE, drop = NULL, classes = c("LPC", "LPE")) {
  d <- sub("[AM]$", "", colnames(L)); cd <- data.frame(age = md[d, "age"], sex = factor(md[d, "sex"]), bmi = md[d, "bmi"], x = md[d, exposure]); ok <- complete.cases(cd) & !(d %in% drop)
  L <- L[, ok, drop = FALSE]; cd <- cd[ok, ]; C <- classmeans(L); form <- if (adj_bmi) ~ age + sex + bmi + x else ~ age + sex + x
  f <- function(M, cd) topTable(eBayes(lmFit(M, model.matrix(form, cd))), coef = "x", number = Inf, sort.by = "none")
  tt <- f(L, cd); tc <- f(C, cd); obs <- sum(tt$P.Value < 0.05)
  pm <- replicate(NPERM, { i <- sample(nrow(cd)); cp <- cd[i, ]; c(sum(f(L, cp)$P.Value < 0.05), f(C, cp)[classes, "t"]) })
  pc <- sapply(seq_along(classes), function(k) (1 + sum(abs(pm[1 + k, ]) >= abs(tc[classes[k], "t"]))) / (NPERM + 1))
  cat(sprintf("%-62s n %2d | species nominal %3d of %d (expected %.0f; permutation median %.0f) perm p %.3f | FDR<0.1 %d (min FDR %.3f) | positive t %.2f\n", label, ncol(L), obs, nrow(L), 0.05 * nrow(L), median(pm[1, ]), (1 + sum(pm[1, ] >= obs)) / (NPERM + 1), sum(tt$adj.P.Val < 0.1), min(tt$adj.P.Val), mean(tt$t > 0)))
  o <- tc[order(tc$P.Value), ]; cat(sprintf("   classes: %d of %d at p<0.05, FDR<0.1 %d | %s\n", sum(tc$P.Value < 0.05), nrow(tc), sum(tc$adj.P.Val < 0.1), paste(sprintf("%s t %+.2f p %.3f", rownames(o)[1:5], o$t[1:5], o$P.Value[1:5]), collapse = "; ")))
  cat(sprintf("   pre-specified: %s\n", paste(sprintf("%s t %+.2f, p %.3f, permutation p %.3f, FDR %.3f", classes, tc[classes, "t"], tc[classes, "P.Value"], pc, tc[classes, "adj.P.Val"]), collapse = " | ")))
  res[[length(res) + 1]] <<- data.frame(analysis = label, n = ncol(L), species = nrow(L), nominal = obs, perm_p = (1 + sum(pm[1, ] >= obs)) / (NPERM + 1), fdr10 = sum(tt$adj.P.Val < 0.1),
                                        classes_p05 = sum(tc$P.Value < 0.05), LPC_t = tc["LPC", "t"], LPC_perm_p = pc[1], LPE_t = tc["LPE", "t"], LPE_perm_p = pc[2])
  invisible(list(tt = tt, tc = tc)) }
E <- load_lipid("EAT"); M <- load_lipid("myo")
d <- sub("A$", "", colnames(E)); cat(sprintf("EAT lipidomics: %d species, %d donors; classes: %s\n", nrow(E), ncol(E), paste(names(table(lipid_class(rownames(E)))), table(lipid_class(rownames(E))), sep = " ", collapse = ", ")))
cat(sprintf("anterior coverage (masks) in these donors: n %d; vs BMI r %.2f; vs per-sample median log2 lipid r %.2f\n", sum(!is.na(MK[d, "efc_ant"])), cor(MK[d, "efc_ant"], MK[d, "bmi"], use = "p"), cor(MK[d, "efc_ant"], apply(E, 2, median), use = "p")))
r <- run("EAT, anterior coverage (masks), cleaned [primary]", E, MK)
tt <- r$tt; tt$feature <- rownames(tt); tt$class <- lipid_class(tt$feature); write.csv(tt[order(tt$P.Value), ], file.path(O, "DA_lipid_EAT_anteriorEFC_masks.csv"), row.names = FALSE)
s <- tt[tt$class %in% c("LPC", "LPE"), ]; cat(sprintf("   LPC/LPE species: %d; nominal %d; positive t %d of %d; median t %+.2f\n", nrow(s), sum(s$P.Value < 0.05), sum(s$t > 0), nrow(s), median(s$t)))
run("EAT, anterior coverage (masks), median normalised", mednorm(E), MK)
run("EAT, anterior coverage (masks), adjusted for BMI", E, MK, adj_bmi = TRUE)
run("EAT, anterior coverage (masks), without D01", E, MK, drop = "D01")
run("EAT, posterior coverage (masks)", E, MK, exposure = "efc_post")
run("EAT, anterior coverage (donor-workbook values)", E, REC)
run("EAT, BMI (for comparison)", E, MK, exposure = "bmi")
run("myocardium, anterior coverage (masks), cleaned", M, MK)
write.csv(do.call(rbind, res), file.path(O, "lipid_coverage_masks_summary.csv"), row.names = FALSE); cat("DONE\n"); sink()
