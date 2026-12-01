#!/usr/bin/env Rscript
# =====================================================================
# Step 4b: full accessibility screen on the 105 four-condition-accessible
# peaks (accessibility >=1% in all four conditions at metacell level),
# donor-level pseudobulk: logCPM ~ diabetes * sex + dataset + age + bmi
# Tests whether ANY peak shows FDR-level disease/sex/interaction effects
# when accessibility itself is the measured outcome.
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
con <- file(file.path(base, "logs", "screen105.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")
cat("Screen-105 started:", format(Sys.time()), "\n")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
counts <- mc$pb_atac; meta <- mc$meta
keep <- meta$condition %in% c("ND_F", "ND_M", "T2D_F", "T2D_M")
m <- meta[keep, ]; cells <- rownames(m)
C <- counts[, cells, drop = FALSE]

# accessibility >=1% in each of the four conditions
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
acc <- C > 0
frac <- vapply(conds, function(cd) {
  Matrix::rowMeans(acc[, m$condition == cd, drop = FALSE])
}, numeric(nrow(C)))
ok <- rownames(C)[apply(frac, 1, min) >= 0.01]
cat("peaks with >=1% accessibility in all 4 conditions:", length(ok), "\n")
writeLines(ok, file.path(base, "results", "peaks_105_four_condition.txt"))

# donor pseudobulk logCPM
donors <- unique(m$donor)
d_index <- match(m$donor, donors)
Csub <- C[ok, , drop = FALSE]
donor_counts <- vapply(seq_along(donors), function(j) Matrix::rowSums(Csub[, d_index == j, drop = FALSE]), numeric(length(ok)))
dimnames(donor_counts) <- list(ok, donors)
lib <- colSums(donor_counts)
cat("donor library sizes over 105-peak universe: min", min(lib), "median", median(lib), "max", max(lib), "\n")
prior <- 0.5
logcpm <- log2(sweep(donor_counts + prior, 2, (lib + 2 * prior) / 1e6, FUN = "/"))

dm <- unique(m[, c("donor", "sex", "diabetes_status", "dataset", "age", "bmi")])
rownames(dm) <- dm$donor; dm <- dm[donors, ]
dm$diabetes <- factor(dm$diabetes_status, levels = c("ND", "T2D"))
dm$sex <- factor(dm$sex, levels = c("F", "M")); dm$dataset <- factor(dm$dataset)

X <- model.matrix(~ diabetes * sex + dataset + age + bmi, data = dm)
fit_one <- function(y) {
  fit <- lm.fit(X, y)
  s <- summary(lm(y ~ X - 1))$coefficients
  i_d <- match("XdiabetesT2D", rownames(s)); i_s <- match("XsexM", rownames(s)); i_i <- match("XdiabetesT2D:sexM", rownames(s))
  c(s[i_d, "Estimate"], s[i_d, "Pr(>|t|)"], s[i_s, "Estimate"], s[i_s, "Pr(>|t|)"],
    s[i_i, "Estimate"], s[i_i, "Pr(>|t|)"])
}
res <- t(vapply(seq_len(nrow(logcpm)), function(k) fit_one(as.numeric(logcpm[k, ])), numeric(6)))
res <- as.data.frame(res); colnames(res) <- c("disease_beta","disease_p","sex_beta","sex_p","interact_beta","interact_p")
res$peak <- rownames(logcpm)
res$disease_fdr <- p.adjust(res$disease_p, "BH"); res$sex_fdr <- p.adjust(res$sex_p, "BH"); res$interact_fdr <- p.adjust(res$interact_p, "BH")
res <- res[order(res$interact_p), ]
write.csv(res, file.path(base, "results", "screen105_donor_pseudobulk_results.csv"), row.names = FALSE)

cat("\ninteraction FDR<0.05:", sum(res$interact_fdr < 0.05), "| min p:", min(res$interact_p), "\n")
cat("disease FDR<0.05:", sum(res$disease_fdr < 0.05), "| min p:", min(res$disease_p), "\n")
cat("sex FDR<0.05:", sum(res$sex_fdr < 0.05), "| min p:", min(res$sex_p), "\n")
cat("\ntop-10 interaction:\n")
print(head(res[, c("peak","interact_beta","interact_p","interact_fdr")], 10))
cat("\ntop-10 disease:\n")
print(head(res[order(res$disease_p), c("peak","disease_beta","disease_p","disease_fdr")], 10))
cat("\nDONE:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
