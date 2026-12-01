#!/usr/bin/env Rscript
# Diagnostic dataset: per-condition GeneActivity ~ accessibility OLS fits
# for all 70 candidate pairs (41 donors, 4 conditions).
# Output: per pair x condition residual SD, slope, SE, t, n_metacells, n_donors
# Purpose: quantify the near-saturation of the GA proxy (residual SD ~ 0)
# that drives astronomically small p-values in slope-contrast interaction tests.
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(qs))

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
atac <- mc$atac_mat; expr <- mc$expr_mat; meta <- mc$meta

res <- do.call(rbind, lapply(seq_len(nrow(cp)), function(i) {
  pk <- cp$peak[i]; gn <- cp$gene[i]
  if (!(pk %in% colnames(atac)) || !(gn %in% colnames(expr))) return(NULL)
  d <- data.frame(donor = meta$donor, condition = meta$condition,
                  acc = atac[, pk], expr = expr[, gn])
  do.call(rbind, lapply(c("ND_F","ND_M","T2D_F","T2D_M"), function(cond) {
    dc <- d[d$condition == cond, ]
    fit <- lm(expr ~ acc, data = dc)
    s <- summary(fit)$coefficients
    data.frame(pair_id = paste0(pk, ":", gn), gene = gn, peak = pk, condition = cond,
               n_mc = nrow(dc), n_donor = length(unique(dc$donor)),
               slope = s["acc", "Estimate"], slope_se = s["acc", "Std. Error"],
               t = s["acc", "t value"], resid_sd = summary(fit)$sigma,
               acc_sd = sd(dc$acc), expr_sd = sd(dc$expr))
  }))
}))
write.csv(res, file.path(base, "results", "ga_saturation_diagnostics_70pairs.csv"), row.names = FALSE)

cat("rows:", nrow(res), "\n")
cat("conditions with resid_sd < 0.05:", sum(res$resid_sd < 0.05), "/", nrow(res), "\n")
cat("conditions with resid_sd < 0.01:", sum(res$resid_sd < 0.01), "/", nrow(res), "\n")
print(aggregate(resid_sd ~ condition, res, median))
cat("\nby gene, min resid_sd across conditions (top 15 worst):\n")
g <- aggregate(resid_sd ~ gene, res, min)
print(head(g[order(g$resid_sd), ], 15))
