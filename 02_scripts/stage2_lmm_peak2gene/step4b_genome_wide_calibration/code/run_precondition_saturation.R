#!/usr/bin/env Rscript
# =============================================================================
# v2 防线补强②：预糖尿病（Pre）条件近饱和诊断（70对，选择性报告防线）
# 审稿人点：metacell 数据含 Pre_F/Pre_M，诊断为何只用 4 条件？
# 输出：70对 × 6条件 的残差SD诊断 + Pre 组近饱和率
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
atac <- mc$atac_mat; expr <- mc$expr_mat; meta <- mc$meta
conds <- c("ND_F", "ND_M", "Pre_F", "Pre_M", "T2D_F", "T2D_M")

res <- do.call(rbind, lapply(seq_len(nrow(cp)), function(i) {
  pk <- cp$peak[i]; gn <- cp$gene[i]
  if (!(pk %in% colnames(atac)) || !(gn %in% colnames(expr))) return(NULL)
  d <- data.frame(condition = meta$condition, acc = atac[, pk], expr = expr[, gn])
  do.call(rbind, lapply(conds, function(cd) {
    dc <- d[d$condition == cd, ]
    fit <- lm(expr ~ acc, data = dc)
    data.frame(pair_id = cp$pair_id[i], gene = gn, peak = pk, condition = cd,
               n_mc = nrow(dc),
               resid_sd = summary(fit)$sigma,
               r2 = summary(fit)$r.squared,
               saturated = as.integer(summary(fit)$sigma < 0.05))
  }))
}))
write.csv(res, file.path(base, "results", "precondition_saturation_70pairs.csv"), row.names = FALSE)

cat("=== 70-pair saturation by condition (6 conditions) ===\n")
agg <- aggregate(saturated ~ condition, res, function(x) c(rate = mean(x), n = sum(x)))
print(agg)
cat("\noverall saturated:", sum(res$saturated), "/", nrow(res), "\n")
cat("Pre_F:", sum(res$saturated[res$condition == "Pre_F"]), "/",
    sum(res$condition == "Pre_F"), "  Pre_M:",
    sum(res$saturated[res$condition == "Pre_M"]), "/",
    sum(res$condition == "Pre_M"), "\n")
cat("\nsame pairs, 4-condition diagnostic (original): 13/280\n")
