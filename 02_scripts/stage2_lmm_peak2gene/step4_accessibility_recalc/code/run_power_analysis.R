#!/usr/bin/env Rscript
# Power analysis for the accessibility-outcome interaction test.
# Design: donor-level pseudobulk, 2x2 (diabetes x sex);
# fixed n: ND_F=10, ND_M=16, T2D_M=11 (observed); varied n: T2D_F.
# Effect sizes: logCPM-scale interaction betas (observed range from the
# 105-peak screen: top nominal ~4.1-4.5; candidate-gene range ~2.2-3.1).
# Sigma: residual SD observed in the 105-peak screen (recomputed here).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
meta <- mc$meta
peaks105 <- readLines(file.path(base, "results", "peaks_105_four_condition.txt"))
keep <- meta$condition %in% c("ND_F","ND_M","T2D_F","T2D_M")
m <- meta[keep, ]; cells <- rownames(m)
donors <- unique(m$donor); d_index <- match(m$donor, donors)
C <- mc$pb_atac[peaks105, cells, drop = FALSE]
dc <- vapply(seq_along(donors), function(j) Matrix::rowSums(C[, d_index == j, drop = FALSE]), numeric(length(peaks105)))
dimnames(dc) <- list(peaks105, donors)
lib <- colSums(dc)
prior <- 0.5
logcpm <- log2(sweep(dc + prior, 2, (lib + 2 * prior) / 1e6, FUN = "/"))
dm <- unique(m[, c("donor","sex","diabetes_status","dataset","age","bmi")])
rownames(dm) <- dm$donor; dm <- dm[donors, ]
dm$diabetes <- factor(dm$diabetes_status, levels = c("ND","T2D"))
dm$sex <- factor(dm$sex, levels = c("F","M")); dm$dataset <- factor(dm$dataset)
X <- model.matrix(~ diabetes * sex + dataset + age + bmi, data = dm)

sigmas <- apply(logcpm, 1, function(y) summary(lm(y ~ X - 1))$sigma)
cat("screen residual sigma: median", median(sigmas), "IQR", IQR(sigmas), "range", range(sigmas), "\n")
sigma_med <- median(sigmas)

# power for interaction contrast
n_fix <- c(NDF = 10, NDM = 16, T2DM = 11)
n2_grid <- 2:100
effects <- c(2, 3, 4, 4.5)
pow <- do.call(rbind, lapply(effects, function(beta) {
  se <- sigma_med * sqrt(sum(1 / n_fix) + 1 / n2_grid)
  N <- 37 + n2_grid
  tcrit <- qt(0.975, df = N - 6)
  pwr <- pt(-tcrit, df = N - 6, ncp = beta / se) +
         1 - pt(tcrit, df = N - 6, ncp = beta / se)
  data.frame(effect = beta, n_t2df = n2_grid, power = pwr)
}))
write.csv(pow, file.path(base, "results", "power_interaction_n_curve.csv"), row.names = FALSE)

req <- sapply(effects, function(beta) {
  sub <- pow[pow$effect == beta, ]
  min(sub$n_t2df[sub$power >= 0.8])
})
names(req) <- paste0("beta=", effects)
cat("\nrequired T2D_F donors for 80% power (alpha=0.05, sigma=median):\n")
print(req)

# also: current power at n2=4
cur <- sapply(effects, function(beta) pow$power[pow$effect == beta & pow$n_t2df == 4])
names(cur) <- paste0("beta=", effects)
cat("\npower at current T2D_F=4:\n"); print(round(cur, 3))
