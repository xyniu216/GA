#!/usr/bin/env Rscript
# =====================================================================
# Simulation benchmark v2: false-positive rate of the GeneActivity
# slope-contrast interaction test vs a measured-expression axis,
# under a TRUE NULL of no interaction in real expression.
#
# Mechanism being tested (the one diagnosed in 3.2):
#   GeneActivity = w1*a1 + w2*a2, where a1 is the focal peak and a2 is
#   another peak whose co-accessibility with a1 has CONDITION-SPECIFIC
#   slope rho_c (real: peak co-accessibility structure varies across
#   conditions/datasets). Within a condition, a2 = rho_c*a1 + N(0, eps);
#   eps -> 0 reproduces the observed near-saturation (GA exactly affine
#   in a1). The GA slope in condition c is then (w1 + w2*rho_c) and its
#   SE collapses with eps, so the four-condition slope contrast is
#   "significant" even though TRUE expression has no interaction anywhere.
#
#   True expression: E = gamma*a1 + N(0, sigma_e)  (interaction exactly 0)
#   GA proxy:        GA = a1 + a2
#
# Per replicate: 70 independent "pairs" share the DGP; per-condition OLS
# of the chosen axis on a1; interaction contrast with SE = sqrt(sum se^2),
# normal-approx p; hits = BH-FDR<0.05 across the 70 pairs.
# Closed-form OLS (vectorized) - no lm() calls.
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(qs))

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
pk <- cp$peak[cp$gene == "CELF2"][1]
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
mom <- lapply(conds, function(cd) {
  v <- mc$atac_mat[mc$meta$condition == cd, pk]
  c(n = length(v), mu = mean(v), sd = sd(v))
})
names(mom) <- conds

N_REP <- 1000
N_PAIRS <- 70
GAMMA <- 2.0
SIGMA_E <- 1.9          # real-expression noise (observed normal level)
RHO <- c(ND_F = 0.30, ND_M = 0.55, T2D_F = 0.42, T2D_M = 0.70)  # condition-varying co-accessibility
EPS <- c(0.001, 0.05, 0.5)   # GA purity: residual noise of a2 around rho_c*a1

ols <- function(x, y) {
  xm <- mean(x); ym <- mean(y)
  Sxx <- sum((x - xm)^2)
  b <- sum((x - xm) * (y - ym)) / Sxx
  r <- y - (b * x + (ym - b * xm))
  se <- sqrt(sum(r^2) / (length(x) - 2) / Sxx)
  c(b = b, se = se)
}

run_axis <- function(axis, eps) {
  n_hits <- integer(N_REP); any_hit <- logical(N_REP)
  for (r in seq_len(N_REP)) {
    pvals <- numeric(N_PAIRS)
    for (k in seq_len(N_PAIRS)) {
      bs <- sapply(conds, function(cd) {
        n <- mom[[cd]]["n"]
        a1 <- rnorm(n, mom[[cd]]["mu"], mom[[cd]]["sd"])
        if (axis == "GA") {
          a2 <- RHO[cd] * a1 + rnorm(n, 0, eps)
          y <- a1 + a2
        } else {
          y <- GAMMA * a1 + rnorm(n, 0, SIGMA_E)
        }
        ols(a1, y)
      })
      contrast <- (bs["b", "T2D_M"] - bs["b", "ND_M"]) - (bs["b", "T2D_F"] - bs["b", "ND_F"])
      se <- sqrt(sum(bs["se", ]^2))
      pvals[k] <- 2 * pnorm(-abs(contrast / se))
    }
    fdr <- p.adjust(pvals, "BH")
    n_hits[r] <- sum(fdr < 0.05)
    any_hit[r] <- n_hits[r] > 0
  }
  data.frame(axis = axis, eps = eps,
             P_any_FDR_hit = mean(any_hit),
             mean_hits_per_rep = mean(n_hits),
             P_any_FDR_hit_se = sqrt(mean(any_hit) * (1 - mean(any_hit)) / N_REP))
}

res <- do.call(rbind, c(
  lapply(EPS, function(e) run_axis("GA", e)),
  list(run_axis("realRNA", NA))
))
write.csv(res, file.path(base, "results", "simulation_fpr_benchmark_v2.csv"), row.names = FALSE)
print(res)
cat("\nInterpretation: 'realRNA' is the calibrated reference (~5%). GA rows show the",
    "false-positive rate of the slope-contrast interaction test on the proxy axis",
    "under a true null of no expression interaction, as a function of GA purity (eps).\n")
