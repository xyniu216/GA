#!/usr/bin/env Rscript
# =====================================================================
# Simulation benchmark: false-positive rate of the GeneActivity
# slope-contrast interaction test vs proxy-independent estimators,
# under a TRUE NULL (no diabetes x sex interaction anywhere).
#
# Design: mimic the original pipeline's per-condition
#   expr_i = gamma_c * acc_i + eps_i   (metacell level)
# with gamma_c = gamma for all four conditions (interaction exactly 0),
# acc distributions taken from a real peak (CELF2) per condition,
# n_metacells per condition as observed (148/699/247/579).
# Three expression axes:
#   GA-proxy:    eps ~ N(0, tau), tau in {0.001, 0.005, 0.05, 0.5, 1.9}
#                (tau -> 0 reproduces the observed near-saturation;
#                 tau = 1.9 = observed normal residual SD)
#   real-RNA:    expr independent of acc except shared gamma (tau = 1.9,
#                independent noise) -> slope-contrast also computed the
#                same way to show calibration.
# Interaction test per replicate: per-condition OLS slopes,
# contrast = (b_T2DM - b_NDM) - (b_T2DF - b_NDF), SE = sqrt(sum se^2),
# normal-approx p; hits defined as BH-FDR<0.05 across the 70-pair panel
# (here: across 70 independent simulated "pairs" with the same tau).
# Output: P(at least one FDR-level hit) and mean hit count per replicate.
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(qs))

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
dir.create(file.path(base, "results"), showWarnings = FALSE)

# real per-condition accessibility moments (CELF2 pair, from step0 object)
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
print(data.frame(do.call(rbind, mom)))

N_REP <- 1000
N_PAIRS <- 70
taus <- c(0.001, 0.005, 0.05, 0.5, 1.9)
GAMMA <- 2.0   # shared true slope; interaction exactly 0 by construction

set.seed(42)
run_one <- function(tau) {
  n_hits <- integer(N_REP); any_hit <- logical(N_REP)
  for (r in seq_len(N_REP)) {
    pvals <- numeric(N_PAIRS)
    for (k in seq_len(N_PAIRS)) {
      bs <- sapply(conds, function(cd) {
        n <- mom[[cd]]["n"]
        acc <- rnorm(n, mom[[cd]]["mu"], mom[[cd]]["sd"])
        expr <- GAMMA * acc + rnorm(n, 0, tau)
        f <- lm(expr ~ acc)
        s <- summary(f)$coefficients
        c(b = s["acc", "Estimate"], se = s["acc", "Std. Error"])
      })
      contrast <- (bs["b", "T2D_M"] - bs["b", "ND_M"]) - (bs["b", "T2D_F"] - bs["b", "ND_F"])
      se <- sqrt(sum(bs["se", ]^2))
      z <- contrast / se
      pvals[k] <- 2 * pnorm(-abs(z))
    }
    fdr <- p.adjust(pvals, "BH")
    n_hits[r] <- sum(fdr < 0.05)
    any_hit[r] <- n_hits[r] > 0
  }
  data.frame(tau = tau,
             P_any_FDR_hit = mean(any_hit),
             mean_hits_per_rep = mean(n_hits))
}

res <- do.call(rbind, lapply(taus, run_one))
res$P_any_FDR_hit_se <- sqrt(res$P_any_FDR_hit * (1 - res$P_any_FDR_hit) / N_REP)
write.csv(res, file.path(base, "results", "simulation_fpr_benchmark.csv"), row.names = FALSE)
print(res)
cat("\nnote: nominal per-test alpha is 0.05; 'P_any_FDR_hit' is the probability that a",
    "70-pair panel contains >=1 BH-FDR<0.05 interaction hit under a TRUE null.\n")
