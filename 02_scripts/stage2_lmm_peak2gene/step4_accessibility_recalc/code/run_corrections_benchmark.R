#!/usr/bin/env Rscript
# ⑤ Variance-side corrections to the GA slope-contrast pipeline:
#    (a) original (uncorrected)
#    (b) empirical-Bayes shrinkage of per-condition slopes
#    (c) stratified bootstrap interaction p (resample within condition)
# Benchmark: agreement of the derived interaction with
#    (i)  real-RNA pooled acc->RNA slopes (27 donors)
#    (ii) SCENT tier-2 nominal calls + real-RNA nominal calls
# Hypothesis: variance-side corrections cannot remove the condition-varying
# bias encoded in the GA estimand (only proxy replacement can).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(qs))

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
atac <- mc$atac_mat; expr <- mc$expr_mat; meta <- mc$meta
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")

rna <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv"), stringsAsFactors = FALSE)
rna_p <- rna[rna$condition == "pooled" & rna$pvalue != "NA", c("pair_id", "beta", "pvalue")]
scent <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation/results/SCENT_tier2_locus_results.csv"), stringsAsFactors = FALSE)
scent_sig <- scent[!is.na(scent$p) & scent$p < 0.05, "pair_id"]

ols <- function(x, y) {
  xm <- mean(x); ym <- mean(y)
  Sxx <- sum((x - xm)^2)
  b <- sum((x - xm) * (y - ym)) / Sxx
  r <- y - (b * x + (ym - b * xm))
  c(b = b, se = max(sqrt(sum(r^2) / (length(x) - 2) / Sxx), 1e-6))
}

set.seed(42)
N_BOOT <- 500
res <- vector("list", nrow(cp))
for (i in seq_len(nrow(cp))) {
  pk <- cp$peak[i]; gn <- cp$gene[i]; pid <- cp$pair_id[i]
  if (!(pk %in% colnames(atac)) || !(gn %in% colnames(expr))) next
  d <- data.frame(cond = meta$condition, acc = atac[, pk], expr = expr[, gn])
  fits <- sapply(conds, function(cd) {
    dc <- d[d$cond == cd, ]
    ols(dc$acc, dc$expr)
  })
  b <- setNames(fits["b", ], conds); se <- setNames(fits["se", ], conds)
  # (a) original contrast
  ct0 <- (b["T2D_M"] - b["ND_M"]) - (b["T2D_F"] - b["ND_F"])
  se0 <- sqrt(sum(se^2)); p0 <- 2 * pnorm(-abs(ct0 / se0))
  # (b) EB shrinkage of condition slopes
  mu <- weighted.mean(b, 1 / se^2)
  if (any(!is.finite(mu))) mu <- mean(b, na.rm = TRUE)
  tau2 <- max(var(b) - mean(se^2), 1e-6)
  lam <- tau2 / (tau2 + se^2)
  bs <- mu + lam * (b - mu); ses <- lam * se
  ct1 <- (bs["T2D_M"] - bs["ND_M"]) - (bs["T2D_F"] - bs["ND_F"])
  se1 <- sqrt(sum(ses^2)); p1 <- 2 * pnorm(-abs(ct1 / se1))
  # (c) residual bootstrap under H0 (pooled-slope null model,
  #     residuals resampled within condition): a valid test of whether the
  #     GA contrast exceeds its sampling variability under no-interaction.
  pooled <- ols(d$acc, d$expr)
  b0 <- pooled["b"]
  r0 <- resid0 <- numeric(nrow(d))
  a0 <- sapply(conds, function(cd) {
    m <- d$cond == cd
    mean(d$expr[m] - b0 * d$acc[m])
  })
  for (cd in conds) {
    m <- d$cond == cd
    r0[m] <- d$expr[m] - (a0[cd] + b0 * d$acc[m])
  }
  ctB <- replicate(N_BOOT, {
    ystar <- d$expr
    for (cd in conds) {
      m <- which(d$cond == cd)
      ystar[m] <- a0[cd] + b0 * d$acc[m] + r0[sample(m, length(m), replace = TRUE)]
    }
    bb <- sapply(conds, function(cd) {
      m <- d$cond == cd
      unname(ols(d$acc[m], ystar[m])["b"])
    })
    (bb["T2D_M"] - bb["ND_M"]) - (bb["T2D_F"] - bb["ND_F"])
  })
  p2 <- (sum(abs(ctB) >= abs(ct0)) + 1) / (N_BOOT + 1)
  res[[i]] <- data.frame(pair_id = pid, gene = gn,
                         int_orig = ct0, p_orig = p0,
                         int_shrunk = ct1, p_shrunk = p1,
                         p_boot = p2)
}
res <- do.call(rbind, res)
for (v in c("p_orig", "p_shrunk", "p_boot")) res[[paste0("fdr_", v)]] <- p.adjust(res[[v]], "BH")
write.csv(res, file.path(base, "results", "corrections_benchmark.csv"), row.names = FALSE)

m <- merge(res, rna_p, by = "pair_id")
cat("n pairs with real RNA:", nrow(m), "\n")
cat(sprintf("corr(interaction, realRNA pooled beta):\n  original : %.3f\n  shrunk   : %.3f\n", cor(m$int_orig, m$beta), cor(m$int_shrunk, m$beta)))

rna_sig <- m$pair_id[as.numeric(m$pvalue) < 0.05]
for (nm in c("orig", "shrunk", "boot")) {
  hits <- res[[paste0("fdr_p_", nm)]]
  sig <- res$pair_id[hits < 0.05]
  cat(sprintf("%-7s: FDR<0.05 hits=%2d | overlap SCENT nominal=%d | overlap realRNA nominal=%d\n",
      nm, length(sig), length(intersect(sig, scent_sig)), length(intersect(sig, rna_sig))))
}
cat("\n(real-RNA nominal pairs:", length(rna_sig), "| SCENT nominal:", length(scent_sig), ")\n")
