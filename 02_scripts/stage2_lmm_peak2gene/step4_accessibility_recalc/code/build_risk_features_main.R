#!/usr/bin/env Rscript
# =====================================================================
# ④ Saturation-risk prediction model
# Step 1: feature table for the MAIN dataset (70 pairs x 4 conditions).
# Outcome: near-saturated GA fit (residual SD < 0.05) — the mechanistic
# prerequisite of pseudo-significance, directly computable from data.
# Features (all mechanistically motivated, computable a priori):
#   acc_mean / acc_sd / acc_sparsity  (focal peak accessibility profile)
#   ga_sd                             (GeneActivity variance)
#   focal_share                       (fraction of GA-window raw counts
#                                      contributed by the focal peak)
#   n_window_peaks                    (peaks of the universe in the window)
#   n_mc, n_donor
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
diag <- read.csv(file.path(base, "results", "ga_saturation_diagnostics_70pairs.csv"), stringsAsFactors = FALSE)
counts <- mc$pb_atac          # peaks x metacells raw counts
gr <- mc$gene_regions
meta <- mc$meta

# window peaks per gene (gene body + 2 kb both flanks; strand-agnostic)
pk_parts <- do.call(rbind, strsplit(rownames(counts), "-"))
pk_chr <- pk_parts[, 1]; pk_start <- as.numeric(pk_parts[, 2]); pk_end <- as.numeric(pk_parts[, 3])
window_peaks <- lapply(unique(cp$gene), function(g) {
  if (!(g %in% names(gr))) return(NULL)
  rng <- gr[[g]]
  w <- c(start(rng) - 2000, end(rng) + 2000)
  idx <- which(pk_chr == as.character(seqnames(rng))[1] &
                 pk_start <= w[2] & pk_end >= w[1])
  list(gene = g, n_window = length(idx), idx = idx)
})
names(window_peaks) <- sapply(window_peaks, `[[`, "gene")

rows <- vector("list", nrow(diag))
for (i in seq_len(nrow(diag))) {
  d <- diag[i, ]
  g <- d$gene; pk <- d$peak
  cond_m <- meta$condition == d$condition
  c_sub <- counts[, cond_m, drop = FALSE]
  acc <- as.numeric(c_sub[pk, ])
  wp <- window_peaks[[g]]
  win_counts <- if (!is.null(wp) && length(wp$idx) > 0) Matrix::colSums(c_sub[wp$idx, , drop = FALSE]) else rep(1, sum(cond_m))
  focal_share <- mean(acc / pmax(win_counts, 1))
  rows[[i]] <- data.frame(pair_id = d$pair_id, gene = g, condition = d$condition,
                          dataset = "main", saturated = as.integer(d$resid_sd < 0.05),
                          acc_mean = mean(acc), acc_sd = sd(acc),
                          acc_sparsity = mean(acc == 0),
                          ga_sd = d$expr_sd,
                          focal_share = focal_share,
                          n_window_peaks = if (!is.null(wp)) wp$n_window else NA,
                          n_mc = d$n_mc, n_donor = d$n_donor)
}
feat <- do.call(rbind, rows)
write.csv(feat, file.path(base, "results", "risk_features_main.csv"), row.names = FALSE)
cat("main features:", nrow(feat), "rows | saturated:", sum(feat$saturated), "\n")
print(summary(feat$focal_share))
