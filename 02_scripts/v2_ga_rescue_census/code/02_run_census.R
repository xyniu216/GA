#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 2: donor-level census (vectorized) + donor-level CAI
#
# SAME 120,363 peak-gene pairs x 4 conditions (ND_F/ND_M/T2D_F/T2D_M, 41 donors)
# as step4b genome_wide_saturation_census.csv. Per pair x condition OLS
# GA_donor ~ accessibility_donor (n = 10/16/4/11), residual SD / R2 / slope.
# NA convention identical to old census: condition-level zero accessibility
# variance (sxx < 1e-12) -> NA fit.
#
# Vectorization: all 120,363 fits per condition are computed as matrix
# projections (rowSums of dx*dy products), no per-pair loop.
#
# CAI: donor-level analog of run_cai_parameter_space.R — mean |r| among peaks
# in the gene GA window (first reduced range +/- 2kb containment, cap 50 peaks,
# seed 42), on log1p(lib-normalized *1e4) donor counts across the 41 donors.
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges); library(parallel)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results"); log_dir <- file.path(base, "logs")

con <- file(file.path(log_dir, "02_run_census.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")
cat("================================================\n")
cat("  Step 2: donor-level census + CAI\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n")

idx <- qread(file.path(res_dir, "pair_donor_index.qs"), nthreads = 2)
pairs <- idx$pairs; dm <- idx$dm; tss <- idx$tss; conds <- idx$main_conds
P <- nrow(pairs)

# old census carried annotations (n_window = lengths(gr), focal_share = 1/n_window, tss_dist)
old <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration/results/genome_wide_saturation_census.csv"),
  stringsAsFactors = FALSE)
ann <- unique(old[, c("pair_id", "n_window", "focal_share", "tss_dist")])
stopifnot(nrow(ann) == P)

# ---- vectorized per-condition OLS census ----
census_vec <- function(acc, ga, acc_raw, win_raw, version) {
  gidx <- match(pairs$gene, rownames(ga))
  out <- vector("list", length(conds))
  for (ci in seq_along(conds)) {
    ii <- which(dm$condition == conds[ci]); n <- length(ii)
    X <- acc[, ii, drop = FALSE]            # P x n (peaks)
    Y <- ga[gidx, ii, drop = FALSE]         # P x n (gene of each pair)
    mx <- rowMeans(X); my <- rowMeans(Y)
    dx <- X - mx; dy <- Y - my
    sxx <- rowSums(dx * dx); sst <- rowSums(dy * dy); sxy <- rowSums(dx * dy)
    ok <- sxx > 1e-12
    slope <- ifelse(ok, sxy / sxx, NA_real_)
    sse <- ifelse(ok, pmax(sst - slope * sxy, 0), NA_real_)
    r2 <- ifelse(ok & sst > 0, 1 - sse / sst, NA_real_)
    rsd <- sqrt(sse / (n - 2))
    ar <- acc_raw[, ii, drop = FALSE]; wr <- win_raw[pairs$gene, ii, drop = FALSE]
    out[[ci]] <- data.frame(
      pair_id = pairs$pair_id, gene = pairs$gene, peak = pairs$peak,
      condition = conds[ci], n_donor = n,
      slope = slope, r2 = r2, resid_sd = rsd,
      acc_sd = sqrt(sxx / (n - 1)), ga_sd = sqrt(sst / (n - 1)),
      acc_sparsity = rowMeans(ar == 0),
      focal_share_raw = rowMeans(ar / pmax(wr, 1)),
      version = version)
    cat("  ", version, conds[ci], "done; NA fits:", sum(!ok), "/", P, "\n")
  }
  do.call(rbind, out)
}

# ---- donor-level CAI per gene ----
cai_vec <- function(norm_counts, peaks_gr, version) {
  pk_chr <- as.character(seqnames(peaks_gr))
  pk_s <- start(peaks_gr); pk_e <- end(peaks_gr)
  # first reduced range per census gene, expanded +/- 2kb (run_cai_parameter_space convention)
  pg <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/peaks_gr_gene_regions.qs"), nthreads = 2)
  gr <- pg$gene_regions
  rng <- gr[names(tss)]
  f_chr <- vapply(rng, function(r) as.character(seqnames(r))[1], character(1))
  f_s <- vapply(rng, function(r) start(r)[1], integer(1)) - 2000L
  f_e <- vapply(rng, function(r) end(r)[1], integer(1)) + 2000L
  set.seed(42)
  res <- mclapply(seq_along(rng), function(i) {
    w <- which(pk_chr == f_chr[i] & pk_s <= f_e[i] & pk_e >= f_s[i])
    nw <- length(w)
    if (nw > 50) w <- sample(w, 50)
    cai <- NA_real_
    if (length(w) >= 2) {
      sub <- as.matrix(norm_counts[w, , drop = FALSE])
      cc <- suppressWarnings(cor(t(sub), use = "pairwise.complete.obs"))
      cai <- mean(abs(cc[upper.tri(cc)]), na.rm = TRUE)
      if (is.nan(cai) || is.na(cai)) cai <- NA_real_
    }
    c(CAI = cai, n_window_peaks = nw)
  }, mc.cores = 6)
  mat <- do.call(rbind, res)
  data.frame(gene = names(rng), CAI = mat[, "CAI"], n_window_peaks = mat[, "n_window_peaks"],
             version = version)
}

# =========================================================================
# CLEAN
# =========================================================================
cat("[INFO] CLEAN census\n")
dc <- qread(file.path(res_dir, "donor_matrices_clean.qs"), nthreads = 4)
ce <- census_vec(dc$acc, dc$ga, dc$acc_raw, dc$win_raw, "clean")
cai_c <- cai_vec(dc$norm_counts, dc$peaks_gr, "clean")
ce <- merge(ce, cai_c[, c("gene", "CAI")], by = "gene", all.x = TRUE)
ce <- merge(ce, ann, by = "pair_id", all.x = TRUE)
ce <- ce[, c("pair_id", "gene", "peak", "condition", "n_donor", "slope", "r2",
             "resid_sd", "acc_sd", "ga_sd", "acc_sparsity", "focal_share_raw",
             "n_window", "focal_share", "CAI", "tss_dist", "version")]
qsave(ce, file.path(res_dir, "rescue_census_full_clean.qs"), nthreads = 4)
cat("clean census rows:", nrow(ce), " nnz resid_sd:", sum(!is.na(ce$resid_sd)), "\n")
rm(dc); gc()

# =========================================================================
# FLAWED
# =========================================================================
cat("\n[INFO] FLAWED census\n")
df <- qread(file.path(res_dir, "donor_matrices_flawed.qs"), nthreads = 4)
fl_peaks_gr <- local({
  pp <- do.call(rbind, strsplit(rownames(df$norm_counts), "-"))
  GRanges(seqnames = pp[, 1], ranges = IRanges(start = as.numeric(pp[, 2]), end = as.numeric(pp[, 3])))
})
fe <- census_vec(df$acc, df$ga, df$acc_raw, df$win_raw, "flawed")
cai_f <- cai_vec(df$norm_counts, fl_peaks_gr, "flawed")
fe <- merge(fe, cai_f[, c("gene", "CAI")], by = "gene", all.x = TRUE)
fe <- merge(fe, ann, by = "pair_id", all.x = TRUE)
fe <- fe[, names(ce)]
qsave(fe, file.path(res_dir, "rescue_census_full_flawed.qs"), nthreads = 4)
cat("flawed census rows:", nrow(fe), " nnz resid_sd:", sum(!is.na(fe$resid_sd)), "\n")
qsave(rbind(cai_c, cai_f), file.path(res_dir, "cai_donor_level.qs"), nthreads = 2)

cat("\nFinished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
