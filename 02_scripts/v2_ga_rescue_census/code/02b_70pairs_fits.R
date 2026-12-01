#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 2b: all-70-pair donor-level fits + risk features
# The census universe only contains peaks inside GA windows; 9 of the 70
# candidate peaks are outside their gene's window. The original 13/280 number
# was computed on ALL 70 pairs -> compute donor-level fits for all 70 x 4 here.
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges); library(data.table)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results"); log_dir <- file.path(base, "logs")
con <- file(file.path(log_dir, "02b_70pairs.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")
cat("Step 2b started:", format(Sys.time()), "\n")

idx <- qread(file.path(res_dir, "pair_donor_index.qs"), nthreads = 2)
dm <- idx$dm; conds <- idx$main_conds
cp <- fread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"))

# ---- extra peaks not in census acc (9 intergenic candidate peaks) ----
mk_gr <- function(pks) {
  pp <- do.call(rbind, strsplit(pks, "-"))
  GRanges(seqnames = pp[, 1], ranges = IRanges(start = as.numeric(pp[, 2]), end = as.numeric(pp[, 3])))
}

dc <- qread(file.path(res_dir, "donor_matrices_clean.qs"), nthreads = 4)
df <- qread(file.path(res_dir, "donor_matrices_flawed.qs"), nthreads = 4)

extra <- setdiff(cp$peak, rownames(dc$acc))
acc_raw_c <- dc$acc_raw; acc_lcpm_c <- dc$acc
acc_raw_f <- df$acc_raw; acc_lcpm_f <- df$acc
if (length(extra) > 0) {
  mc <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts.qs"), nthreads = 4)
  cc <- mc$counts[, colnames(dc$ga)]
  hits <- findOverlaps(mk_gr(extra), mc$consensus)
  stopifnot(all(tabulate(queryHits(hits)) == 1))
  raw_e <- as.matrix(cc[subjectHits(hits)[order(queryHits(hits))], ])
  rownames(raw_e) <- extra
  lib_c <- Matrix::colSums(cc)
  acc_raw_c <- rbind(acc_raw_c, raw_e)
  acc_lcpm_c <- rbind(acc_lcpm_c, log2(sweep(raw_e + 0.5, 2, (lib_c + 1) / 1e6, `/`)))
  rm(mc, cc); gc()
  mf <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts_origflawed.qs"), nthreads = 4)
  cf <- mf$counts; colnames(cf) <- mf$donors; cf <- cf[, colnames(dc$ga)]
  raw_ef <- as.matrix(cf[extra, ])
  lib_f <- Matrix::colSums(cf)
  acc_raw_f <- rbind(acc_raw_f, raw_ef)
  acc_lcpm_f <- rbind(acc_lcpm_f, log2(sweep(raw_ef + 0.5, 2, (lib_f + 1) / 1e6, `/`)))
}
stopifnot(all(cp$peak %in% rownames(acc_lcpm_c)), all(cp$peak %in% rownames(acc_lcpm_f)))

fits70 <- function(ga, acc, acc_raw, win_raw, version) {
  gidx <- match(cp$gene, rownames(ga))
  out <- vector("list", length(conds))
  for (ci in seq_along(conds)) {
    ii <- which(dm$condition == conds[ci]); n <- length(ii)
    X <- acc[cp$peak, ii, drop = FALSE]
    Y <- ga[gidx, ii, drop = FALSE]
    mx <- rowMeans(X); my <- rowMeans(Y)
    dx <- X - mx; dy <- Y - my
    sxx <- rowSums(dx * dx); sst <- rowSums(dy * dy); sxy <- rowSums(dx * dy)
    ok <- sxx > 1e-12
    slope <- ifelse(ok, sxy / sxx, NA_real_)
    sse <- ifelse(ok, pmax(sst - slope * sxy, 0), NA_real_)
    ar <- acc_raw[cp$peak, ii, drop = FALSE]
    wr <- win_raw[cp$gene, ii, drop = FALSE]
    out[[ci]] <- data.frame(pair_id = cp$pair_id, gene = cp$gene, peak = cp$peak,
      condition = conds[ci], n_donor = n,
      slope = slope, r2 = ifelse(ok & sst > 0, 1 - sse / sst, NA_real_),
      resid_sd = sqrt(sse / (n - 2)),
      acc_sd = sqrt(sxx / (n - 1)), ga_sd = sqrt(sst / (n - 1)),
      acc_sparsity = rowMeans(ar == 0),
      focal_share_raw = rowMeans(ar / pmax(wr, 1)), version = version)
  }
  do.call(rbind, out)
}

r70 <- rbind(fits70(dc$ga, acc_lcpm_c, acc_raw_c, dc$win_raw, "clean"),
             fits70(df$ga, acc_lcpm_f, acc_raw_f, df$win_raw, "flawed"))
qsave(r70, file.path(res_dir, "rescue_70pairs_fits.qs"), nthreads = 2)
cat("rows:", nrow(r70), "\n")
for (v in c("clean", "flawed")) {
  d <- r70[r70$version == v, ]
  cat(v, "sat05:", sum(d$resid_sd < 0.05, na.rm = TRUE), "/", nrow(d),
      " strict:", sum(d$resid_sd < 0.05 & d$r2 > 0.9, na.rm = TRUE), "\n")
}
cat("Finished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
