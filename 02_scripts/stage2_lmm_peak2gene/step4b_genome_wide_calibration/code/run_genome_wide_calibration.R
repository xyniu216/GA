#!/usr/bin/env Rscript
# =============================================================================
# v2 补强：全基因组 GeneActivity 近饱和校准（全普查版，非抽样）
# Genome-wide census of GA near-saturation
#
#  Universe = 全部 peak-gene 对（peaks 重叠 GA 窗口 gene+2kb，与 step0 构建 GA
#  的 findOverlaps 口径一致）。约 12 万对 x 4 条件全算。
#
#  与 collect_ga_saturation_diagnostics.R 口径一致：
#  每对 x 每条件（ND_F/ND_M/T2D_F/T2D_M）在 metacell 上拟合 expr(GA) ~ acc OLS，
#  取残差 SD / R2。CAI 口径同 run_cai_parameter_space.R（metacell 级，窗口 cap 50）。
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges)})

set.seed(42)
proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration")
dir.create(file.path(base, "results"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(base, "logs"), showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(base, "logs", "run_genome_wide_calibration.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  Genome-wide GA saturation calibration (CENSUS)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 2)
atac <- mc$atac_mat; expr <- mc$expr_mat; meta <- mc$meta
gr <- mc$gene_regions
cat("atac:", nrow(atac), "x", ncol(atac), " expr:", nrow(expr), "x", ncol(expr), "\n")
stopifnot(identical(rownames(atac), rownames(meta)))
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")

# ---- peaks GRanges from colnames(atac) (authoritative, same order) ----
pk_name <- colnames(atac)
pk_parts <- do.call(rbind, strsplit(pk_name, "-"))
pk_chr <- pk_parts[, 1]; pk_s <- as.numeric(pk_parts[, 2]); pk_e <- as.numeric(pk_parts[, 3])
peaks_gr <- GRanges(seqnames = pk_chr, ranges = IRanges(start = pk_s, end = pk_e))
names(peaks_gr) <- pk_name

# ---- pair universe ----
cat("[INFO] Building genome-wide pair universe\n")
unl <- unlist(gr)
gene_of <- rep(names(gr), lengths(gr))
hits <- findOverlaps(peaks_gr, unl)
uni_peak <- queryHits(hits)
uni_gene <- gene_of[subjectHits(hits)]
keep <- !duplicated(paste0(uni_gene, "|", uni_peak))
uni_peak <- uni_peak[keep]; uni_gene <- uni_gene[keep]
n_universe <- length(uni_peak)
cat("universe pairs (dedup):", n_universe, "\n")
n_window_per_gene <- lengths(gr)

# ---- per-gene cached objects (CAI window, y vector, TSS) ----
cat("[INFO] Normalizing counts for CAI (log1p CPM per metacell)\n")
counts <- mc$pb_atac
lib <- Matrix::colSums(counts)
norm <- Matrix::t(Matrix::t(counts) / lib * 1e4)
norm@x <- log1p(norm@x)
rm(counts, lib); gc()

ug <- unique(uni_gene)
cat("unique genes:", length(ug), "\n")
gene_cache <- vector("list", length(ug)); names(gene_cache) <- ug
t0 <- Sys.time()
for (i in seq_along(ug)) {
  gn <- ug[i]
  rng <- gr[[gn]]
  # all reduced ranges of the gene (universe used unlist(gr), so peaks may
  # overlap any range, not just the first)
  seqs <- as.character(seqnames(rng))
  wi <- unique(unlist(lapply(seq_along(seqs), function(k)
    which(pk_chr == seqs[k] & pk_s <= end(rng)[k] + 2000 & pk_e >= start(rng)[k] - 2000))))
  if (length(wi) > 50) wi <- sample(wi, 50)
  if (length(wi) < 2) {
    cai <- NA_real_
  } else {
    sub <- as.matrix(norm[wi, , drop = FALSE])
    cc <- suppressWarnings(cor(t(sub), use = "pairwise.complete.obs"))
    cai <- mean(abs(cc[upper.tri(cc)]), na.rm = TRUE)
    if (is.nan(cai) || is.na(cai)) cai <- NA_real_
  }
  tss <- if (as.character(strand(rng))[1] == "+") start(rng) else end(rng)
  gene_cache[[gn]] <- list(y = expr[, gn], cai = cai, tss = tss, nw = as.integer(n_window_per_gene[[gn]]))
  if (i %% 5000 == 0) cat("  gene cache", i, "/", length(ug), " elapsed:",
                          round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
rm(norm); gc()

# ---- per-peak cached x vectors ----
up <- unique(uni_peak)
peak_cache <- vector("list", length(up))
names(peak_cache) <- pk_name[up]
t1 <- Sys.time()
for (i in seq_along(up)) {
  peak_cache[[i]] <- atac[, up[i]]
  if (i %% 20000 == 0) cat("  peak cache", i, "/", length(up), " elapsed:",
                           round(difftime(Sys.time(), t1, units = "mins"), 1), "min\n")
}
rm(atac, expr); gc()

cond_idx <- lapply(conds, function(cd) which(meta$condition == cd))
names(cond_idx) <- conds
n_donor_cond <- sapply(conds, function(cd) length(unique(meta$donor[meta$condition == cd])))

fast_ols <- function(x, y) {
  n <- length(x); mx <- mean(x); my <- mean(y)
  dx <- x - mx; dy <- y - my
  sxx <- sum(dx * dx)
  if (sxx < 1e-12) return(c(slope = NA, r2 = NA, resid_sd = NA))
  sxy <- sum(dx * dy); sst <- sum(dy * dy)
  b <- sxy / sxx
  sse <- max(sst - b * sxy, 0)
  c(slope = b, r2 = if (sst > 0) 1 - sse / sst else NA,
    resid_sd = sqrt(sse / (n - 2)))
}

cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)

cat("[INFO] Main loop over", n_universe, "pairs\n")
t2 <- Sys.time()
res <- vector("list", n_universe)
for (i in seq_len(n_universe)) {
  gn <- uni_gene[i]; pknm <- pk_name[uni_peak[i]]
  gc_g <- gene_cache[[gn]]
  x_all <- peak_cache[[pknm]]
  y_all <- gc_g$y
  pdist <- min(abs((pk_s[uni_peak[i]] + pk_e[uni_peak[i]]) / 2 - gc_g$tss))
  nw <- gc_g$nw
  cand <- paste0(pknm, ":", gn) %in% cp$pair_id
  rr <- lapply(conds, function(cd) {
    ii <- cond_idx[[cd]]
    x <- x_all[ii]; y <- y_all[ii]
    o <- fast_ols(x, y)
    data.frame(pair_id = paste0(pknm, ":", gn), gene = gn, peak = pknm, condition = cd,
               n_mc = length(ii), n_donor = n_donor_cond[[cd]],
               slope = unname(o["slope"]), r2 = unname(o["r2"]), resid_sd = unname(o["resid_sd"]),
               acc_sd = sd(x), ga_sd = sd(y), acc_sparsity = mean(x == 0),
               n_window = nw, focal_share = 1 / nw, CAI = gc_g$cai, tss_dist = pdist,
               candidate = cand)
  })
  res[[i]] <- do.call(rbind, rr)
  if (i %% 20000 == 0) cat("  ", i, "/", n_universe, " elapsed:",
                           round(difftime(Sys.time(), t2, units = "mins"), 1), "min\n")
}
out <- do.call(rbind, res)
write.csv(out, file.path(base, "results", "genome_wide_saturation_census.csv"), row.names = FALSE)

cat("\n=== quick summary ===\n")
cat("rows:", nrow(out), " unique pairs:", length(unique(out$pair_id)), "\n")
cat("saturation rate <0.05:", round(mean(out$resid_sd < 0.05, na.rm = TRUE), 5), "\n")
cat("saturation rate <0.01:", round(mean(out$resid_sd < 0.01, na.rm = TRUE), 5), "\n")
print(aggregate(resid_sd < 0.05 ~ condition, out, mean))
cat("candidate rows:", sum(out$candidate), "\n")
cat("Finished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
