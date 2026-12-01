#!/usr/bin/env Rscript
# ① Co-accessibility index (CAI) parameter-space mapping
# CAI per pair = mean |r| among peaks in the gene's GA window (across metacells)
# Scatter vs residual SD / saturation; 2D heatmap CAI x sparsity -> saturation rate;
# logistic critical threshold.
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
diag <- read.csv(file.path(base, "results", "ga_saturation_diagnostics_70pairs.csv"), stringsAsFactors = FALSE)
counts <- mc$pb_atac
gr <- mc$gene_regions
meta <- mc$meta

pk_parts <- do.call(rbind, strsplit(rownames(counts), "-"))
pk_chr <- pk_parts[, 1]; pk_s <- as.numeric(pk_parts[, 2]); pk_e <- as.numeric(pk_parts[, 3])

# normalized accessibility (log1p CPM per metacell over all peaks)
lib <- Matrix::colSums(counts)
norm <- Matrix::t(Matrix::t(counts) / lib * 1e4)
norm@x <- log1p(norm@x)

res <- vector("list", nrow(cp))
for (i in seq_len(nrow(cp))) {
  gn <- cp$gene[i]; pk <- cp$peak[i]
  rng <- gr[[gn]]
  w <- c(start(rng) - 2000, end(rng) + 2000)
  idx <- which(pk_chr == as.character(seqnames(rng))[1] & pk_s <= w[2] & pk_e >= w[1])
  if (length(idx) < 2) next
  sub <- as.matrix(norm[idx, , drop = FALSE])   # peaks x metacells
  # CAI per condition + pooled
  conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
  cai_c <- sapply(conds, function(cd) {
    m <- meta$condition == cd
    cc <- cor(t(sub[, m, drop = FALSE]), use = 'pairwise.complete.obs')
    mean(abs(cc[upper.tri(cc)]), na.rm = TRUE)
  })
  cc_all <- cor(t(sub), use = 'pairwise.complete.obs'); cai_all <- mean(abs(cc_all[upper.tri(cc_all)]), na.rm = TRUE)
  res[[i]] <- data.frame(pair_id = cp$pair_id[i], gene = gn,
                         n_window = length(idx),
                         CAI = cai_all, CAI_min = min(cai_c), CAI_max = max(cai_c),
                         CAI_sd_across_conditions = sd(cai_c))
}
cai <- do.call(rbind, res)
write.csv(cai, file.path(base, "results", "cai_index_per_pair.csv"), row.names = FALSE)

d <- merge(diag, cai, by = c("pair_id", "gene"))
d$saturated <- as.integer(d$resid_sd < 0.05)
write.csv(d, file.path(base, "results", "cai_vs_saturation_fits.csv"), row.names = FALSE)

cat("pairs with CAI:", nrow(cai), "\n")
cat("\ncorrelation CAI vs residual SD:", round(cor(d$CAI, d$resid_sd), 3), "\n")
cat("correlation CAI vs saturated:", round(cor(d$CAI, d$saturated), 3), "\n")
# logistic: P(saturated) ~ CAI + acc_sparsity + CAI:condition imbalance proxy
feat <- read.csv(file.path(base, "results", "risk_features_main.csv"))
dd <- merge(d, feat[, c("pair_id","condition","acc_sparsity")], by = c("pair_id","condition"))
lg <- glm(saturated ~ CAI + acc_sparsity + CAI:acc_sparsity, data = dd, family = binomial)
print(round(summary(lg)$coefficients[, c(1,4)], 4))
# empirical critical: P(sat) by CAI bins
dd$cai_bin <- cut(dd$CAI, breaks = c(-1, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 1))
print(aggregate(saturated ~ cai_bin, dd, function(x) c(n = length(x), rate = mean(x))))
