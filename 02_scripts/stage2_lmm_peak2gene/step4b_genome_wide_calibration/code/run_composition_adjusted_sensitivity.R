#!/usr/bin/env Rscript
# =============================================================================
# v2 防线补强①（修订）：组成校正敏感性分析
# 组成来源：beta_atac_integrated 细胞级 seurat_clusters → 供者×亚群比例
# （β细胞状态组成，即本分析对象内部的组成混杂代理）
# 设计：70 对在 27 配对供者上：
#   M0: rna ~ acc
#   M1: rna ~ acc + 组成PC1-3（供者×亚群比例的PCA）
#   M2: rna ~ acc + 全部组成主成分（解释95%方差）
# 输出：校正前后 slope/p/显著性对照；49 个耦合对的存活率。
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration")
dir.create(file.path(base, "results"), showWarnings = FALSE, recursive = TRUE)

cat("[INFO] loading cell-level beta object for composition\n")
obj <- qread(file.path(proj,
  "02_scripts/stage1_data_prep/step5_gse169453_integration/results/beta_atac_integrated.qs"),
  nthreads = 2)
md <- obj@meta.data
md <- md[!is.na(md$donor), ]
ct <- table(md$donor, md$seurat_clusters)
prop <- sweep(ct, 1, rowSums(ct), "/")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
meta <- mc$meta
cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)

rna_donor <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/donor_realrna_expr_27donor.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
donors_mc <- unique(meta$donor[meta$condition %in% c("ND_F","ND_M","T2D_F","T2D_M")])
acc_donor <- sapply(donors_mc, function(dd) {
  m <- meta$donor == dd
  colMeans(mc$atac_mat[m, , drop = FALSE])
})
colnames(acc_donor) <- donors_mc
rna_mat <- as.matrix(rna_donor[, -1]); rownames(rna_mat) <- rna_donor[[1]]

common <- Reduce(intersect, list(colnames(acc_donor), rownames(rna_mat), rownames(prop)))
cat("donors with RNA + ATAC + composition:", length(common), "\n")
cat("clusters:", ncol(prop), "\n")

P <- prop[common, , drop = FALSE]
# 去掉近零方差亚群，PCA 到 95% 方差
P <- P[, apply(P, 2, sd) > 1e-6, drop = FALSE]
pca <- prcomp(P, scale. = TRUE)
ev <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
npc95 <- max(3, min(which(ev >= 0.95)))
npc3 <- min(3, ncol(pca$x))
cat("composition PCs to 95%:", npc95, " (total", ncol(pca$x), ")\n")

PCs <- pca$x[common, , drop = FALSE]

res <- do.call(rbind, lapply(seq_len(nrow(cp)), function(i) {
  gn <- cp$gene[i]; pk <- cp$peak[i]
  if (!(gn %in% colnames(rna_mat)) || !(pk %in% rownames(acc_donor))) return(NULL)
  x <- acc_donor[pk, common]; y <- rna_mat[common, gn]
  ok <- complete.cases(x, y)
  x <- x[ok]; y <- y[ok]
  z1 <- PCs[names(x), 1:npc3, drop = FALSE]
  z2 <- PCs[names(x), 1:npc95, drop = FALSE]
  if (length(x) < 15 || sd(x) < 1e-8 || sd(y) < 1e-8) return(NULL)
  f0 <- summary(lm(y ~ x))$coefficients
  f1 <- summary(lm(y ~ x + z1))$coefficients
  f2 <- summary(lm(y ~ x + z2))$coefficients
  data.frame(pair_id = cp$pair_id[i], gene = gn, peak = pk, n = length(x),
             slope_m0 = f0["x", "Estimate"], p_m0 = f0["x", "Pr(>|t|)"],
             slope_m1 = f1["x", "Estimate"], p_m1 = f1["x", "Pr(>|t|)"],
             slope_m2 = f2["x", "Estimate"], p_m2 = f2["x", "Pr(>|t|)"],
             sig_m0 = f0["x", "Pr(>|t|)"] < 0.05,
             sig_m1 = f1["x", "Pr(>|t|)"] < 0.05,
             sig_m2 = f2["x", "Pr(>|t|)"] < 0.05,
             direction_stable = sign(f0["x", "Estimate"]) == sign(f1["x", "Estimate"]))
}))
write.csv(res, file.path(base, "results", "composition_adjusted_coupling.csv"), row.names = FALSE)

cat("\n=== summary ===\n")
cat("pairs analyzed:", nrow(res), "\n")
cat("significant M0 (uncorrected):", sum(res$sig_m0), "\n")
cat("significant M1 (+3 composition PCs):", sum(res$sig_m1), "\n")
cat("significant M2 (+", npc95, "PCs): ", sum(res$sig_m2), "\n", sep = "")
cat("of M0-significant, still significant in M1:", sum(res$sig_m0 & res$sig_m1),
    "/", sum(res$sig_m0), "\n")
cat("of M0-significant, still significant in M2:", sum(res$sig_m0 & res$sig_m2),
    "/", sum(res$sig_m0), "\n")
cat("direction stable M0->M1:", sum(res$direction_stable), "/", nrow(res), "\n")
cat("median relative slope change M0->M2:",
    round(median(abs(res$slope_m2 - res$slope_m0) / pmax(abs(res$slope_m0), 1e-6)), 3), "x\n")

tier <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/tiered_validity_report.csv"),
  stringsAsFactors = FALSE)
res$coupled <- res$pair_id %in% tier$pair_id[tier$coupled == TRUE]
cat("\ncoupled (real-RNA 49) subset:\n")
cat("  coupled & M0-sig:", sum(res$coupled & res$sig_m0),
    "| still sig M1:", sum(res$coupled & res$sig_m0 & res$sig_m1),
    "| still sig M2:", sum(res$coupled & res$sig_m0 & res$sig_m2), "\n")
write.csv(res, file.path(base, "results", "composition_adjusted_coupling.csv"), row.names = FALSE)
