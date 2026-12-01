#!/usr/bin/env Rscript
# =============================================================================
# 全基因组校准：分析 + 图（v2 补强最薄一环的论文级输出）
#  1. 全基因组近饱和率（resid_sd<0.05 / <0.01，含二项CI），按条件
#  2. 严格自相关证据：resid_sd<0.05 且 R2>0.9 的比例
#  3. 70 对候选集在基因组分布中的分位数（证明非挑选）
#  4. 风险模型（70对训练）在全基因组背景的外验 AUC + 阈值表现
#  5. 典型规模筛选的假阳性负担估计
# 图：fig11A 残差SD分布+候选集叠加；fig11B 近饱和率×focal_share/CAI 危险图
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(ggplot2)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration")
res_dir <- file.path(base, "results"); fig_dir <- file.path(base, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

MACARON <- list(purple = "#AF7AA1", pink = "#E7A5C9", blue = "#76B7B2",
                yellow = "#EDC948", orange = "#F28E2B", grey = "#B8B8B8")

gw <- read.csv(file.path(res_dir, "genome_wide_saturation_census.csv"), stringsAsFactors = FALSE)
gw <- gw[!gw$candidate, ]  # 候选集另行定位，不计入基因组背景率
cand <- read.csv(file.path(res_dir, "genome_wide_saturation_census.csv"), stringsAsFactors = FALSE)
cand <- cand[cand$candidate, ]
diag70 <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/ga_saturation_diagnostics_70pairs.csv"),
  stringsAsFactors = FALSE)

alog <- file(file.path(base, "logs", "analyze_genome_wide_calibration.log"), open = "wt")
sink(alog, type = "output"); sink(alog, type = "message")

ci_binom <- function(k, n) {
  p <- k / n
  se <- sqrt(p * (1 - p) / n)
  c(p = p, lo = max(0, p - 1.96 * se), hi = min(1, p + 1.96 * se))
}

cat("=== (1) genome-wide saturation rates ===\n")
cat("rows with non-testable fits (zero accessibility variance in condition):",
    sum(is.na(gw$resid_sd)), "/", nrow(gw), "\n")
for (thr in c(0.05, 0.01)) {
  ok <- !is.na(gw$resid_sd)
  k <- sum(gw$resid_sd[ok] < thr); n2 <- sum(ok)
  cc <- ci_binom(k, n2)
  cat(sprintf("resid_sd<%.2f: %d/%d testable = %.4f (95%%CI %.4f-%.4f)\n", thr, k, n2, cc[1], cc[2], cc[3]))
}
ok <- !is.na(gw$resid_sd)
gw$strict_sat <- as.integer(ok & gw$resid_sd < 0.05 & gw$r2 > 0.9)
k <- sum(gw$strict_sat); cc <- ci_binom(k, sum(ok))
cat(sprintf("strict (resid_sd<0.05 & R2>0.9): %d/%d = %.4f (95%%CI %.4f-%.4f)\n", k, sum(ok), cc[1], cc[2], cc[3]))
print(aggregate(cbind(sat05 = resid_sd < 0.05, strict = strict_sat) ~ condition, gw,
                function(x) round(mean(x, na.rm = TRUE), 4)))

cat("\n=== (2) candidate-set percentile in genome-wide distribution ===\n")
# 用独立重算的 70 对诊断（原口径），与基因组同条件分布比
pct <- sapply(seq_len(nrow(diag70)), function(i) {
  r <- diag70[i, ]
  ref <- gw$resid_sd[gw$condition == r$condition]
  mean(ref <= r$resid_sd, na.rm = TRUE)
})
diag70$genome_percentile <- pct
cat("70-pair conditions resid_sd percentile: median", round(median(pct), 3),
    " IQR", round(quantile(pct, .25), 3), "-", round(quantile(pct, .75), 3), "\n")
cat("candidate saturated (resid_sd<0.05):", sum(diag70$resid_sd < 0.05), "/ 280\n")
cat("genome-wide equivalent rate:", round(mean(gw$resid_sd < 0.05, na.rm = TRUE), 5), "\n")
write.csv(diag70, file.path(res_dir, "candidate_percentile_genomewide.csv"), row.names = FALSE)

cat("\n=== (3) risk model external validation on genome-wide background ===\n")
feat <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/risk_features_main.csv"),
  stringsAsFactors = FALSE)
# feat 已含 saturated 标签（0/1，原模型口径）
# 与原模型一致：logistic(3feat) on condition rows
lg <- glm(saturated ~ acc_sparsity + ga_sd + focal_share, data = feat, family = binomial)
print(round(summary(lg)$coefficients[, c(1, 4)], 4))
gw$saturated <- as.integer(gw$resid_sd < 0.05)
gw$risk <- predict(lg, newdata = gw, type = "response")
ok3 <- !is.na(gw$saturated) & !is.na(gw$risk) & !is.na(gw$CAI) & !is.na(gw$acc_sparsity) & !is.na(gw$ga_sd) & !is.na(gw$focal_share)
auc <- function(score, label) {
  rk <- rank(score); n1 <- sum(label == 1); n0 <- sum(label == 0)
  (sum(rk[label == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}
cat("genome-wide AUC:", round(auc(gw$risk[ok3], gw$saturated[ok3]), 3), "\n")
thr <- 0.202
pred <- gw$risk[ok3] > thr; lab <- gw$saturated[ok3]
cat(sprintf("at threshold %.3f: sens=%.3f spec=%.3f PPV=%.3f n_pos=%d (positives=%d)\n",
            thr, mean(pred[lab == 1]), mean(!pred[lab == 0]),
            mean(lab[pred]), sum(pred), sum(lab == 1)))
# 置换重要性（ga_sd 主导是否在全基因组保持）
set.seed(1)
base_auc <- auc(gw$risk[ok3], gw$saturated[ok3])
pi <- sapply(c("acc_sparsity", "ga_sd", "focal_share"), function(v) {
  aucs <- replicate(5, {v2 <- gw[ok3, ]; v2[[v]] <- sample(v2[[v]])
    rp <- predict(lg, newdata = v2, type = "response"); okp <- !is.na(rp)
    auc(rp[okp], v2$saturated[okp])})
  base_auc - mean(aucs)
})
print(round(pi, 3))

cat("\n=== (4) burden estimate for typical screen ===\n")
n_test <- sum(!is.na(gw$resid_sd))
rate05 <- mean(gw$resid_sd < 0.05, na.rm = TRUE)
rate_strict <- mean(gw$strict_sat == 1, na.rm = TRUE)
se05 <- sqrt(rate05 * (1 - rate05) / n_test)
cat(sprintf("per 10k tested pairs: expected near-saturated %.0f (95%%CI %.0f-%.0f), strict %.0f\n",
            rate05 * 1e4, max(0, rate05 - 1.96 * se05) * 1e4,
            min(1, rate05 + 1.96 * se05) * 1e4, rate_strict * 1e4))
cat("simulation FPR in near-saturation regime ~100% (simulation_fpr_benchmark_v2.csv)\n")

sink(type = "message"); sink(type = "output"); close(alog)

# ---------------- figures ----------------
n <- nrow(gw)
theme_mw <- theme_classic(base_size = 11) +
  theme(text = element_text(family = "serif"),
        plot.title = element_text(face = "bold", size = 12),
        legend.position = "top")

# fig A: resid_sd distribution
pA <- ggplot(gw, aes(x = pmax(resid_sd, 1e-4))) +
  geom_histogram(bins = 120, fill = MACARON[["blue"]], alpha = 0.85) +
  geom_rug(data = cand, aes(x = pmax(resid_sd, 1e-4)), inherit.aes = FALSE,
           color = MACARON[["purple"]], length = unit(0.045, "npc"), linewidth = 0.3, alpha = 0.5) +
  scale_x_log10() +
  geom_vline(xintercept = 0.05, linetype = 2, color = MACARON[["orange"]], linewidth = 0.8) +
  annotate("text", x = 0.055, y = Inf, hjust = 0, vjust = 1.2, size = 3.2, family = "serif",
           label = sprintf("near-saturation threshold\n genome-wide rate = %.2f%%\n(purple rug = 70 candidate pairs)", 100 * rate05)) +
  labs(title = "Genome-wide distribution of GA~accessibility fit residual SD",
       subtitle = sprintf("census of %d peak-gene pairs x 4 conditions; bimodal: healthy mode ~0.5-1.5,\ndistinct near-saturated mode ~0.005-0.02", n),
       x = "Residual SD (log scale)", y = "Count") +
  theme_mw
ggsave(file.path(fig_dir, "fig11A_genomewide_residSD_distribution.pdf"), pA, width = 7.2, height = 4.6)
ggsave(file.path(fig_dir, "fig11A_genomewide_residSD_distribution.png"), pA, width = 7.2, height = 4.6, dpi = 300)

# fig B: danger map - saturation rate by focal_share bins and CAI bins
gw$focal_bin <- cut(gw$focal_share, breaks = c(0, 0.05, 0.2, 0.5, 1.01),
                    labels = c("<=0.05", "0.05-0.2", "0.2-0.5", ">0.5"))
gw$cai_bin <- cut(gw$CAI, breaks = c(-1, 0.1, 0.3, 0.5, 0.7, 1),
                  labels = c("<0.1", "0.1-0.3", "0.3-0.5", "0.5-0.7", ">0.7"))
dm <- aggregate(saturated ~ focal_bin + cai_bin, gw, function(x)
  c(rate = mean(x), n = length(x)))
dm <- data.frame(dm[, 1:2], rate = dm[[3]][, 1], n = dm[[3]][, 2])
pB <- ggplot(dm, aes(x = focal_bin, y = cai_bin, fill = rate)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", 100 * rate, n)), size = 2.8, family = "serif") +
  scale_fill_gradient2(low = MACARON[["blue"]], mid = MACARON[["yellow"]],
                       high = MACARON[["orange"]], midpoint = 0.5, limits = c(0, 1),
                       name = "near-saturation\nrate") +
  labs(title = "Near-saturation risk across the genome-wide parameter space",
       x = "Focal peak share (1 / n peaks in GA window)",
       y = "Co-accessibility index (CAI)") +
  theme_mw
ggsave(file.path(fig_dir, "fig11B_danger_map_genomewide.pdf"), pB, width = 6.8, height = 4.8)
ggsave(file.path(fig_dir, "fig11B_danger_map_genomewide.png"), pB, width = 6.8, height = 4.8, dpi = 300)

cat("figures written to", fig_dir, "\n")
