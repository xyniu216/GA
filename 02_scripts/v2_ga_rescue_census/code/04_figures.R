#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 4: figures (Macron palette, serif/Times, PDF+PNG 300dpi)
#  fig1  clean vs flawed resid_sd distribution (double panel)
#  fig2  clean bimodality (fig11A analog) with candidate rug + threshold
#  fig3  CAI danger map (fig11B analog), facet clean/flawed
#  fig4  per-condition saturation rate bars, clean vs flawed
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(data.table); library(ggplot2)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results"); fig_dir <- file.path(base, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ce <- qread(file.path(res_dir, "rescue_census_full_clean.qs"), nthreads = 4)
fe <- qread(file.path(res_dir, "rescue_census_full_flawed.qs"), nthreads = 4)
setDT(ce); setDT(fe)
smy <- fread(file.path(res_dir, "rescue_census_genomewide.csv"))
cp <- fread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"))

MACARON <- c(purple = "#AF7AA1", pink = "#E7A5C9", blue = "#76B7B2",
             yellow = "#EDC948", orange = "#F28E2B", grey = "#B8B8B8")
theme_mw <- theme_classic(base_size = 11, base_family = "serif") +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.text = element_text(color = "black"),
        legend.position = "top")
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
cond_col <- c(ND_F = MACARON["purple"], ND_M = MACARON["blue"],
              T2D_F = MACARON["pink"], T2D_M = MACARON["yellow"])

both <- rbind(ce[, .(resid_sd, condition, version = "clean (rescued quantification)")],
              fe[, .(resid_sd, condition, version = "flawed (orig quantification)")])
both$version <- factor(both$version, levels = c("clean (rescued quantification)",
                                                "flawed (orig quantification)"))

# ---------------- fig1: clean vs flawed distribution ----------------
rate_lab <- smy[condition == "ALL"]
p1 <- ggplot(both, aes(x = pmax(resid_sd, 1e-4))) +
  geom_histogram(bins = 120, fill = MACARON["blue"], alpha = 0.85) +
  geom_vline(xintercept = 0.05, linetype = 2, color = MACARON["orange"], linewidth = 0.8) +
  scale_x_log10() + facet_wrap(~version, ncol = 2) +
  labs(title = "Donor-level GA ~ accessibility fit residual SD: rescued vs flawed quantification",
       subtitle = sprintf("same 120,363 peak-gene pairs x 4 conditions, donor grain; near-saturation threshold resid SD < 0.05\n clean rate %.2f%% | flawed rate %.2f%%",
                          100 * rate_lab[version == "clean", rate05], 100 * rate_lab[version == "flawed", rate05]),
       x = "Residual SD (log scale)", y = "Count") +
  theme_mw
ggsave(file.path(fig_dir, "fig1_residSD_clean_vs_flawed.pdf"), p1, width = 10.5, height = 4.6)
ggsave(file.path(fig_dir, "fig1_residSD_clean_vs_flawed.png"), p1, width = 10.5, height = 4.6, dpi = 300)

# ---------------- fig2: clean bimodality (fig11A analog) ----------------
cand <- ce[pair_id %in% cp$pair_id]
r05 <- smy[version == "clean" & condition == "ALL", rate05]
p2 <- ggplot(ce, aes(x = pmax(resid_sd, 1e-4))) +
  geom_histogram(bins = 120, fill = MACARON["blue"], alpha = 0.85) +
  geom_rug(data = cand, aes(x = pmax(resid_sd, 1e-4)), inherit.aes = FALSE,
           color = MACARON["purple"], length = unit(0.045, "npc"), linewidth = 0.3, alpha = 0.5) +
  scale_x_log10() +
  geom_vline(xintercept = 0.05, linetype = 2, color = MACARON["orange"], linewidth = 0.8) +
  annotate("text", x = 0.055, y = Inf, hjust = 0, vjust = 1.2, size = 3.2, family = "serif",
           label = sprintf("near-saturation threshold\n genome-wide rate = %.2f%%\n(purple rug = 70 candidate pairs)", 100 * r05)) +
  labs(title = "Donor-level genome-wide residual SD of GA ~ accessibility fits (rescued quantification)",
       x = "Residual SD (log scale)", y = "Count") +
  theme_mw
ggsave(file.path(fig_dir, "fig2_residSD_bimodal_clean.pdf"), p2, width = 7.2, height = 4.6)
ggsave(file.path(fig_dir, "fig2_residSD_bimodal_clean.png"), p2, width = 7.2, height = 4.6, dpi = 300)

# ---------------- fig3: CAI danger map (fig11B analog) ----------------
mk_dm <- function(dt, tag) {
  d <- copy(dt)
  d[, saturated := as.integer(resid_sd < 0.05)]
  d[, focal_bin := cut(focal_share_raw, breaks = c(-0.01, 0.05, 0.2, 0.5, Inf),
                       labels = c("<=0.05", "0.05-0.2", "0.2-0.5", ">0.5"))]
  d[, cai_bin := cut(CAI, breaks = c(-1, 0.1, 0.3, 0.5, 0.7, 1),
                     labels = c("<0.1", "0.1-0.3", "0.3-0.5", "0.5-0.7", ">0.7"))]
  dm <- d[!is.na(saturated), .(rate = mean(saturated), n = .N), by = .(focal_bin, cai_bin)]
  dm$version <- tag; dm
}
dm <- rbind(mk_dm(ce, "clean (rescued)"), mk_dm(fe, "flawed (orig)"))
dm$version <- factor(dm$version, levels = c("clean (rescued)", "flawed (orig)"))
p3 <- ggplot(dm, aes(x = focal_bin, y = cai_bin, fill = rate)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", 100 * rate, n)), size = 2.6, family = "serif") +
  scale_fill_gradient2(low = MACARON["blue"], mid = MACARON["yellow"],
                       high = MACARON["orange"], midpoint = 0.5, limits = c(0, 1),
                       name = "near-saturation\nrate") +
  facet_wrap(~version, ncol = 2) +
  labs(title = "Near-saturation risk across the genome-wide parameter space (donor level)",
       x = "Focal peak share of GA-window raw counts",
       y = "Co-accessibility index (CAI, donor level)") +
  theme_mw
ggsave(file.path(fig_dir, "fig3_danger_map_cai.pdf"), p3, width = 11, height = 4.8)
ggsave(file.path(fig_dir, "fig3_danger_map_cai.png"), p3, width = 11, height = 4.8, dpi = 300)

# ---------------- fig4: per-condition rate bars ----------------
sc <- smy[condition != "ALL"]
sc$condition <- factor(sc$condition, levels = conds)
p4 <- ggplot(sc, aes(x = condition, y = 100 * rate05, fill = version)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8),
           color = "black", linewidth = 0.2, width = 0.7) +
  geom_errorbar(aes(ymin = 100 * rate05_lo, ymax = 100 * rate05_hi),
                position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.4) +
  scale_fill_manual(values = c(clean = unname(MACARON["purple"]), flawed = unname(MACARON["grey"])),
                    labels = c(clean = "clean (rescued)", flawed = "flawed (orig)")) +
  labs(title = "Near-saturation rate (resid SD < 0.05) by condition, donor level",
       x = "Condition", y = "Near-saturated fits (%)", fill = NULL) +
  theme_mw
ggsave(file.path(fig_dir, "fig4_condition_rate_bars.pdf"), p4, width = 6.8, height = 4.6)
ggsave(file.path(fig_dir, "fig4_condition_rate_bars.png"), p4, width = 6.8, height = 4.6, dpi = 300)

cat("figures written:", fig_dir, "\n")
