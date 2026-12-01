# Regenerate SCENT figures from saved result CSVs with zoomed axes.
# Degenerate pairs (Y_RNA / low-complexity lncRNA loci) produce extreme
# coefficients; they are kept in the data but the scatter plots are zoomed to
# the informative range, with the number of hidden outliers annotated.

.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation")
res_dir <- file.path(step_dir, "results")
fig_dir <- file.path(step_dir, "figures")

macaron <- c("#60A5FA", "#F472B6", "#A78BFA", "#FACC15")
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
          axis.text = element_text(color = "black"), axis.ticks = element_line(color = "black"))
}

cmp <- read.csv(file.path(res_dir, "SCENT_tier2_vs_LMM.csv"), stringsAsFactors = FALSE)
ext_cmp <- read.csv(file.path(res_dir, "SCENT_nb_interaction_vs_LMM.csv"),
                    stringsAsFactors = FALSE)
m3 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
hits <- m3$pair_id[m3$interaction_p < 0.01]
cmp$is_hit <- cmp$pair_id %in% hits

XLIM1 <- c(-1.6, 2.0); YLIM1 <- c(-1.2, 1.6)
d1 <- cmp[cmp$note == "ok", ]
n_hide1 <- sum(d1$beta_lmm < XLIM1[1] | d1$beta_lmm > XLIM1[2] |
               d1$scent_beta < YLIM1[1] | d1$scent_beta > YLIM1[2], na.rm = TRUE)

p1 <- ggplot(d1, aes(x = beta_lmm, y = scent_beta, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  coord_cartesian(xlim = XLIM1, ylim = YLIM1) +
  annotate("text", x = XLIM1[1] + 0.08, y = YLIM1[2] - 0.12, hjust = 0, vjust = 1,
           size = 3.4, color = "grey30",
           label = paste0(n_hide1, " degenerate pair(s) outside view\n(Y_RNA/low-complexity loci)")) +
  scale_color_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "SCENT-equivalent (locus) vs LMM peak-to-gene effect",
       subtitle = "12-donor GSE200044 multiome, 22,619 beta cells; color: interaction hit (LMM)",
       x = "LMM pooled real-RNA beta (27 donors)",
       y = "SCENT Poisson locus coefficient (per-cell)") +
  theme_pub() + theme(legend.position = "none")

cmp$neglog_scent <- -log10(cmp$scent_p + 1e-300)
cmp$neglog_lmm <- -log10(cmp$pvalue + 1e-300)
p2 <- ggplot(cmp[cmp$note == "ok", ], aes(x = neglog_lmm, y = neglog_scent, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = c("FALSE" = macaron[3], "TRUE" = macaron[4])) +
  labs(title = "Significance concordance (SCENT-equivalent vs LMM)",
       subtitle = "Wald p, SCENT-equivalent Poisson locus model; color: interaction hit (LMM)",
       x = "-log10(LMM pooled p)", y = "-log10(SCENT locus p)") +
  theme_pub() + theme(legend.position = "none")

YLIM3 <- c(-6, 6)
d3 <- ext_cmp[!is.na(ext_cmp$nb_ixn_beta), ]
n_hide3 <- sum(d3$nb_ixn_beta < YLIM3[1] | d3$nb_ixn_beta > YLIM3[2])
p3 <- ggplot(d3, aes(x = interaction, y = nb_ixn_beta, color = pair_id %in% hits)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  coord_cartesian(ylim = YLIM3) +
  annotate("text", x = -0.7, y = YLIM3[2] - 0.4, hjust = 0, vjust = 1,
           size = 3.4, color = "grey30",
           label = paste0(n_hide3, " unstable coefficient(s) outside view\n(NB separation, |beta| > 20)")) +
  scale_color_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "Sex x disease interaction: NB (locus) vs LMM",
       x = "LMM interaction effect", y = "NB atac:sex:disease coefficient") +
  theme_pub() + theme(legend.position = "none")

ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_effect.pdf"), p1, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_effect.png"), p1, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_pvalue.pdf"), p2, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_pvalue.png"), p2, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scent_nb_interaction_vs_lmm.pdf"), p3, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_nb_interaction_vs_lmm.png"), p3, width = 7.5, height = 6.5, dpi = 300)
cat("figures regenerated\n")
