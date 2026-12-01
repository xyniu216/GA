#!/usr/bin/env Rscript
# Figures for the methods-cautionary paper (macaron palette, Times New Roman)
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(ggplot2); library(gridExtra)})

MACARON <- c(blue = "#60A5FA", pink = "#F472B6", purple = "#A78BFA", yellow = "#FACC15")
proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
fig <- file.path(base, "figures"); dir.create(fig, showWarnings = FALSE, recursive = TRUE)

cairo_pdf_wrap <- function(g, name, w, h) {
  ggsave(file.path(fig, paste0(name, ".pdf")), g, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig, paste0(name, ".png")), g, width = w, height = h, dpi = 300)
}

# ============ Figure 1: GA near-saturation diagnosis ============
diag <- read.csv(file.path(base, "results", "ga_saturation_diagnostics_70pairs.csv"), stringsAsFactors = FALSE)
diag$saturated <- factor(ifelse(diag$resid_sd < 0.05, "near-saturated (13/280)", "normal fit"),
                         levels = c("normal fit", "near-saturated (13/280)"))

pA <- ggplot(diag, aes(x = condition, y = resid_sd + 1e-4)) +
  geom_jitter(aes(color = saturated), width = 0.25, height = 0, size = 2, alpha = 0.85) +
  geom_hline(yintercept = 0.05, linetype = 2, color = MACARON[["purple"]], linewidth = 0.7) +
  annotate("text", x = 1.1, y = 0.08, label = "near-saturation threshold (residual SD = 0.05)",
           color = MACARON[["purple"]], size = 3.2, hjust = 0) +
  scale_color_manual(values = c("normal fit" = MACARON[["blue"]],
                                "near-saturated (13/280)" = MACARON[["pink"]])) +
  scale_y_log10() +
  labs(x = NULL, y = "residual SD of GeneActivity ~ accessibility fit (log scale)",
       color = NULL, title = "A") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", text = element_text(family = "Times New Roman"))

# example: saturated (FRMD5, T2D_F) vs normal (CELF2, ND_F)
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
mk_ex <- function(gene, cond) {
  cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
  pk <- cp$peak[cp$gene == gene][1]
  d <- data.frame(acc = mc$atac_mat[mc$meta$condition == cond, pk],
                  expr = mc$expr_mat[mc$meta$condition == cond, gene])
  d$gene <- paste0(gene, " / ", cond); d
}
ex <- rbind(mk_ex("FRMD5", "T2D_F"), mk_ex("CELF2", "ND_F"))
pB <- ggplot(ex, aes(acc, expr)) +
  geom_point(color = MACARON[["blue"]], size = 1.6, alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE, color = MACARON[["pink"]], linewidth = 0.8) +
  facet_wrap(~ gene, scales = "free", nrow = 1) +
  labs(x = "peak accessibility (normalized)", y = "GeneActivity (normalized)",
       title = "B") +
  theme_bw(base_size = 11) +
  theme(text = element_text(family = "Times New Roman"), strip.background = element_rect(fill = "#F3E8FF"))
g1 <- gridExtra::arrangeGrob(pA, pB, ncol = 1, heights = c(1.15, 1))
ggsave(file.path(fig, "fig1_ga_saturation_diagnosis.pdf"), g1, width = 8.2, height = 7.6, device = cairo_pdf)
ggsave(file.path(fig, "fig1_ga_saturation_diagnosis.png"), g1, width = 8.2, height = 7.6, dpi = 300)

# ============ Figure 2: 105-peak screen volcano ============
scr <- read.csv(file.path(base, "results", "screen105_donor_pseudobulk_results.csv"), stringsAsFactors = FALSE)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
old <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"), stringsAsFactors = FALSE)
old_peaks <- unique(cp$peak[cp$gene %in% old$gene])
scr$in70 <- scr$peak %in% unique(cp$peak)
scr$old_hit <- scr$peak %in% old_peaks
thr <- 0.05 / nrow(scr)

p2 <- ggplot(scr, aes(interact_beta, -log10(interact_p))) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey50", linewidth = 0.6) +
  geom_hline(yintercept = -log10(thr), linetype = 2, color = MACARON[["purple"]], linewidth = 0.7) +
  geom_point(data = subset(scr, !in70), color = MACARON[["blue"]], size = 1.8, alpha = 0.75) +
  geom_point(data = subset(scr, in70 & !old_hit), color = MACARON[["pink"]], size = 2.4, alpha = 0.9) +
  geom_point(data = subset(scr, old_hit), color = MACARON[["yellow"]], size = 3.2, alpha = 0.95) +
  annotate("text", x = -7.2, y = -log10(thr) + 0.25, hjust = 0, size = 3.2, color = MACARON[["purple"]],
           label = sprintf("Bonferroni threshold (alpha=0.05/105), p=%.2e", thr)) +
  annotate("text", x = -7.2, y = -log10(0.05) + 0.25, hjust = 0, size = 3.2, color = "grey40",
           label = "nominal p = 0.05") +
  annotate("text", x = -6.9, y = 3.1, hjust = 0, size = 3.4, color = MACARON[["yellow"]],
           label = "peaks of the 19 former GA-based hits") +
  annotate("text", x = -6.9, y = 2.7, hjust = 0, size = 3.4, color = MACARON[["pink"]],
           label = "other peaks of the 70-pair universe") +
  annotate("text", x = -6.9, y = 2.3, hjust = 0, size = 3.4, color = MACARON[["blue"]],
           label = "other four-condition-accessible peaks (n=49)") +
  labs(x = "diabetes x sex interaction beta (logCPM)", y = expression(-log[10](p))) +
  coord_cartesian(xlim = c(-5.2, -1.6)) +
  theme_bw(base_size = 11) +
  theme(text = element_text(family = "Times New Roman"), legend.position = "none")
cairo_pdf_wrap(p2, "fig2_screen105_volcano", 8, 5.6)

# ============ Figure 3: power curve ============
pow <- read.csv(file.path(base, "results", "power_interaction_n_curve.csv"), stringsAsFactors = FALSE)
pow$effect <- factor(pow$effect, levels = c(4.5, 4, 3, 2, 1.5), labels = paste0("|beta| = ", c(4.5, 4, 3, 2, 1.5)))
p3 <- ggplot(pow, aes(n_t2df, power, color = effect)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.8, linetype = 2, color = "grey40", linewidth = 0.7) +
  geom_vline(xintercept = 4, linetype = 3, color = MACARON[["pink"]], linewidth = 0.8) +
  annotate("text", x = 4.6, y = 0.05, label = "current cohort (T2D_F = 4)", color = MACARON[["pink"]], size = 3.4, hjust = 0, angle = 0) +
  annotate("text", x = 240, y = 0.84, label = "80% power", color = "grey40", size = 3.4) +
  annotate("text", x = 470, y = 0.30, label = "power ceiling for |beta| <= 3\n(fixed other arms)", color = "grey40", size = 3.2) +
  scale_color_manual(values = c("|beta| = 4.5" = MACARON[["yellow"]], "|beta| = 4" = MACARON[["purple"]],
                                "|beta| = 3" = MACARON[["pink"]], "|beta| = 2" = MACARON[["blue"]],
                                "|beta| = 1.5" = "grey60")) +
  labs(x = "number of T2D female donors", y = "power of the interaction test",
       color = "interaction effect size") +
  theme_bw(base_size = 11) +
  theme(text = element_text(family = "Times New Roman"), legend.position = "top")
cairo_pdf_wrap(p3, "fig3_power_curve", 7.6, 5.4)

cat("figures written to", fig, "\n")
