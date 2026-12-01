# Redraw-only script: fig4_donor_level_replication + fig4b_per_peak_beta
# with Times New Roman. Extracted from step9g_donor_level_test.R (plotting
# section only); reads existing results/donor_level/replication_per_peak.csv.
# No count aggregation / glm refitting (n_con and binomial p are cheap
# summaries recomputed from the saved per-peak results).

.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(ggplot2)})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
dir.create(file.path(S9, "figures"), showWarnings = FALSE, recursive = TRUE)

res <- fread(file.path(S9, "results/donor_level/replication_per_peak.csv"))

n_con <- sum(res$direction_consistent, na.rm = TRUE)
n_test <- sum(!is.na(res$direction_consistent))
binom_p <- binom.test(n_con, n_test, 0.5, alternative = "greater")$p.value
cat("Replication:", n_con, "consistent /", n_test, "testable /", nrow(res), "hits\n")
cat("Binomial p (one-sided):", binom_p, "\n")

## ---- figure: external beta vs disease_main ----
c_blue <- "#60A5FA"; c_pink <- "#F472B6"
res$label <- paste0(sub(":.*$", "", res$pair_id), ":", res$gene)
res$label <- factor(res$label, levels = res$label[order(res$disease_main)])
lim <- max(abs(c(res$disease_main, res$beta_ext)), na.rm = TRUE) * 1.1
p <- ggplot(res, aes(disease_main, beta_ext, color = status)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey70") +
  geom_point(size = 3) +
  scale_color_manual(values = c(consistent = c_blue, inconsistent = c_pink, undetectable = "grey70")) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  theme_bw(base_family = "Times New Roman") +
  labs(x = "LMM disease_main beta (this study, GSE266405)",
       y = "ND-vs-T2D beta (GSE194401 donor-level logCPM)",
       color = "Replication status",
       title = "External replication of 19 disease x sex interaction hits",
       subtitle = sprintf("%d/19 direction-consistent (one-sided binomial p = %.3f); GSE194401 all-female cohort, disease main-effect test",
                          n_con, binom_p))
ggsave(file.path(S9, "figures/fig4_donor_level_replication.pdf"), p, width = 7.5, height = 6.5,
       device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(S9, "figures/fig4_donor_level_replication.png"), p, width = 7.5, height = 6.5, dpi = 300)

## per-peak signed summary bar
res$status_col <- ifelse(res$direction_consistent, c_blue, c_pink)
p2 <- ggplot(res, aes(reorder(label, disease_main), beta_ext, fill = status)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c(consistent = c_blue, inconsistent = c_pink)) +
  theme_bw(base_family = "Times New Roman") +
  labs(x = NULL, y = "GSE194401 ND-vs-T2D beta (logCPM scale)",
       fill = "Direction vs this study",
       title = "Per-peak ND-vs-T2D effect, external cohort GSE194401")
ggsave(file.path(S9, "figures/fig4b_per_peak_beta.pdf"), p2, width = 8, height = 7,
       device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(S9, "figures/fig4b_per_peak_beta.png"), p2, width = 8, height = 7, dpi = 300)

cat("fig4 + fig4b redrawn with Times New Roman:", format(Sys.time()), "\n")
