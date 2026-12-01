# Stage 2 Step 3 (27-donor real-RNA rerun, plan B) - figures
# Macron palette: #A78BFA / #C084FC / #F472B6 / #60A5FA / #FACC15
#
# Fig 1 phase1_geneactivity_vs_realrna_scatter:
#   old GeneActivity pooled beta (IV-weighted mean of the 4 condition betas
#   from step1_model_comparison/results/model3_phase1.csv, se=0 filtered)
#   vs new 27-donor real-RNA pooled beta.
# Fig 2 tophits_realrna_scatter:
#   interaction top4 (CELF2/SNRPD3/GABRB3/RIN3) + FRMD5 + SLC44A1.
#   x = peak accessibility donor mean over the FULL 41-donor set
#   (per_donor_values.csv); y = real RNA (27 donors). The 27 RNA donors are
#   solid, condition-coloured; the 14 donors without RNA are grey hollow
#   points (accessibility only). Strip labels use the 41-donor phase2
#   beta/FDR (accessibility model was not rerun).
# Fig 3 phase2_volcano_41donor: copy of step1_model_comparison volcano
#   (phase2 = 41-donor analysis, reused unchanged).

set.seed(42)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")
for (d in c(fig_dir, log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step4_figures_27donor.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 4 (27-donor rerun, plan B): figures\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

donor_27 <- c(
  "HP2022801", "HP2024001", "HP2031401", "HP2105501", "HP2106201",
  "HP2107001", "HP2107901", "HP2108601", "HP2108901", "HP2110001",
  "HP2121601", "HP2123201", "HP2132801", "HP2202101", "SAMN15877725",
  "MM122", "MM51", "MM109", "MM60", "MM88", "MM97", "MM89",
  "MM110", "MM123", "MM59", "MM95", "MM98"
)

cond_levels <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
cond_palette <- c("ND_F" = "#C084FC", "ND_M" = "#60A5FA", "T2D_F" = "#F472B6", "T2D_M" = "#FACC15")
cond_labels <- c("ND_F" = "ND Female", "ND_M" = "ND Male",
                 "T2D_F" = "T2D Female", "T2D_M" = "T2D Male")

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") %+replace%
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0, color = "grey20"),
      axis.text = element_text(color = "black"), axis.ticks = element_line(color = "black"),
      strip.background = element_rect(fill = "grey92", color = "black"),
      strip.text = element_text(face = "bold"),
      legend.key = element_blank()
    )
}

save_both <- function(plot, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot, width = width, height = height, device = cairo_pdf, family = "Times New Roman")
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
  cat("  Saved figure:", name, "\n")
}

fmt_p <- function(x) ifelse(is.na(x), "NA",
  ifelse(x < 1e-3, formatC(x, format = "e", digits = 1), formatC(x, format = "f", digits = 3)))

# =====================================================================
# Fig 1: GeneActivity proxy vs real RNA pooled betas (intersection pairs)
# =====================================================================
cat("[INFO] Figure 1: GeneActivity vs real RNA pooled betas\n")
old_p1 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase1.csv"),
  stringsAsFactors = FALSE)
old_p1 <- old_p1[is.finite(old_p1$se) & old_p1$se > 0, ]
ga_pooled <- old_p1 %>%
  group_by(pair_id) %>%
  summarise(
    ga_pooled_beta = sum(beta / se^2) / sum(1 / se^2),
    n_cond = n(), .groups = "drop") %>%
  filter(n_cond == 4)

new_p1 <- read.csv(file.path(res_dir, "phase1_realrna_27donor.csv"), stringsAsFactors = FALSE)
new_pooled <- new_p1[new_p1$condition == "pooled", c("pair_id", "beta", "se")]
colnames(new_pooled)[2:3] <- c("rna_pooled_beta", "rna_pooled_se")

cmp_beta <- merge(ga_pooled, new_pooled, by = "pair_id")
cmp_beta$gene <- sub(".*:", "", cmp_beta$pair_id)
cat("  Intersection pairs with both pooled betas:", nrow(cmp_beta), "\n")
cor_b <- cor(cmp_beta$ga_pooled_beta, cmp_beta$rna_pooled_beta)
cat("  Pearson r (GA vs real RNA pooled beta):", round(cor_b, 3), "\n")
write.csv(cmp_beta, file.path(res_dir, "phase1_pooled_beta_geneactivity_vs_realrna.csv"), row.names = FALSE)

p_scatter <- ggplot(cmp_beta, aes(x = ga_pooled_beta, y = rna_pooled_beta)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey55") +
  geom_hline(yintercept = 0, linetype = 3, color = "grey85") +
  geom_vline(xintercept = 0, linetype = 3, color = "grey85") +
  geom_point(color = "#60A5FA", size = 2.6, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = gene), size = 3, max.overlaps = Inf,
                           segment.color = "grey80") +
  labs(title = "Pooled acc-to-expr beta: GeneActivity proxy vs real scRNA",
       subtitle = sprintf("GeneActivity (41 donors, IV-weighted) vs real RNA (27 donors) | n=%d pairs, r = %.3f",
                          nrow(cmp_beta), cor_b),
       x = "Old pooled beta (GeneActivity)",
       y = "New pooled beta (real RNA)") +
  theme_pub()
save_both(p_scatter, "phase1_geneactivity_vs_realrna_scatter", 8.5, 7.5)

# =====================================================================
# Fig 2: tophits donor scatter (accessibility = 41-donor set, y = real RNA)
# =====================================================================
cat("\n[INFO] Figure 2: top hits donor scatter\n")
target <- data.frame(
  gene = c("CELF2", "SNRPD3", "GABRB3", "RIN3", "FRMD5", "SLC44A1"),
  group = c("interaction_top4", "interaction_top4", "interaction_top4",
            "interaction_top4", "sex_independent", "negative_interaction"),
  stringsAsFactors = FALSE)

pdv <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step2_tophits_validation/results/per_donor_values.csv"),
  stringsAsFactors = FALSE)
pdv <- pdv[pdv$gene %in% target$gene, ]
cat("  per_donor_values rows for target genes:", nrow(pdv), "| donors:", length(unique(pdv$donor)), "\n")

expr_rna <- read.csv(file.path(res_dir, "donor_realrna_expr_27donor.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
rna_long <- tidyr::pivot_longer(expr_rna, cols = -donor, names_to = "gene", values_to = "rna_expr")

df <- pdv %>%
  select(donor, gene, mean_accessibility, n_metacells, condition) %>%
  left_join(rna_long, by = c("donor", "gene")) %>%
  mutate(has_rna = donor %in% donor_27 & !is.na(rna_expr))
cat("  Donors with RNA per target rows:", sum(df$has_rna), "/", nrow(df), "\n")
cat("  T2D_F donors in pdv:", paste(unique(df$donor[df$condition == "T2D_F"]), collapse = ","), "\n")

old_p2 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
old_p2$gene <- sub(".*:", "", old_p2$pair_id)

strip_lab <- function(gn) {
  r <- old_p2[old_p2$gene == gn, ]
  g <- target$group[target$gene == gn]
  if (g == "sex_independent") {
    sprintf("%s: beta_disease = %.2f, FDR = %s (int ns)", gn, r$disease_main, fmt_p(r$disease_main_fdr))
  } else {
    sprintf("%s: beta_int = %+.2f, FDR = %s", gn, r$interaction, fmt_p(r$interaction_fdr))
  }
}
df$facet <- factor(vapply(df$gene, strip_lab, character(1)),
                   levels = vapply(target$gene, strip_lab, character(1)))
df$condition <- factor(df$condition, levels = cond_levels)

p_top <- ggplot(df, aes(x = mean_accessibility, size = n_metacells)) +
  # 14 no-RNA donors: grey hollow, accessibility only
  geom_point(data = df[!df$has_rna, ], aes(y = 0), shape = 21, color = "grey55",
             fill = "grey90", alpha = 0.7, stroke = 0.5) +
  # 27 RNA donors: solid, condition-coloured
  geom_point(data = df[df$has_rna, ], aes(y = rna_expr, color = condition),
             alpha = 0.9, stroke = 0.3) +
  scale_color_manual(values = cond_palette, labels = cond_labels, name = "Condition", drop = FALSE) +
  scale_size_continuous(name = "Metacells / donor", range = c(2.5, 7)) +
  facet_wrap(~facet, ncol = 2, scales = "free", labeller = labeller(facet = identity)) +
  labs(title = "Per-donor top hits: peak accessibility (41 donors) vs real scRNA (27 donors)",
       subtitle = "Solid coloured = 27 donors with real RNA (y axis); grey hollow = 14 donors without RNA (accessibility only, plotted at y=0)",
       x = "Peak accessibility (donor mean, log1p CPM, 41-donor set)",
       y = "Gene expression (real RNA pseudobulk, log1p CPM)") +
  theme_pub() +
  theme(legend.position = "right",
        strip.text = element_text(face = "bold", size = 10, hjust = 0)) +
  plot_annotation(caption = paste0(
    "Accessibility model (strips) = 41-donor phase 2 (reused, not rerun). ",
    "T2D_F n = 2 donors with RNA (MM122, MM51)."),
    theme = theme(plot.caption = element_text(size = 9.5, color = "grey40", hjust = 0)))
save_both(p_top, "tophits_realrna_scatter", 13, 12)

# =====================================================================
# Fig 3: phase2 volcano (41-donor, reused)
# =====================================================================
cat("\n[INFO] Figure 3: phase2 volcano (41-donor, copied)\n")
src_pdf <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/figures/model3_volcano.pdf")
src_png <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/figures/model3_volcano.png")
file.copy(src_pdf, file.path(fig_dir, "phase2_volcano_41donor.pdf"), overwrite = TRUE)
file.copy(src_png, file.path(fig_dir, "phase2_volcano_41donor.png"), overwrite = TRUE)
cat("  Copied model3_volcano -> phase2_volcano_41donor.{pdf,png}\n")

cat("\n================================================\n")
cat("  Step 4 finished:", format(Sys.time()), "\n")
cat("================================================\n")
sink(type = "output")
sink(type = "message")
close(con)
