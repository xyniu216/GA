# Regenerate Step 2 and Step 4 subfolder figures with Macaron palette
# (does not reprocess objects, only updates figure colours)

set.seed(42)
library(Seurat)
library(Signac)
library(qs)
library(ggplot2)
library(patchwork)
library(dplyr)

base_dir <- "/mnt/nfs_scATAT/scATCA"

# ---- Macaron palettes ----
cond_palette <- c(
  "ND_F"  = "#C084FC",
  "ND_M"  = "#60A5FA",
  "T2D_F" = "#F472B6",
  "T2D_M" = "#FACC15"
)

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2),
      axis.text = element_text(color = "black")
    )
}

# ============================================================================
# Step 2 figures
# ============================================================================
step2_fig <- file.path(base_dir, "02_scripts/stage1_data_prep/step2_snATAC_QC/figures")
beta_atac <- qread(file.path(base_dir, "02_scripts/stage1_data_prep/step2_snATAC_QC/results/beta_atac_qc.qs"), use_alt_rep = TRUE, nthreads = 1)

sex_palette2 <- c("female" = "#F9A8D4", "male" = "#93C5FD")

qc_plot <- VlnPlot(
  beta_atac,
  features = c("nCount_ATAC", "nFeature_ATAC", "TSS.enrichment"),
  ncol = 3,
  pt.size = 0,
  group.by = "sex",
  cols = sex_palette2
) &
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

ggsave(file.path(step2_fig, "beta_atac_qc_violin.pdf"), qc_plot, width = 12, height = 4)
ggsave(file.path(step2_fig, "beta_atac_qc_violin.png"), qc_plot, width = 12, height = 4, dpi = 300)

scatter_df <- data.frame(
  nCount_ATAC = beta_atac$nCount_ATAC,
  TSS.enrichment = beta_atac$TSS.enrichment,
  FRiP = beta_atac$FRiP,
  sex = beta_atac$sex
)
p_scatter <- ggplot(scatter_df, aes(x = nCount_ATAC, y = TSS.enrichment, color = FRiP)) +
  geom_point(size = 1.2, alpha = 0.6) +
  geom_hline(yintercept = 2.5, linetype = "dashed", color = "#F472B6") +
  geom_vline(xintercept = 1000, linetype = "dashed", color = "#F472B6") +
  scale_color_viridis_c(option = "C", labels = scales::percent) +
  labs(title = "snATAC-seq beta-cell QC", subtitle = sprintf("n = %d cells", nrow(scatter_df)),
       x = "Fragments in peaks (nCount_ATAC)", y = "TSS enrichment", color = "FRiP") +
  theme_pub()

ggsave(file.path(step2_fig, "beta_atac_qc_scatter.pdf"), p_scatter, width = 8, height = 6)
ggsave(file.path(step2_fig, "beta_atac_qc_scatter.png"), p_scatter, width = 8, height = 6, dpi = 300)

rm(beta_atac); gc()

# ============================================================================
# Step 4 figures
# ============================================================================
step4_fig <- file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/figures")
mc_meta_rna <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/metacell_metadata_rna.csv")) %>%
  mutate(modality = "RNA", condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")))
mc_meta_atac <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/metacell_metadata_atac.csv")) %>%
  mutate(modality = "ATAC", condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")))

TARGET_SIZE <- 100

p1 <- ggplot(mc_meta_rna, aes(x = condition, fill = condition)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "RNA metacells per condition", x = "Condition", y = "Metacells") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p2 <- ggplot(mc_meta_atac, aes(x = condition, fill = condition)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "ATAC metacells per condition", x = "Condition", y = "Metacells") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p3 <- ggplot(mc_meta_rna, aes(x = n_cells)) +
  geom_histogram(bins = 30, fill = "#A78BFA", color = "white") +
  geom_vline(xintercept = TARGET_SIZE, linetype = "dashed", color = "#F472B6") +
  labs(title = "RNA cells per metacell", x = "Cells per metacell", y = "Count") +
  theme_pub()

p4 <- ggplot(mc_meta_atac, aes(x = n_cells)) +
  geom_histogram(bins = 30, fill = "#FCD34D", color = "white") +
  geom_vline(xintercept = TARGET_SIZE, linetype = "dashed", color = "#F472B6") +
  labs(title = "ATAC cells per metacell", x = "Cells per metacell", y = "Count") +
  theme_pub()

combined <- (p1 + p2) / (p3 + p4) +
  plot_annotation(title = "Metacell construction summary", theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(file.path(step4_fig, "metacell_summary.pdf"), combined, width = 12, height = 10)
ggsave(file.path(step4_fig, "metacell_summary.png"), combined, width = 12, height = 10, dpi = 300)

cat("Step 2 and Step 4 subfolder figures updated with Macaron palette.\n")
