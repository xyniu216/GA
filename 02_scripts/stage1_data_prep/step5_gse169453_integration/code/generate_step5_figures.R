# scATCA Stage 1 - Step 5: GSE169453 integration figures (Macaron palette)
# Generates publication-quality figures for the integrated beta snATAC object

set.seed(42)

library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(scales)

# Use Times New Roman for all text in figures
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step5_gse169453_integration")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(base_dir, "04_figures/stage1_integration")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Macaron / pastel palette ----
cond_palette <- c(
  "ND_F"  = "#C084FC",
  "ND_M"  = "#60A5FA",
  "Pre_F" = "#818CF8",
  "Pre_M" = "#34D399",
  "T2D_F" = "#F472B6",
  "T2D_M" = "#FACC15"
)

sex_palette <- c("F" = "#F9A8D4", "M" = "#93C5FD")

disease_palette <- c("ND" = "#60A5FA", "Pre" = "#34D399", "T2D" = "#F472B6")

dataset_palette <- c("GSE266405" = "#60A5FA", "GSE169453" = "#F472B6")

# 15-colour macaron palette for donors / clusters
macaron15 <- c(
  "#C084FC", "#F472B6", "#FBBF24", "#60A5FA", "#A78BFA", "#F87171",
  "#34D399", "#818CF8", "#FB923C", "#22D3EE", "#E879F9", "#84CC16",
  "#94A3B8", "#F59E0B", "#2DD4BF"
)

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") %+replace%
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(size = base_size, color = "grey30"),
      axis.text = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold")
    )
}

ggsave_both <- function(name, plot, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

log_file <- file.path(fig_dir, "step5_figures.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 5 figure generation (Macaron palette)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Load integrated object ----
cat("[FIG] Loading integrated beta snATAC object...\n")
beta_merged <- readRDS(file.path(res_dir, "beta_atac_integrated.rds"))
mc_meta <- read.csv(file.path(res_dir, "metacell_beta_integrated_metadata.csv"), stringsAsFactors = FALSE)

cat("  Cells:", ncol(beta_merged), "\n")
cat("  Peaks:", nrow(beta_merged), "\n")
cat("  Metacells:", nrow(mc_meta), "\n")

# ---- Figure 1: UMAP by dataset and condition ----
cat("[FIG] UMAP by dataset and condition\n")

p_umap_dataset <- DimPlot(
  beta_merged, reduction = "umap", group.by = "dataset",
  cols = dataset_palette, pt.size = 0.1, label = FALSE, raster = FALSE
) +
  labs(title = "Dataset", subtitle = paste("n =", comma(ncol(beta_merged)))) +
  theme_pub() + theme(legend.position = "right")

p_umap_condition <- DimPlot(
  beta_merged, reduction = "umap", group.by = "condition",
  cols = cond_palette, pt.size = 0.12, label = FALSE, raster = FALSE,
  order = c("T2D_M", "T2D_F", "Pre_M", "Pre_F", "ND_M", "ND_F")
) +
  labs(title = "Condition") +
  theme_pub() + theme(legend.position = "right")

p_umap_sex <- DimPlot(
  beta_merged, reduction = "umap", group.by = "sex",
  cols = sex_palette, pt.size = 0.1, label = FALSE, raster = FALSE
) +
  labs(title = "Sex") +
  theme_pub() + theme(legend.position = "right")

p_umap_disease <- DimPlot(
  beta_merged, reduction = "umap", group.by = "diabetes_status",
  cols = disease_palette, pt.size = 0.12, label = FALSE, raster = FALSE,
  order = c("T2D", "Pre", "ND")
) +
  labs(title = "Diabetes status") +
  theme_pub() + theme(legend.position = "right")

p_umap_combined <- (p_umap_dataset + p_umap_condition) / (p_umap_sex + p_umap_disease) +
  plot_annotation(title = "Integrated beta snATAC UMAP (GSE266405 + GSE169453)",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave_both("5.1_integration_umap_overview", p_umap_combined, width = 14, height = 12)

# ---- Figure 2: Dataset integration QC (before/after Harmony) ----
cat("[FIG] Harmony correction comparison\n")

p_umap_lsi <- DimPlot(
  beta_merged, reduction = "lsi", group.by = "dataset",
  cols = dataset_palette, pt.size = 0.1, label = FALSE, raster = FALSE, dims = c(1, 2)
) +
  labs(title = "Before Harmony (LSI dims 1-2)", subtitle = "Colored by dataset") +
  theme_pub() + theme(legend.position = "right")

p_umap_harmony <- DimPlot(
  beta_merged, reduction = "harmony", group.by = "dataset",
  cols = dataset_palette, pt.size = 0.1, label = FALSE, raster = FALSE, dims = c(1, 2)
) +
  labs(title = "After Harmony (Harmony dims 1-2)", subtitle = "Colored by dataset") +
  theme_pub() + theme(legend.position = "right")

p_harmony_compare <- p_umap_lsi + p_umap_harmony +
  plot_annotation(title = "Batch correction by Harmony",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave_both("5.2_harmony_correction_comparison", p_harmony_compare, width = 14, height = 6)

# ---- Figure 3: Condition composition by dataset ----
cat("[FIG] Condition composition by dataset\n")

comp_df <- beta_merged@meta.data %>%
  group_by(dataset, condition) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dataset) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(condition = factor(condition, levels = names(cond_palette)))

p_comp_stack <- ggplot(comp_df, aes(x = dataset, y = prop, fill = condition)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  geom_text(aes(label = ifelse(prop > 0.03, sprintf("%.0f%%", prop * 100), "")),
            position = position_stack(vjust = 0.5), size = 3, color = "black") +
  scale_fill_manual(values = cond_palette) +
  scale_y_continuous(labels = percent) +
  labs(title = "Condition composition by dataset",
       x = "Dataset", y = "Proportion of beta cells") +
  theme_pub()

ggsave_both("5.3_condition_composition_by_dataset", p_comp_stack, width = 8, height = 6)

# ---- Figure 4: Donor cell counts ----
cat("[FIG] Donor cell counts\n")

donor_df <- beta_merged@meta.data %>%
  group_by(donor, condition, dataset) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(condition = factor(condition, levels = names(cond_palette)))

p_donor_counts <- ggplot(donor_df, aes(x = reorder(donor, n), y = n, fill = condition)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  coord_flip() +
  scale_y_continuous(labels = comma) +
  labs(title = "Beta cells per donor", x = "Donor", y = "Cells") +
  theme_pub(base_size = 10) +
  theme(legend.position = "right")

ggsave_both("5.4_donor_beta_cell_counts", p_donor_counts, width = 10, height = 12)

# ---- Figure 5: QC metrics by dataset ----
cat("[FIG] QC metrics by dataset\n")

qc_vars <- c("nCount_ATAC", "nFeature_ATAC")
if ("TSS.enrichment" %in% colnames(beta_merged@meta.data)) qc_vars <- c(qc_vars, "TSS.enrichment")
if ("FRiP" %in% colnames(beta_merged@meta.data)) qc_vars <- c(qc_vars, "FRiP")

qc_df <- beta_merged@meta.data %>%
  select(dataset, all_of(qc_vars)) %>%
  pivot_longer(cols = -dataset, names_to = "metric", values_to = "value") %>%
  mutate(
    metric = factor(metric, levels = qc_vars,
                    labels = c("Fragments in peaks", "Peaks detected", "TSS enrichment", "FRiP")[1:length(qc_vars)])
  )

p_qc <- ggplot(qc_df, aes(x = dataset, y = value, fill = dataset)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black") +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = dataset_palette) +
  labs(title = "QC metrics by dataset", x = "Dataset", y = NULL) +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

ggsave_both("5.5_qc_metrics_by_dataset", p_qc, width = 10, height = 8)

# ---- Figure 6: Metacell overview ----
cat("[FIG] Metacell overview\n")

mc_meta$condition <- factor(mc_meta$condition, levels = names(cond_palette))

p_mc_cond <- ggplot(mc_meta, aes(x = condition, fill = condition)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "Metacells per condition", x = "Condition", y = "Metacells") +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

p_mc_size <- ggplot(mc_meta, aes(x = condition, y = n_cells, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black") +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#F472B6") +
  scale_fill_manual(values = cond_palette) +
  labs(title = "Cells per metacell", x = "Condition", y = "Cells") +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

p_mc_dataset <- ggplot(mc_meta, aes(x = dataset, fill = dataset)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = dataset_palette) +
  labs(title = "Metacells per dataset", x = "Dataset", y = "Metacells") +
  theme_pub() +
  theme(legend.position = "none")

p_mc_combined <- (p_mc_cond + p_mc_size) / (p_mc_dataset + plot_spacer()) +
  plot_annotation(title = "Donor-stratified beta metacells (target = 100 cells)",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave_both("5.6_metacell_summary", p_mc_combined, width = 12, height = 10)

# ---- Figure 7: Sample-level metadata heatmap ----
cat("[FIG] Sample-level metadata heatmap\n")

sample_meta <- beta_merged@meta.data %>%
  group_by(donor) %>%
  summarise(
    dataset = dplyr::first(dataset),
    condition = dplyr::first(condition),
    sex = dplyr::first(sex),
    diabetes_status = dplyr::first(diabetes_status),
    n_cells = n(),
    mean_age = mean(age, na.rm = TRUE),
    mean_bmi = mean(bmi, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(donor = factor(donor, levels = rev(sort(unique(donor)))))

p_sample_heat <- ggplot(sample_meta, aes(x = diabetes_status, y = donor, fill = condition)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n_cells), size = 2.5, color = "black") +
  scale_fill_manual(values = cond_palette) +
  facet_grid(~ sex, scales = "free", space = "free") +
  labs(title = "Donor overview (n cells shown)", x = "Diabetes status", y = "Donor") +
  theme_pub(base_size = 10) +
  theme(legend.position = "none", axis.text.y = element_text(size = 7))

ggsave_both("5.7_donor_overview_heatmap", p_sample_heat, width = 8, height = 12)

# ---- Combined summary panel ----
cat("[FIG] Combined summary panel\n")

p_summary <- (p_umap_dataset + p_umap_condition) /
             (p_comp_stack + p_donor_counts) /
             (p_mc_cond + p_mc_size) +
  plot_annotation(title = "GSE169453 + GSE266405 beta snATAC integration summary",
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))

ggsave_both("5.0_integration_summary_combined", p_summary, width = 18, height = 22)

cat("\n================================================\n")
cat("  Step 5 figure generation finished:", format(Sys.time()), "\n")
cat("  Figures saved to:", fig_dir, "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
