# scATCA Stage 1 - Publication-quality figure generation (Macaron palette)
# Generates figures for Steps 1.1-1.5 and saves them to 04_figures/stage1

set.seed(42)

library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(Matrix)
library(ggalluvial)
library(RColorBrewer)
library(viridisLite)
library(scales)
library(cowplot)

# Use Times New Roman for all text in figures
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base_dir <- "/mnt/data/scATCA"
fig_dir  <- file.path(base_dir, "04_figures/stage1")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Macaron / pastel palette ----
cond_palette <- c(
  "ND_F"  = "#C084FC",   # light purple
  "ND_M"  = "#60A5FA",   # light blue
  "T2D_F" = "#F472B6",   # pink
  "T2D_M" = "#FACC15"    # yellow
)

sex_palette <- c(
  "F" = "#F9A8D4",       # pastel pink
  "M" = "#93C5FD"        # pastel blue
)

disease_palette <- c(
  "ND"  = "#60A5FA",
  "T2D" = "#F472B6"
)

modality_palette <- c(
  "RNA"  = "#A78BFA",    # purple
  "ATAC" = "#FCD34D"     # yellow
)

# 13-colour macaron palette for clusters
macaron13 <- c(
  "#C084FC", "#F472B6", "#FBBF24", "#60A5FA", "#A78BFA", "#F87171",
  "#34D399", "#818CF8", "#FB923C", "#22D3EE", "#E879F9", "#84CC16", "#94A3B8"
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

log_file <- file.path(fig_dir, "figure_generation.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Stage 1 figure generation (Macaron palette)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ============================================================================
# 1.1 scRNA-seq QC and beta-cell subset
# ============================================================================
cat("[FIG 1.1] Loading beta RNA object...\n")
beta_rna <- readRDS(file.path(base_dir, "02_scripts/stage1_data_prep/step1_scRNA_QC/results/beta_rna_qc.rds"))

# UMAP by condition
p_rna_umap_cond <- DimPlot(
  beta_rna,
  reduction = "umap",
  group.by = "condition",
  cols = cond_palette,
  pt.size = 0.5,
  label = FALSE,
  order = c("T2D_M", "T2D_F", "ND_M", "ND_F")
) +
  labs(title = "Beta cells (scRNA-seq)", subtitle = paste0("n = ", comma(ncol(beta_rna)), " cells")) +
  theme_pub() +
  theme(legend.position = "right")

ggsave_both("1.1_beta_rna_umap_condition", p_rna_umap_cond, width = 8, height = 6)

# UMAP by disease and sex
p_rna_umap_disease <- DimPlot(
  beta_rna,
  reduction = "umap",
  group.by = "diabetes_status",
  cols = disease_palette,
  pt.size = 0.5
) +
  labs(title = "Disease status") + theme_pub() + theme(legend.position = "right")

p_rna_umap_sex <- DimPlot(
  beta_rna,
  reduction = "umap",
  group.by = "Sex",
  cols = sex_palette,
  pt.size = 0.5
) +
  labs(title = "Sex") + theme_pub() + theme(legend.position = "right")

ggsave_both("1.1_beta_rna_umap_disease_sex", p_rna_umap_disease + p_rna_umap_sex, width = 12, height = 5)

# Clustering UMAP
n_clust <- length(unique(beta_rna$seurat_clusters))
clust_cols <- setNames(macaron13[1:n_clust], sort(unique(beta_rna$seurat_clusters)))

p_rna_umap_clusters <- DimPlot(
  beta_rna,
  reduction = "umap",
  group.by = "seurat_clusters",
  cols = clust_cols,
  pt.size = 0.5,
  label = TRUE,
  label.size = 4
) +
  labs(title = "Beta-cell sub-clusters (scRNA-seq)") +
  theme_pub() +
  theme(legend.position = "right")

ggsave_both("1.1_beta_rna_umap_clusters", p_rna_umap_clusters, width = 8, height = 6)

# QC violin by condition
qc_df <- data.frame(
  condition = beta_rna$condition,
  nFeature_RNA = beta_rna$nFeature_RNA,
  nCount_RNA = beta_rna$nCount_RNA,
  percent.mt = beta_rna$percent.mt
) %>%
  pivot_longer(cols = -condition, names_to = "metric", values_to = "value") %>%
  mutate(
    metric = factor(metric, levels = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                    labels = c("Genes detected", "UMI count", "Mitochondrial %"))
  )

p_rna_qc <- ggplot(qc_df, aes(x = condition, y = value, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black") +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "scRNA-seq beta-cell QC metrics", x = "Condition", y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

ggsave_both("1.1_beta_rna_qc_violin", p_rna_qc, width = 12, height = 4.5)

# Cell count / donor count summary bar
rna_summary <- data.frame(
  condition = names(table(beta_rna$condition)),
  cells = as.numeric(table(beta_rna$condition))
)
rna_summary$donors <- sapply(rna_summary$condition, function(cond) {
  length(unique(beta_rna$Library[beta_rna$condition == cond]))
})

p_rna_counts <- ggplot(rna_summary, aes(x = condition, y = cells, fill = condition)) +
  geom_col(color = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%d\n(%d donors)", cells, donors)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = cond_palette) +
  scale_y_continuous(labels = comma) +
  labs(title = "Beta-cell counts per condition (scRNA-seq)", x = "Condition", y = "Cells") +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

ggsave_both("1.1_beta_rna_cell_counts", p_rna_counts, width = 7, height = 5)

# ============================================================================
# 1.2 Beta-cell annotation / purity
# ============================================================================
cat("[FIG 1.2] Beta marker and purity plots...\n")

# Beta marker feature plot (manual ggplot to avoid FeaturePlot S4 issues)
beta_markers <- c("INS", "MAFA", "PDX1", "NKX6-1")
umap_coords <- as.data.frame(Embeddings(beta_rna, reduction = "umap"))
colnames(umap_coords) <- c("UMAP_1", "UMAP_2")

marker_plots <- lapply(beta_markers, function(gene) {
  expr <- as.vector(GetAssayData(beta_rna, assay = "RNA", layer = "data")[gene, ])
  df <- data.frame(umap_coords, expression = expr)
  ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = expression)) +
    geom_point(size = 0.3, alpha = 0.8) +
    scale_color_gradient(low = "lightgrey", high = "#A855F7", name = gene) +
    labs(title = gene) +
    theme_pub() +
    theme(legend.position = "right")
})
p_markers <- wrap_plots(marker_plots, ncol = 2) +
  plot_annotation(title = "Beta-cell marker expression (scRNA-seq)", theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave_both("1.2_beta_cell_marker_features", p_markers, width = 10, height = 8)

# Beta purity stats
purity_df <- data.frame(
  condition = beta_rna$condition,
  INS = as.vector(GetAssayData(beta_rna, assay = "RNA", layer = "data")["INS", ])
) %>%
  group_by(condition) %>%
  summarise(
    ins_pos_rate = mean(INS > 0),
    mean_ins = mean(INS),
    .groups = "drop"
  )

p_purity <- ggplot(purity_df, aes(x = condition, y = ins_pos_rate, fill = condition)) +
  geom_col(color = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f%%", ins_pos_rate * 100)), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = cond_palette) +
  scale_y_continuous(labels = percent, limits = c(0, 1.05)) +
  labs(title = expression("INS"^"+"~"beta-cell purity"), x = "Condition", y = "Proportion of INS+ cells") +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

ggsave_both("1.2_beta_cell_purity", p_purity, width = 7, height = 5)

# Cluster proportion by condition
clust_prop <- data.frame(
  cluster = beta_rna$seurat_clusters,
  condition = beta_rna$condition
) %>%
  group_by(condition, cluster) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")),
    cluster = factor(cluster, levels = sort(unique(beta_rna$seurat_clusters)))
  )

p_clust_prop <- ggplot(clust_prop, aes(x = condition, y = prop, fill = cluster)) +
  geom_col(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = clust_cols) +
  scale_y_continuous(labels = percent) +
  labs(title = "Beta-cell cluster composition per condition", x = "Condition", y = "Proportion") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

ggsave_both("1.2_beta_cluster_proportion", p_clust_prop, width = 8, height = 5)

rm(beta_rna)
gc()

# ============================================================================
# 1.3 snATAC-seq QC and beta-cell subset
# ============================================================================
cat("[FIG 1.3] Loading labelled beta ATAC object...\n")
beta_atac <- readRDS(file.path(base_dir, "02_scripts/stage1_data_prep/step3_label_transfer/results/beta_atac_labeled.rds"))

p_atac_umap_cond <- DimPlot(
  beta_atac,
  reduction = "umap",
  group.by = "condition",
  cols = cond_palette,
  pt.size = 0.5,
  label = FALSE
) +
  labs(title = "Beta cells (snATAC-seq)", subtitle = paste0("n = ", comma(ncol(beta_atac)), " cells")) +
  theme_pub() +
  theme(legend.position = "right")

ggsave_both("1.3_beta_atac_umap_condition", p_atac_umap_cond, width = 8, height = 6)

p_atac_umap_sex <- DimPlot(
  beta_atac,
  reduction = "umap",
  group.by = "Sex",
  cols = sex_palette,
  pt.size = 0.5
) +
  labs(title = "Sex") + theme_pub() + theme(legend.position = "right")

ggsave_both("1.3_beta_atac_umap_sex", p_atac_umap_sex, width = 7, height = 6)

atac_qc_df <- data.frame(
  condition = beta_atac$condition,
  nCount_ATAC = beta_atac$nCount_ATAC,
  nFeature_ATAC = beta_atac$nFeature_ATAC,
  TSS.enrichment = beta_atac$TSS.enrichment
) %>%
  pivot_longer(cols = -condition, names_to = "metric", values_to = "value") %>%
  mutate(
    metric = factor(metric, levels = c("nCount_ATAC", "nFeature_ATAC", "TSS.enrichment"),
                    labels = c("Fragments in peaks", "Peaks detected", "TSS enrichment"))
  )

p_atac_qc <- ggplot(atac_qc_df, aes(x = condition, y = value, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black") +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "snATAC-seq beta-cell QC metrics", x = "Condition", y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

ggsave_both("1.3_beta_atac_qc_violin", p_atac_qc, width = 10, height = 4.5)

p_atac_scatter <- ggplot(
  data.frame(
    nCount_ATAC = beta_atac$nCount_ATAC,
    TSS.enrichment = beta_atac$TSS.enrichment,
    FRiP = beta_atac$FRiP,
    condition = beta_atac$condition
  ),
  aes(x = nCount_ATAC, y = TSS.enrichment, color = FRiP)
) +
  geom_point(size = 1.2, alpha = 0.6) +
  geom_hline(yintercept = 2.5, linetype = "dashed", color = "#F472B6") +
  geom_vline(xintercept = 1000, linetype = "dashed", color = "#F472B6") +
  scale_color_viridis_c(option = "C", labels = percent) +
  facet_wrap(~ condition) +
  labs(
    title = "snATAC-seq beta-cell QC scatter",
    x = "Fragments in peaks",
    y = "TSS enrichment",
    color = "FRiP"
  ) +
  theme_pub()

ggsave_both("1.3_beta_atac_qc_scatter", p_atac_scatter, width = 10, height = 5)

rm(beta_atac)
gc()

# ============================================================================
# 1.4 Donor-level label transfer (RNA -> ATAC)
# ============================================================================
cat("[FIG 1.4] Label transfer mapping...\n")
map_df <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step3_label_transfer/results/atac_rna_donor_mapping.csv")) %>%
  mutate(
    sex_label = ifelse(Sex == "F", "Female", "Male"),
    condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M"))
  )

# Alluvial plot
alluv_df <- map_df %>%
  select(atac_sample, sex_label, condition) %>%
  pivot_longer(cols = -atac_sample, names_to = "stage", values_to = "stratum") %>%
  mutate(stage = factor(stage, levels = c("atac_sample", "sex_label", "condition"),
                        labels = c("ATAC sample", "Sex", "Condition")))

# Build a named colour vector for all strata
sample_cols <- setNames(rep("#D1D5DB", nrow(map_df)), sort(map_df$atac_sample))
stratum_cols <- c(
  sample_cols,
  "Female" = sex_palette["F"],
  "Male"   = sex_palette["M"],
  "ND_F"   = cond_palette["ND_F"],
  "ND_M"   = cond_palette["ND_M"],
  "T2D_F"  = cond_palette["T2D_F"],
  "T2D_M"  = cond_palette["T2D_M"]
)

p_alluvial <- ggplot(
  alluv_df,
  aes(x = stage, stratum = stratum, alluvium = atac_sample, fill = stratum, label = stratum)
) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "darkgrey", alpha = 0.6) +
  geom_stratum(color = "black", linewidth = 0.2) +
  geom_text(stat = "stratum", size = 2.5) +
  scale_x_discrete(expand = c(0.05, 0.05)) +
  scale_fill_manual(values = stratum_cols) +
  labs(title = "ATAC sample to sex to condition mapping", x = NULL, y = "Samples") +
  theme_pub() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

ggsave_both("1.4_label_transfer_alluvial", p_alluvial, width = 10, height = 7)

# Mapping table as a tidy heatmap
map_heat <- map_df %>%
  mutate(atac_sample = factor(atac_sample, levels = rev(sort(atac_sample))))

p_map_heat <- ggplot(map_heat, aes(x = condition, y = atac_sample, fill = condition)) +
  geom_tile(color = "white") +
  geom_text(aes(label = paste(Sex, "\n", ancestry, "\n", age, "y")), size = 2.5, color = "black") +
  scale_fill_manual(values = cond_palette) +
  labs(title = "Donor metadata mapped to ATAC samples", x = "Condition", y = "ATAC sample") +
  theme_pub() +
  theme(legend.position = "none", axis.text = element_text(size = 8))

ggsave_both("1.4_label_transfer_heatmap", p_map_heat, width = 6, height = 8)

# ============================================================================
# 1.5 Metacell construction
# ============================================================================
cat("[FIG 1.5] Metacell summary...\n")
mc_meta_rna <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/metacell_metadata_rna.csv")) %>%
  mutate(modality = "RNA", condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")))
mc_meta_atac <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/metacell_metadata_atac.csv")) %>%
  mutate(modality = "ATAC", condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")))
pair_meta <- read.csv(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/metacell_pair_metadata.csv")) %>%
  mutate(condition = factor(condition, levels = c("ND_F", "ND_M", "T2D_F", "T2D_M")))

mc_combined <- bind_rows(mc_meta_rna, mc_meta_atac) %>%
  mutate(modality = factor(modality, levels = c("RNA", "ATAC")))

p_mc_cond <- ggplot(mc_combined, aes(x = condition, fill = modality)) +
  geom_bar(position = position_dodge(), color = "black", linewidth = 0.2) +
  scale_fill_manual(values = modality_palette) +
  labs(title = "Metacells per condition", x = "Condition", y = "Metacells") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

ggsave_both("1.5_metacells_per_condition", p_mc_cond, width = 8, height = 5)

p_mc_size <- ggplot(mc_combined, aes(x = modality, y = n_cells, fill = modality)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black") +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#F472B6") +
  scale_fill_manual(values = modality_palette) +
  labs(title = "Cells per metacell", x = "Modality", y = "Cells per metacell") +
  theme_pub() +
  theme(legend.position = "none")

ggsave_both("1.5_metacell_size_distribution", p_mc_size, width = 6, height = 5)

p_pair_size <- ggplot(pair_meta, aes(x = rna_n_cells, y = atac_n_cells, color = condition)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = cond_palette) +
  labs(
    title = "RNA vs ATAC cells per matched metacell pair",
    x = "RNA cells per metacell",
    y = "ATAC cells per metacell"
  ) +
  theme_pub() +
  theme(legend.position = "right")

ggsave_both("1.5_matched_pair_size_scatter", p_pair_size, width = 7, height = 6)

# PCA of matched RNA pseudobulk
pb_rna_matched <- readRDS(file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build/results/pseudobulk_rna_matched.rds"))
lib_size <- colSums(pb_rna_matched)
logcpm <- log2(pb_rna_matched / lib_size * 1e6 + 1)
var_gene <- apply(logcpm, 1, var)
top_genes <- names(sort(var_gene, decreasing = TRUE))[1:2000]
pca_mat <- t(as.matrix(logcpm[top_genes, , drop = FALSE]))
pca <- prcomp(pca_mat, scale. = TRUE)
pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  mutate(
    pair_id = rownames(.),
    condition = pair_meta$condition[match(pair_id, pair_meta$pair_id)],
    donor = pair_meta$donor[match(pair_id, pair_meta$pair_id)]
  )

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = cond_palette) +
  labs(
    title = "Pseudobulk RNA PCA of matched metacells",
    subtitle = "Top 2000 variable genes, log2(CPM+1)",
    x = sprintf("PC1 (%.1f%%)", 100 * pca$sdev[1]^2 / sum(pca$sdev^2)),
    y = sprintf("PC2 (%.1f%%)", 100 * pca$sdev[2]^2 / sum(pca$sdev^2))
  ) +
  theme_pub() +
  theme(legend.position = "right")

ggsave_both("1.5_metacell_rna_pca", p_pca, width = 8, height = 6)

# Combined multi-panel summary
p_combined <- (
  (p_mc_cond + p_mc_size) /
  (p_pair_size + p_pca)
) +
  plot_annotation(title = "Metacell construction QC (Stage 1.5)", theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave_both("1.5_metacell_summary_combined", p_combined, width = 14, height = 11)

rm(pb_rna_matched, logcpm, pca_mat)
gc()

cat("\n================================================\n")
cat("  Stage 1 figure generation finished:", format(Sys.time()), "\n")
cat("  Figures saved to:", fig_dir, "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
