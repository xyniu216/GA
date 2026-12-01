# scATCA Stage 1 - Step 2: snATAC-seq QC and beta-cell subset
# Environment: micromamba scatca env (R 4.4)
#
# Memory-robust version: combine beta selection and QC into a single subset
# so that the full 52k-cell object is not copied twice.

set.seed(42)

library(Seurat)
library(Signac)
library(qs)
library(ggplot2)
library(patchwork)

base_dir <- "/mnt/nfs_scATAT/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step2_snATAC_QC")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")

dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step2_snATAC_QC.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 2: snATAC-seq QC + beta-cell subset\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Load data ----
atac_path <- file.path(
  base_dir,
  "01_data/raw/snATAC_seq_GSE266405/hm.integrated.dfree.macs2.chromvarmacs2.conns.qs"
)
cat("[INFO] Loading snATAC-seq object...\n")
cat("  File:", atac_path, "\n")
cat("  Size:", round(file.size(atac_path) / 1024^3, 2), "GB\n")

atac_obj <- qread(atac_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Total cells:", ncol(atac_obj), "\n")
cat("  Total peaks:", nrow(atac_obj), "\n")
cat("  Metadata columns:", ncol(atac_obj@meta.data), "\n\n")

cat("[INFO] Key metadata columns:\n")
cat("  donor: sample\n")
cat("  sex: sex\n")
cat("  celltype: celltype\n")
cat("  ATAC default assay:", DefaultAssay(atac_obj), "\n\n")

# ---- Pre-QC stats ----
cat("[INFO] Pre-QC statistics:\n")
cat("  median TSS.enrichment:", median(atac_obj$TSS.enrichment, na.rm = TRUE), "\n")
cat("  median nCount_ATAC:", median(atac_obj$nCount_ATAC, na.rm = TRUE), "\n")
cat("  median nFeature_ATAC:", median(atac_obj$nFeature_ATAC, na.rm = TRUE), "\n")
cat("  median FRiP:", median(atac_obj$FRiP, na.rm = TRUE), "\n\n")

# ---- Combined QC + beta subset (memory efficient) ----
cat("[INFO] Applying QC filters and beta selection in one step\n")
cat("  Filters: TSS.enrichment > 2.5, nCount_ATAC > 1000, celltype == 'beta'\n")
beta_atac <- subset(
  atac_obj,
  subset = celltype == "beta" & TSS.enrichment > 2.5 & nCount_ATAC > 1000
)
cat("  Post-QC beta cells:", ncol(beta_atac), "\n")
cat("  Removed cells:", ncol(atac_obj) - ncol(beta_atac), "\n\n")

# Drop large/unnecessary assays to reduce object size and memory
assays_to_keep <- c("macs2", "RNA")
assays_present <- names(beta_atac@assays)
for (a in setdiff(assays_present, assays_to_keep)) {
  beta_atac[[a]] <- NULL
  cat("  Dropped assay:", a, "\n")
}
cat("\n")

# Default to macs2 peaks
DefaultAssay(beta_atac) <- "macs2"

# ---- Per-sample stats ----
beta_meta <- beta_atac@meta.data
sample_cell_table <- table(beta_meta$sample)
sample_sex_table <- table(beta_meta$sample, beta_meta$sex)

cat("[INFO] Beta ATAC cells per sample:\n")
print(sample_cell_table)
cat("\n[INFO] Beta ATAC sex per sample:\n")
print(sample_sex_table)
cat("\n")

# ---- Save beta ATAC object ----
beta_atac_path <- file.path(res_dir, "beta_atac_qc.qs")
qsave(beta_atac, beta_atac_path, nthreads = 4)
cat("[INFO] Saved beta ATAC QC object:\n")
cat("  ", beta_atac_path, "\n")
cat("  Size:", round(file.size(beta_atac_path) / 1024^3, 2), "GB\n\n")

# ---- QC plots ----
if (all(c("TSS.enrichment", "nCount_ATAC", "nFeature_ATAC") %in% colnames(beta_atac@meta.data))) {
  # Violin plot with clean theme
  qc_plot <- VlnPlot(
    beta_atac,
    features = c("nCount_ATAC", "nFeature_ATAC", "TSS.enrichment"),
    ncol = 3,
    pt.size = 0,
    cols = c("nCount_ATAC" = "#A78BFA", "nFeature_ATAC" = "#60A5FA", "TSS.enrichment" = "#FACC15")
  ) &
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    filename = file.path(fig_dir, "beta_atac_qc_violin.pdf"),
    plot = qc_plot,
    width = 12, height = 4
  )
  ggsave(
    filename = file.path(fig_dir, "beta_atac_qc_violin.png"),
    plot = qc_plot,
    width = 12, height = 4, dpi = 300
  )
  cat("[INFO] Saved QC violin plot\n")

  # Scatter plot of TSS enrichment vs fragment count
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
    scale_color_viridis_c(option = "C") +
    labs(
      title = "snATAC-seq beta-cell QC",
      subtitle = sprintf("n = %d cells", nrow(scatter_df)),
      x = "Fragments in peaks (nCount_ATAC)",
      y = "TSS enrichment"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    )

  ggsave(
    filename = file.path(fig_dir, "beta_atac_qc_scatter.pdf"),
    plot = p_scatter,
    width = 8, height = 6
  )
  ggsave(
    filename = file.path(fig_dir, "beta_atac_qc_scatter.png"),
    plot = p_scatter,
    width = 8, height = 6, dpi = 300
  )
  cat("[INFO] Saved QC scatter plot\n\n")
}

# ---- Summary CSV ----
summary_df <- data.frame(
  Metric = c(
    "ATAC_total_cells",
    "ATAC_beta_cells",
    "ATAC_beta_samples",
    "ATAC_beta_female_cells",
    "ATAC_beta_male_cells",
    "ATAC_beta_median_TSS",
    "ATAC_beta_median_nCount",
    "ATAC_beta_median_nFeature",
    "ATAC_beta_median_FRiP"
  ),
  Value = c(
    ncol(atac_obj),
    ncol(beta_atac),
    length(unique(beta_atac$sample)),
    sum(beta_atac$sex == "female", na.rm = TRUE),
    sum(beta_atac$sex == "male", na.rm = TRUE),
    median(beta_atac$TSS.enrichment, na.rm = TRUE),
    median(beta_atac$nCount_ATAC, na.rm = TRUE),
    median(beta_atac$nFeature_ATAC, na.rm = TRUE),
    median(beta_atac$FRiP, na.rm = TRUE)
  )
)
summary_csv <- file.path(res_dir, "step2_summary.csv")
write.csv(summary_df, summary_csv, row.names = FALSE)
cat("[INFO] Saved summary CSV:\n")
cat("  ", summary_csv, "\n\n")

# ---- Session info ----
cat("[INFO] Session info:\n")
print(sessionInfo())

cat("\n================================================\n")
cat("  Step 2 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
