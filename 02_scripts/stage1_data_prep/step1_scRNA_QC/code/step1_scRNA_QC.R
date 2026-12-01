# scATCA Stage 1 - Step 1: scRNA-seq QC and beta-cell subset
# Environment: micromamba scatca env (R 4.4)

set.seed(42)

library(Seurat)
library(qs)
library(ggplot2)
library(patchwork)

base_dir <- "/mnt/nfs_scATAT/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step1_scRNA_QC")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")

dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step1_scRNA_QC.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 1: scRNA-seq QC + beta-cell subset\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Load data ----
rna_path <- file.path(base_dir, "01_data/raw/scRNA_seq_GSE266291/processed_rna.qs")
cat("[INFO] Loading scRNA-seq object...\n")
cat("  File:", rna_path, "\n")
cat("  Size:", round(file.size(rna_path) / 1024^3, 2), "GB\n")

rna_obj <- qread(rna_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Total cells:", ncol(rna_obj), "\n")
cat("  Total genes:", nrow(rna_obj), "\n\n")

# ---- Standardize condition label ----
rna_obj$condition <- paste0(rna_obj$diabetes_status, "_", rna_obj$Sex)
rna_obj$condition <- gsub(" ", "", rna_obj$condition)
rna_obj$condition <- gsub("T2DM", "T2D", rna_obj$condition)
rna_obj$condition <- gsub("Female", "F", rna_obj$condition)
rna_obj$condition <- gsub("Male", "M", rna_obj$condition)

cat("[INFO] Key metadata columns:\n")
cat("  donor: Library\n")
cat("  sex: Sex\n")
cat("  disease: diabetes_status\n")
cat("  celltype: celltype_qadir\n\n")

# ---- Pre-QC stats ----
cat("[INFO] Pre-QC statistics:\n")
cat("  median percent.mt:", median(rna_obj$percent.mt), "%\n")
cat("  median nFeature_RNA:", median(rna_obj$nFeature_RNA), "\n")
cat("  median nCount_RNA:", median(rna_obj$nCount_RNA), "\n\n")

cat("[INFO] Condition distribution (all cells):\n")
print(table(rna_obj$condition))
cat("\n")

# ---- QC filters (Regner et al. standards) ----
cat("[INFO] Applying QC filters: percent.mt < 20, 500 < nFeature_RNA < 8000\n")
rna_qc <- subset(
  rna_obj,
  subset = percent.mt < 20 & nFeature_RNA > 500 & nFeature_RNA < 8000
)
cat("  Post-QC cells:", ncol(rna_qc), "\n")
cat("  Removed cells:", ncol(rna_obj) - ncol(rna_qc), "\n\n")

# ---- Beta-cell subset ----
cat("[INFO] Subsetting beta cells (celltype_qadir == 'beta')\n")
beta_rna <- subset(rna_qc, subset = celltype_qadir == "beta")
cat("  Beta cells:", ncol(beta_rna), "\n\n")

# ---- Per-condition donor counts ----
beta_meta <- beta_rna@meta.data
beta_donor_table <- table(beta_meta$condition, beta_meta$Library)
beta_donor_per_condition <- apply(beta_donor_table > 0, 1, sum)
beta_cell_per_condition <- table(beta_meta$condition)

cat("[INFO] Beta cells: donors per condition\n")
print(beta_donor_per_condition)
cat("\n[INFO] Beta cells: cells per condition\n")
print(beta_cell_per_condition)
cat("\n")

# ---- Save beta RNA object ----
beta_rna_path <- file.path(res_dir, "beta_rna_qc.qs")
qsave(beta_rna, beta_rna_path, nthreads = 4)
cat("[INFO] Saved beta RNA QC object:\n")
cat("  ", beta_rna_path, "\n")
cat("  Size:", round(file.size(beta_rna_path) / 1024^3, 2), "GB\n\n")

# ---- QC violin plot ----
qc_plot <- VlnPlot(
  beta_rna,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3,
  pt.size = 0
)
ggsave(
  filename = file.path(fig_dir, "beta_rna_qc_violin.pdf"),
  plot = qc_plot,
  width = 12, height = 4
)
cat("[INFO] Saved QC violin plot:\n")
cat("  ", file.path(fig_dir, "beta_rna_qc_violin.pdf"), "\n\n")

# ---- Summary CSV ----
summary_df <- data.frame(
  Metric = c(
    "RNA_total_cells",
    "RNA_QC_cells",
    "RNA_QC_removed_cells",
    "RNA_beta_cells",
    "RNA_beta_ND_F_donors",
    "RNA_beta_ND_M_donors",
    "RNA_beta_T2D_F_donors",
    "RNA_beta_T2D_M_donors",
    "RNA_beta_ND_F_cells",
    "RNA_beta_ND_M_cells",
    "RNA_beta_T2D_F_cells",
    "RNA_beta_T2D_M_cells"
  ),
  Value = c(
    ncol(rna_obj),
    ncol(rna_qc),
    ncol(rna_obj) - ncol(rna_qc),
    ncol(beta_rna),
    as.numeric(beta_donor_per_condition["ND_F"]),
    as.numeric(beta_donor_per_condition["ND_M"]),
    as.numeric(beta_donor_per_condition["T2D_F"]),
    as.numeric(beta_donor_per_condition["T2D_M"]),
    as.numeric(beta_cell_per_condition["ND_F"]),
    as.numeric(beta_cell_per_condition["ND_M"]),
    as.numeric(beta_cell_per_condition["T2D_F"]),
    as.numeric(beta_cell_per_condition["T2D_M"])
  )
)
summary_csv <- file.path(res_dir, "step1_summary.csv")
write.csv(summary_df, summary_csv, row.names = FALSE)
cat("[INFO] Saved summary CSV:\n")
cat("  ", summary_csv, "\n\n")

# ---- Session info ----
cat("[INFO] Session info:\n")
print(sessionInfo())

cat("\n================================================\n")
cat("  Step 1 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
