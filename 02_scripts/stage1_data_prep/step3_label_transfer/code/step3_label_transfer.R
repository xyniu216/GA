# scATCA Stage 1 - Step 3: Donor-level label transfer (RNA -> ATAC)
# Environment: micromamba scatca env (R 4.4)

set.seed(42)

library(Seurat)
library(Signac)
library(qs)
library(dplyr)

base_dir <- "/mnt/nfs_scATAT/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step3_label_transfer")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")

dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step3_label_transfer.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 3: Label transfer (RNA -> ATAC)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Load beta objects from previous steps ----
rna_path <- file.path(base_dir, "02_scripts/stage1_data_prep/step1_scRNA_QC/results/beta_rna_qc.qs")
atac_path <- file.path(base_dir, "02_scripts/stage1_data_prep/step2_snATAC_QC/results/beta_atac_qc.qs")

cat("[INFO] Loading beta RNA object:\n")
cat("  ", rna_path, "\n")
beta_rna <- qread(rna_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Beta RNA cells:", ncol(beta_rna), "\n\n")

cat("[INFO] Loading beta ATAC object:\n")
cat("  ", atac_path, "\n")
beta_atac <- qread(atac_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Beta ATAC cells:", ncol(beta_atac), "\n\n")

# ---- Build donor-level metadata map from RNA ----
cat("[INFO] Building donor-level metadata map from RNA\n")
required_cols <- c("Library", "diabetes_status", "Sex", "ancestry", "age", "bmi")
missing_cols <- setdiff(required_cols, colnames(beta_rna@meta.data))
if (length(missing_cols) > 0) {
  cat("[WARN] Missing columns in RNA metadata:", paste(missing_cols, collapse = ", "), "\n")
}

donor_map <- beta_rna@meta.data %>%
  group_by(Library) %>%
  summarise(
    diabetes_status = first(na.omit(diabetes_status)),
    Sex = first(na.omit(Sex)),
    ancestry = first(na.omit(ancestry)),
    age = first(na.omit(age)),
    bmi = first(na.omit(bmi)),
    rna_beta_cells = n(),
    .groups = "drop"
  )
cat("  Donors in beta RNA:", nrow(donor_map), "\n")
print(as.data.frame(donor_map))
cat("\n")

# ---- Map labels to ATAC by sample ----
cat("[INFO] Mapping labels to ATAC by sample (ATAC$sample -> RNA$Library)\n")
map_idx <- match(beta_atac$sample, donor_map$Library)
n_matched <- sum(!is.na(map_idx))
n_unmatched <- sum(is.na(map_idx))
cat("  Matched samples:", n_matched, "cells\n")
cat("  Unmatched samples:", n_unmatched, "cells\n\n")

if (n_unmatched > 0) {
  cat("[WARN] Unmatched ATAC samples:\n")
  print(unique(beta_atac$sample[is.na(map_idx)]))
  cat("\n")
}

beta_atac$diabetes_status <- donor_map$diabetes_status[map_idx]
beta_atac$Sex <- donor_map$Sex[map_idx]
beta_atac$ancestry <- donor_map$ancestry[map_idx]
beta_atac$age <- donor_map$age[map_idx]
beta_atac$bmi <- donor_map$bmi[map_idx]
beta_atac$rna_donor <- donor_map$Library[map_idx]

# Standardize condition label
beta_atac$condition <- paste0(beta_atac$diabetes_status, "_", beta_atac$Sex)
beta_atac$condition <- gsub(" ", "", beta_atac$condition)
beta_atac$condition <- gsub("T2DM", "T2D", beta_atac$condition)
beta_atac$condition <- gsub("Female", "F", beta_atac$condition)
beta_atac$condition <- gsub("Male", "M", beta_atac$condition)

# ---- Save label-transfer mapping ----
mapping_df <- data.frame(
  atac_sample = beta_atac$sample,
  rna_donor = beta_atac$rna_donor,
  condition = beta_atac$condition,
  diabetes_status = beta_atac$diabetes_status,
  Sex = beta_atac$Sex,
  ancestry = beta_atac$ancestry,
  age = beta_atac$age,
  bmi = beta_atac$bmi
) %>%
  distinct() %>%
  arrange(atac_sample)

mapping_csv <- file.path(res_dir, "atac_rna_donor_mapping.csv")
write.csv(mapping_df, mapping_csv, row.names = FALSE)
cat("[INFO] Saved donor mapping CSV:\n")
cat("  ", mapping_csv, "\n\n")

# ---- Save labelled ATAC object ----
labeled_atac_path <- file.path(res_dir, "beta_atac_labeled.qs")
qsave(beta_atac, labeled_atac_path, nthreads = 4)
cat("[INFO] Saved labelled beta ATAC object:\n")
cat("  ", labeled_atac_path, "\n")
cat("  Size:", round(file.size(labeled_atac_path) / 1024^3, 2), "GB\n\n")

# ---- Summary tables ----
cat("[INFO] Beta ATAC condition distribution:\n")
print(table(beta_atac$condition, useNA = "ifany"))
cat("\n")

cat("[INFO] Beta ATAC cells per sample x condition:\n")
print(table(beta_atac$sample, beta_atac$condition, useNA = "ifany"))
cat("\n")

# Save summary CSV
summary_df <- data.frame(
  Metric = c(
    "ATAC_beta_labeled_cells",
    "ATAC_beta_labeled_samples",
    "ATAC_beta_ND_F_samples",
    "ATAC_beta_ND_M_samples",
    "ATAC_beta_T2D_F_samples",
    "ATAC_beta_T2D_M_samples",
    "ATAC_beta_ND_F_cells",
    "ATAC_beta_ND_M_cells",
    "ATAC_beta_T2D_F_cells",
    "ATAC_beta_T2D_M_cells"
  ),
  Value = c(
    sum(!is.na(beta_atac$condition)),
    length(unique(beta_atac$sample[!is.na(beta_atac$condition)])),
    sum(mapping_df$condition == "ND_F", na.rm = TRUE),
    sum(mapping_df$condition == "ND_M", na.rm = TRUE),
    sum(mapping_df$condition == "T2D_F", na.rm = TRUE),
    sum(mapping_df$condition == "T2D_M", na.rm = TRUE),
    sum(beta_atac$condition == "ND_F", na.rm = TRUE),
    sum(beta_atac$condition == "ND_M", na.rm = TRUE),
    sum(beta_atac$condition == "T2D_F", na.rm = TRUE),
    sum(beta_atac$condition == "T2D_M", na.rm = TRUE)
  )
)
summary_csv <- file.path(res_dir, "step3_summary.csv")
write.csv(summary_df, summary_csv, row.names = FALSE)
cat("[INFO] Saved summary CSV:\n")
cat("  ", summary_csv, "\n\n")

# ---- Session info ----
cat("[INFO] Session info:\n")
print(sessionInfo())

cat("\n================================================\n")
cat("  Step 3 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
