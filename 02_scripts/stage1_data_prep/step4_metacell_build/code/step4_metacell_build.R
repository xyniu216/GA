# scATCA Stage 1 - Step 4: Metacell (pseudobulk) construction
# Environment: micromamba scatca env (R 4.4)
#
# Strategy:
#   - Within each donor, cells are shuffled and split into metacells of
#     ~target_size cells each.
#   - Pseudobulk counts are computed per metacell by summing raw counts.
#   - RNA and ATAC metacells are independently built, then aligned by
#     donor + metacell index for downstream paired analyses.

set.seed(42)

library(Seurat)
library(Signac)
library(qs)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)

base_dir <- "/mnt/nfs_scATAT/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step4_metacell_build")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")
proc_dir <- file.path(base_dir, "01_data/processed")

dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(proc_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step4_metacell_build.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 4: Metacell construction\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

TARGET_SIZE <- 100

# ---- Load labelled beta objects ----
rna_path  <- file.path(base_dir, "02_scripts/stage1_data_prep/step1_scRNA_QC/results/beta_rna_qc.qs")
atac_path <- file.path(base_dir, "02_scripts/stage1_data_prep/step3_label_transfer/results/beta_atac_labeled.qs")

cat("[INFO] Loading beta RNA object:\n")
cat("  ", rna_path, "\n")
beta_rna <- qread(rna_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Beta RNA cells:", ncol(beta_rna), "\n\n")

cat("[INFO] Loading labelled beta ATAC object:\n")
cat("  ", atac_path, "\n")
beta_atac <- qread(atac_path, use_alt_rep = TRUE, nthreads = 1)
cat("  Beta ATAC cells:", ncol(beta_atac), "\n")
cat("  ATAC conditions:", paste(sort(unique(beta_atac$condition)), collapse = ", "), "\n\n")

# Drop ATAC cells without a matched condition (should be none after Step 3)
n_na <- sum(is.na(beta_atac$condition))
if (n_na > 0) {
  cat("[WARN] Dropping", n_na, "ATAC cells with NA condition\n\n")
  beta_atac <- beta_atac[, !is.na(beta_atac$condition)]
}

# ---- Helper: assign metacells per donor ----
assign_metacells <- function(obj, donor_col, target_size = 100, seed = 42) {
  set.seed(seed)
  meta <- obj@meta.data
  donor_vec <- meta[[donor_col]]
  names(donor_vec) <- rownames(meta)

  df <- data.frame(
    cell = names(donor_vec),
    donor = donor_vec,
    condition = meta$condition,
    stringsAsFactors = FALSE
  )

  df <- df %>%
    group_by(donor) %>%
    mutate(
      n_cells = n(),
      n_mc = max(1, floor(n_cells / target_size)),
      rand = sample(n()),
      mc_idx = (rand %% n_mc) + 1,
      metacell_id = paste0(donor, "_mc", mc_idx)
    ) %>%
    ungroup()

  df
}

# ---- Helper: compute pseudobulk counts from a Seurat object ----
compute_pseudobulk <- function(obj, membership, assay_name, layer_name = "counts") {
  # Retrieve counts matrix (features x cells)
  if (inherits(obj[[assay_name]], "StdAssay")) {
    counts <- LayerData(obj, assay = assay_name, layer = layer_name)
  } else {
    counts <- GetAssayData(obj, assay = assay_name, layer = layer_name)
  }

  cells <- colnames(obj)
  mc_ids <- unique(membership$metacell_id)

  j <- match(membership$cell, cells)
  i <- match(membership$metacell_id, mc_ids)

  memb <- sparseMatrix(
    i = i,
    j = j,
    x = 1,
    dims = c(length(mc_ids), length(cells)),
    dimnames = list(mc_ids, cells)
  )

  # features x cells %*% cells x metacells = features x metacells
  pb <- counts %*% t(memb)
  pb
}

# ---- RNA metacells ----
cat("[INFO] Building RNA metacells (target size =", TARGET_SIZE, "cells)\n")
mem_rna <- assign_metacells(beta_rna, donor_col = "Library", target_size = TARGET_SIZE, seed = 42)
pb_rna <- compute_pseudobulk(beta_rna, mem_rna, assay_name = "RNA", layer_name = "counts")

cat("  RNA metacells:", ncol(pb_rna), "\n")
cat("  RNA features:", nrow(pb_rna), "\n\n")

mc_meta_rna <- mem_rna %>%
  group_by(metacell_id, donor, condition) %>%
  summarise(
    n_cells = n(),
    mean_nFeature_RNA = mean(beta_rna$nFeature_RNA[match(cell, colnames(beta_rna))]),
    mean_percent_mt = mean(beta_rna$percent.mt[match(cell, colnames(beta_rna))]),
    .groups = "drop"
  )

# ---- ATAC metacells ----
cat("[INFO] Building ATAC metacells (target size =", TARGET_SIZE, "cells)\n")
mem_atac <- assign_metacells(beta_atac, donor_col = "sample", target_size = TARGET_SIZE, seed = 42)
pb_atac <- compute_pseudobulk(beta_atac, mem_atac, assay_name = "macs2", layer_name = "counts")

cat("  ATAC metacells:", ncol(pb_atac), "\n")
cat("  ATAC peaks:", nrow(pb_atac), "\n\n")

mc_meta_atac <- mem_atac %>%
  group_by(metacell_id, donor, condition) %>%
  summarise(
    n_cells = n(),
    mean_nCount_ATAC = mean(beta_atac$nCount_ATAC[match(cell, colnames(beta_atac))]),
    mean_TSS_enrichment = mean(beta_atac$TSS.enrichment[match(cell, colnames(beta_atac))]),
    .groups = "drop"
  )

# ---- Align RNA/ATAC metacells by donor + metacell index ----
cat("[INFO] Aligning RNA and ATAC metacells\n")

parse_mc <- function(meta) {
  meta %>%
    mutate(
      donor = sub("_mc[0-9]+$", "", metacell_id),
      mc_idx = as.integer(sub(".*_mc", "", metacell_id)),
      pair_id = paste0(donor, "_mc", mc_idx)
    )
}

mc_meta_rna_p <- parse_mc(mc_meta_rna) %>% mutate(modality = "RNA")
mc_meta_atac_p <- parse_mc(mc_meta_atac) %>% mutate(modality = "ATAC")

common_pairs <- intersect(mc_meta_rna_p$pair_id, mc_meta_atac_p$pair_id)
cat("  Common RNA-ATAC metacell pairs:", length(common_pairs), "\n")
cat("  RNA-only metacells:", nrow(mc_meta_rna_p) - length(common_pairs), "\n")
cat("  ATAC-only metacells:", nrow(mc_meta_atac_p) - length(common_pairs), "\n\n")

pb_rna_matched <- pb_rna[, common_pairs, drop = FALSE]
pb_atac_matched <- pb_atac[, common_pairs, drop = FALSE]

pair_meta <- data.frame(
  pair_id = common_pairs,
  donor = mc_meta_rna_p$donor[match(common_pairs, mc_meta_rna_p$pair_id)],
  condition = mc_meta_rna_p$condition[match(common_pairs, mc_meta_rna_p$pair_id)],
  rna_n_cells = mc_meta_rna_p$n_cells[match(common_pairs, mc_meta_rna_p$pair_id)],
  atac_n_cells = mc_meta_atac_p$n_cells[match(common_pairs, mc_meta_atac_p$pair_id)]
)

# ---- Save outputs ----
qsave(pb_rna, file.path(res_dir, "pseudobulk_rna.qs"), nthreads = 4)
qsave(pb_atac, file.path(res_dir, "pseudobulk_atac.qs"), nthreads = 4)
qsave(pb_rna_matched, file.path(res_dir, "pseudobulk_rna_matched.qs"), nthreads = 4)
qsave(pb_atac_matched, file.path(res_dir, "pseudobulk_atac_matched.qs"), nthreads = 4)

write.csv(mc_meta_rna, file.path(res_dir, "metacell_metadata_rna.csv"), row.names = FALSE)
write.csv(mc_meta_atac, file.path(res_dir, "metacell_metadata_atac.csv"), row.names = FALSE)
write.csv(pair_meta, file.path(res_dir, "metacell_pair_metadata.csv"), row.names = FALSE)

# Consolidated metacell object for downstream Stage 2 model 3
metacell_beta <- list(
  pb_rna = pb_rna,
  pb_atac = pb_atac,
  pb_rna_matched = pb_rna_matched,
  pb_atac_matched = pb_atac_matched,
  meta_rna = mc_meta_rna,
  meta_atac = mc_meta_atac,
  meta_pair = pair_meta,
  target_size = TARGET_SIZE
)
qsave(metacell_beta, file.path(proc_dir, "metacell_beta.qs"), nthreads = 4)

cat("[INFO] Saved pseudobulk matrices, metadata, and consolidated metacell object\n")
cat("  RNA all metacells:", ncol(pb_rna), "\n")
cat("  ATAC all metacells:", ncol(pb_atac), "\n")
cat("  Matched pairs:", length(common_pairs), "\n")
cat("  Consolidated object:", file.path(proc_dir, "metacell_beta.qs"), "\n\n")

# ---- Summary CSV ----
summary_df <- data.frame(
  Metric = c(
    "RNA_beta_cells",
    "RNA_metacells",
    "ATAC_beta_cells",
    "ATAC_metacells",
    "Matched_metacell_pairs",
    "RNA_matched_cells",
    "ATAC_matched_cells",
    "Median_cells_per_RNA_metacell",
    "Median_cells_per_ATAC_metacell",
    "Median_cells_per_matched_RNA_metacell",
    "Median_cells_per_matched_ATAC_metacell"
  ),
  Value = c(
    ncol(beta_rna),
    ncol(pb_rna),
    ncol(beta_atac),
    ncol(pb_atac),
    length(common_pairs),
    sum(pair_meta$rna_n_cells),
    sum(pair_meta$atac_n_cells),
    median(mc_meta_rna$n_cells),
    median(mc_meta_atac$n_cells),
    median(pair_meta$rna_n_cells),
    median(pair_meta$atac_n_cells)
  )
)
summary_csv <- file.path(res_dir, "step4_summary.csv")
write.csv(summary_df, summary_csv, row.names = FALSE)
cat("[INFO] Saved summary CSV:\n")
cat("  ", summary_csv, "\n\n")

# ---- Figures ----
cat("[INFO] Generating figures\n")

cond_palette <- c(
  "ND_F"  = "#C084FC",
  "ND_M"  = "#60A5FA",
  "T2D_F" = "#F472B6",
  "T2D_M" = "#FACC15"
)

p1 <- ggplot(mc_meta_rna, aes(x = condition, fill = condition)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "RNA metacells per condition", x = "Condition", y = "Metacells") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

p2 <- ggplot(mc_meta_atac, aes(x = condition, fill = condition)) +
  geom_bar(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cond_palette) +
  labs(title = "ATAC metacells per condition", x = "Condition", y = "Metacells") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

p3 <- ggplot(mc_meta_rna, aes(x = n_cells)) +
  geom_histogram(bins = 30, fill = "#A78BFA", color = "white") +
  geom_vline(xintercept = TARGET_SIZE, linetype = "dashed", color = "#F472B6") +
  labs(title = "RNA cells per metacell", x = "Cells per metacell", y = "Count") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

p4 <- ggplot(mc_meta_atac, aes(x = n_cells)) +
  geom_histogram(bins = 30, fill = "#FCD34D", color = "white") +
  geom_vline(xintercept = TARGET_SIZE, linetype = "dashed", color = "#F472B6") +
  labs(title = "ATAC cells per metacell", x = "Cells per metacell", y = "Count") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

combined <- (p1 + p2) / (p3 + p4) +
  plot_annotation(title = "Metacell construction summary", theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(
  filename = file.path(fig_dir, "metacell_summary.pdf"),
  plot = combined,
  width = 12, height = 10
)
ggsave(
  filename = file.path(fig_dir, "metacell_summary.png"),
  plot = combined,
  width = 12, height = 10, dpi = 300
)
cat("  Saved:", file.path(fig_dir, "metacell_summary.png"), "\n\n")

# ---- Session info ----
cat("[INFO] Session info:\n")
print(sessionInfo())

cat("\n================================================\n")
cat("  Step 4 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
