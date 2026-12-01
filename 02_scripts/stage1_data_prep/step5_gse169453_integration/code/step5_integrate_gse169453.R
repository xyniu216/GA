# scATCA Stage 1 - Step 5: Integrate GSE169453 T2D snATAC with GSE266405 ND snATAC
# Environment: scatca env (R 4.4)
# Strategy:
#   - GSE169453 is hg19, liftOver peaks to hg38 (pre-computed mapping)
#   - GSE266405 only has ND snATAC; GSE169453 adds ND/Pre/T2D donors
#   - Use authors' cell clustering (leiden) + marker accessibility to label beta cells
#   - Subset both beta objects to common peaks and merge
#   - Harmony correction by dataset, UMAP, donor-stratified metacells

set.seed(42)

library(Seurat)
library(Signac)
library(qs)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)
library(harmony)
library(rtracklayer)
library(GenomicRanges)

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step5_gse169453_integration")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")
ext_dir  <- file.path(base_dir, "01_data/external_datasets/GSE169453")
proc_dir <- file.path(base_dir, "01_data/processed")

for (d in c(res_dir, fig_dir, log_dir, proc_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step5_integrate_gse169453.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 5: Integrate GSE169453 + GSE266405 snATAC\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Parameters ----
MAT_DIR <- file.path(base_dir, "01_data/10x_filtered_matrix")
MIN_CELLS_PER_DONOR <- 50
N_LSI <- 50
HARMONY_VARS <- "dataset"
TARGET_MC_SIZE <- 100

# ---- Marker genes (hg19) for cell-type scoring ----
marker_genes <- list(
  beta = c("INS", "IAPP", "PDX1", "NKX6-1", "MAFA"),
  alpha = c("GCG", "ARX", "IRX2"),
  delta = c("SST", "HHEX"),
  gamma = c("PPY"),
  acinar = c("PRSS1", "CPA1", "AMY2A"),
  ductal = c("KRT19", "SOX9", "CFTR"),
  endothelial = c("PECAM1", "VWF", "CD34"),
  stellate = c("COL1A1", "COL1A2", "PDGFRB"),
  immune = c("PTPRC", "CD3D", "CD79A")
)

cat("[INFO] Loading GENCODE v19 gene annotation for marker scoring\n")
gtf_file <- file.path(base_dir, "reference/hg38_genome/gencode.v19.annotation.gtf.gz")
gtf <- read.table(gzfile(gtf_file), sep = "\t", stringsAsFactors = FALSE,
                  comment.char = "#", quote = "", nrows = -1)
colnames(gtf) <- c("seqname", "source", "feature", "start", "end",
                   "score", "strand", "frame", "attribute")
gtf_genes <- gtf[gtf$feature == "gene", ]
# extract gene_name
extract_attr <- function(x, key) {
  m <- regmatches(x, regexpr(paste0(key, " \"([^\"]+)\""), x))
  sub(paste0(key, " \"([^\"]+)\""), "\\1", m)
}
gtf_genes$gene_name <- extract_attr(gtf_genes$attribute, "gene_name")

marker_gr_list <- lapply(names(marker_genes), function(ct) {
  genes <- marker_genes[[ct]]
  gsub <- gtf_genes[gtf_genes$gene_name %in% genes, ]
  if (nrow(gsub) == 0) return(NULL)
  # promoter + gene body +/- 2kb
  starts <- pmax(1, gsub$start - 2000L)
  ends <- gsub$end + 2000L
  GRanges(seqnames = gsub$seqname, ranges = IRanges(start = starts, end = ends))
})
names(marker_gr_list) <- names(marker_genes)
marker_gr_list <- marker_gr_list[!sapply(marker_gr_list, is.null)]
cat("  Cell types with marker gene annotation:", paste(names(marker_gr_list), collapse = ", "), "\n")

# ---- Load metadata ----
cat("[INFO] Loading GSE169453 donor metadata\n")
meta169 <- read.csv(file.path(base_dir, "01_data/external_datasets/GSE169453_donor_metadata.csv"), stringsAsFactors = FALSE)
meta169$donor_clean <- gsub("_", "", meta169$donor)
meta169$diabetes_status_clean <- ifelse(meta169$Sample.Description.Name == "Pre", "Pre",
                                        meta169$Sample.Description.Name)
meta169$diabetes_status_clean <- gsub("Non", "ND", meta169$diabetes_status_clean)
meta169$condition <- paste0(meta169$diabetes_status_clean, "_", meta169$Gender)
meta169$condition <- gsub("Female", "F", meta169$condition)
meta169$condition <- gsub("Male", "M", meta169$condition)
rownames(meta169) <- meta169$donor_clean

cat("[INFO] Loading GSE169453 cell annotation\n")
cell_anno <- read.csv(file.path(ext_dir, "GSE169453_cell_annotation.csv.gz"), stringsAsFactors = FALSE)
cell_anno$donor_clean <- cell_anno$donor
cell_anno$barcode_full <- sub("-1$", "", cell_anno$index)
cell_anno$leiden <- as.integer(cell_anno$leiden)

cat("[INFO] Loading peak liftOver mapping\n")
peak_info <- qread(file.path(ext_dir, "GSE169453_peak_liftover.qs"), nthreads = 1)
mapping <- peak_info$mapping
# choose one best GSE266405 target per GSE169453 source peak (max overlap)
best_mapping <- mapping %>%
  group_by(gse169_peak_hg19) %>%
  slice_max(overlap_width, n = 1, with_ties = FALSE) %>%
  ungroup()
best_src2tgt <- setNames(best_mapping$gse266_peak, best_mapping$gse169_peak_hg19)
cat("  Best mapping pairs:", nrow(best_mapping), "\n")
cat("  Unique source peaks:", length(best_src2tgt), "\n")

# ---- Helper functions ----
read_donor_atac <- function(donor_dir) {
  dpath <- file.path(MAT_DIR, donor_dir)
  counts <- readMM(file.path(dpath, "matrix.mtx"))
  counts <- as(counts, "CsparseMatrix")
  barcodes <- readLines(file.path(dpath, "barcodes.tsv"))
  barcodes <- sub("-1$", "", barcodes)
  bed <- read.table(file.path(dpath, "peaks.bed"), stringsAsFactors = FALSE,
                    header = FALSE, sep = "\t", comment.char = "")
  peak_names <- paste0(bed[, 1], "-", bed[, 2] + 1, "-", bed[, 3])
  rownames(counts) <- peak_names
  colnames(counts) <- barcodes
  peaks_gr <- GRanges(seqnames = bed[, 1],
                      ranges = IRanges(start = bed[, 2] + 1, end = bed[, 3]))
  list(counts = counts, peaks_gr = peaks_gr, barcodes = barcodes, peak_names = peak_names)
}

score_cells_by_markers <- function(counts, peaks_gr, marker_gr_list) {
  score_mat <- sapply(names(marker_gr_list), function(ct) {
    gene_gr <- marker_gr_list[[ct]]
    gene_scores <- sapply(seq_along(gene_gr), function(k) {
      hits <- findOverlaps(peaks_gr, gene_gr[k])
      src_rows <- queryHits(hits)
      if (length(src_rows) == 0) return(rep(0, ncol(counts)))
      as.vector(log1p(colMeans(counts[src_rows, , drop = FALSE])))
    })
    if (is.null(dim(gene_scores))) gene_scores <- matrix(gene_scores, ncol = 1)
    rowMeans(gene_scores)
  })
  colnames(score_mat) <- names(marker_gr_list)
  score_mat
}

# ---- First pass: score all cells and collect leiden clusters ----
cat("\n[INFO] First pass: marker scoring and leiden collection\n")
donor_dirs <- list.dirs(MAT_DIR, full.names = FALSE, recursive = FALSE)
cat("  Donor directories:", length(donor_dirs), "\n")

score_list <- list()
leiden_list <- list()
dono_vec <- character()

for (d in donor_dirs) {
  donor_clean <- gsub("_", "", d)
  cat("  Scoring donor:", donor_clean, "\n")
  dat <- read_donor_atac(d)
  # full barcode with donor prefix
  full_barcodes <- paste0(donor_clean, "_", dat$barcodes)
  # leiden from annotation
  leiden_map <- setNames(cell_anno$leiden[match(full_barcodes, cell_anno$barcode_full)], full_barcodes)
  leiden_map[is.na(leiden_map)] <- -1L
  # scores
  scores <- score_cells_by_markers(dat$counts, dat$peaks_gr, marker_gr_list)
  rownames(scores) <- full_barcodes
  score_list[[donor_clean]] <- scores
  leiden_list[[donor_clean]] <- leiden_map
  rm(dat, scores); gc()
}

all_scores <- do.call(rbind, score_list)
all_leiden <- unlist(leiden_list, use.names = FALSE)
names(all_leiden) <- unlist(lapply(leiden_list, names), use.names = FALSE)
all_donor <- sub("_[^_]+$", "", names(all_leiden))
cat("  Total cells scored:", nrow(all_scores), "\n")

# Assign cell type per leiden cluster by mean marker score
cluster_score <- aggregate(all_scores, by = list(leiden = all_leiden), FUN = mean, na.rm = TRUE)
cluster_pred <- cluster_score$leiden
cluster_ct <- apply(cluster_score[, -1, drop = FALSE], 1, function(x) {
  if (all(is.na(x))) return(NA_character_)
  colnames(cluster_score)[-1][which.max(x)]
})
leiden2ct <- setNames(cluster_ct, as.character(cluster_pred))
leiden2ct["-1"] <- NA_character_

cell_ct <- leiden2ct[as.character(all_leiden)]
# fallback: if leiden missing, assign by max score per cell
na_idx <- is.na(cell_ct)
if (any(na_idx)) {
  cell_ct[na_idx] <- colnames(all_scores)[max.col(all_scores[na_idx, , drop = FALSE], ties.method = "first")]
}
cat("  Predicted cell type distribution:\n")
print(table(cell_ct, useNA = "ifany"))

beta_idx <- which(cell_ct == "beta")
beta_barcodes <- names(all_leiden)[beta_idx]
beta_by_donor <- split(beta_barcodes, sub("_[^_]+$", "", beta_barcodes))
cat("  Beta cells total:", length(beta_barcodes), "\n")

# ---- Determine common target peaks ----
cat("\n[INFO] Determining common target peaks\n")
beta_atac_qc <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step2_snATAC_QC/results/beta_atac_qc.qs"),
  use_alt_rep = TRUE, nthreads = 1)
cat("  GSE266405 beta cells:", ncol(beta_atac_qc), "\n")
peaks266 <- rownames(beta_atac_qc)
target_peaks <- intersect(unique(best_mapping$gse266_peak), peaks266)
target_peaks <- sort(target_peaks)
cat("  Common target peaks:", length(target_peaks), "\n")

# ---- Second pass: build GSE169453 beta matrix at common peaks ----
cat("\n[INFO] Second pass: aggregating GSE169453 beta cells to common peaks\n")

target_peak_idx <- setNames(seq_along(target_peaks), target_peaks)
n_target <- length(target_peaks)

beta_counts_list <- list()
beta_meta_list <- list()

for (d in donor_dirs) {
  donor_clean <- gsub("_", "", d)
  beta_bc <- beta_by_donor[[donor_clean]]
  if (is.null(beta_bc) || length(beta_bc) < 1) {
    cat("  No beta cells for donor:", donor_clean, "\n")
    next
  }
  cat("  Aggregating donor:", donor_clean, " beta cells:", length(beta_bc), "\n")
  dat <- read_donor_atac(d)
  full_barcodes <- paste0(donor_clean, "_", dat$barcodes)
  # subset beta cells
  col_keep <- match(beta_bc, full_barcodes)
  col_keep <- col_keep[!is.na(col_keep)]
  if (length(col_keep) == 0) {
    rm(dat); gc(); next
  }
  counts_beta <- dat$counts[, col_keep, drop = FALSE]
  # map source peaks to target peaks
  target_idx <- target_peak_idx[best_src2tgt[dat$peak_names]]
  src_keep <- which(!is.na(target_idx))
  if (length(src_keep) == 0) {
    rm(dat, counts_beta); gc(); next
  }
  tgt_idx <- target_idx[src_keep]
  A <- sparseMatrix(
    i = tgt_idx,
    j = seq_along(src_keep),
    x = 1,
    dims = c(n_target, length(src_keep))
  )
  counts_mapped <- A %*% counts_beta[src_keep, , drop = FALSE]
  rownames(counts_mapped) <- target_peaks
  colnames(counts_mapped) <- full_barcodes[col_keep]
  beta_counts_list[[donor_clean]] <- counts_mapped
  # metadata
  meta_d <- meta169[donor_clean, , drop = FALSE]
  meta_cells <- data.frame(
    cell = full_barcodes[col_keep],
    donor = donor_clean,
    sex = meta_d$Gender,
    diabetes_status = meta_d$diabetes_status_clean,
    condition = meta_d$condition,
    dataset = "GSE169453",
    age = meta_d$Age,
    bmi = meta_d$BMI,
    hba1c = meta_d$HbA1c,
    celltype = "beta",
    stringsAsFactors = FALSE
  )
  meta_cells$nCount_ATAC <- as.vector(colSums(counts_beta))
  meta_cells$nFeature_ATAC <- as.vector(colSums(counts_beta > 0))
  beta_meta_list[[donor_clean]] <- meta_cells
  rm(dat, counts_beta, counts_mapped, A, meta_cells); gc()
}

beta169_counts <- do.call(cbind, beta_counts_list)
beta169_meta <- do.call(rbind, beta_meta_list)
rownames(beta169_meta) <- beta169_meta$cell
cat("  GSE169453 beta matrix:", nrow(beta169_counts), "peaks x", ncol(beta169_counts), "cells\n")

# ---- Load GSE266405 beta cells ----
cat("\n[INFO] Loading GSE266405 beta cells\n")
counts266 <- GetAssayData(beta_atac_qc, assay = "macs2", layer = "counts")
counts266 <- counts266[target_peaks[target_peaks %in% rownames(counts266)], , drop = FALSE]
cat("  GSE266405 beta cells after peak subset:", ncol(counts266), "\n")

# donor mapping
map266 <- read.csv(file.path(base_dir,
  "02_scripts/stage1_data_prep/step3_label_transfer/results/atac_rna_donor_mapping.csv"),
  stringsAsFactors = FALSE)
map266_idx <- match(beta_atac_qc$sample, map266$atac_sample)
meta266 <- data.frame(
  cell = colnames(counts266),
  donor = beta_atac_qc$sample,
  sex = map266$Sex[map266_idx],
  diabetes_status = map266$diabetes_status[map266_idx],
  condition = map266$condition[map266_idx],
  dataset = "GSE266405",
  age = as.numeric(map266$age[map266_idx]),
  bmi = as.numeric(map266$bmi[map266_idx]),
  hba1c = NA_real_,
  celltype = beta_atac_qc$celltype,
  nCount_ATAC = beta_atac_qc$nCount_ATAC,
  nFeature_ATAC = beta_atac_qc$nFeature_ATAC,
  TSS.enrichment = beta_atac_qc$TSS.enrichment,
  FRiP = beta_atac_qc$FRiP,
  stringsAsFactors = FALSE
)
rownames(meta266) <- meta266$cell

# standardize column order
std_cols <- c("cell", "donor", "sex", "diabetes_status", "condition", "dataset",
              "age", "bmi", "hba1c", "celltype", "nCount_ATAC", "nFeature_ATAC",
              "TSS.enrichment", "FRiP")
for (col in std_cols) {
  if (!col %in% colnames(beta169_meta)) beta169_meta[[col]] <- NA
  if (!col %in% colnames(meta266)) meta266[[col]] <- NA
}
beta169_meta <- beta169_meta[, std_cols]
meta266 <- meta266[, std_cols]

# Create Seurat objects (assay = ATAC)
beta169 <- CreateSeuratObject(counts = beta169_counts, assay = "ATAC", meta.data = beta169_meta)
beta266 <- CreateSeuratObject(counts = counts266, assay = "ATAC", meta.data = meta266)

# ---- Merge beta objects ----
cat("\n[INFO] Merging beta objects\n")
beta_merged <- merge(beta169, beta266)
beta_merged <- JoinLayers(beta_merged)
cat("  Merged beta cells:", ncol(beta_merged), "\n")
cat("  Merged beta peaks:", nrow(beta_merged), "\n")
cat("  Conditions:\n")
print(table(beta_merged$condition, useNA = "ifany"))

# ---- Standard ATAC workflow + Harmony ----
cat("\n[INFO] Running TF-IDF, LSI and Harmony\n")
beta_merged <- RunTFIDF(beta_merged)
beta_merged <- FindTopFeatures(beta_merged, min.cutoff = "q5")
beta_merged <- RunSVD(beta_merged, n = N_LSI)

beta_merged <- RunHarmony(
  object = beta_merged,
  group.by.vars = HARMONY_VARS,
  reduction.use = "lsi",
  reduction.save = "harmony",
  dims.use = 2:N_LSI,
  project.dim = FALSE,
  verbose = FALSE
)

beta_merged <- RunUMAP(beta_merged, reduction = "harmony", dims = 2:30, verbose = FALSE)
beta_merged <- FindNeighbors(beta_merged, reduction = "harmony", dims = 2:30, verbose = FALSE)
beta_merged <- FindClusters(beta_merged, resolution = 0.8, verbose = FALSE)

# Checkpoint after dimension reduction to avoid recomputation
cat("[INFO] Saving checkpoint after Harmony/UMAP\n")
qsave(beta_merged, file.path(res_dir, "beta_atac_integrated_checkpoint.qs"), nthreads = 4)

# ---- Build metacells ----
cat("\n[INFO] Building donor-stratified beta metacells\n")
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

compute_pseudobulk <- function(obj, membership, assay_name, layer_name = "counts") {
  counts <- LayerData(obj, assay = assay_name, layer = layer_name)
  cells <- colnames(obj)
  mc_ids <- unique(membership$metacell_id)
  j <- match(membership$cell, cells)
  i <- match(membership$metacell_id, mc_ids)
  memb <- sparseMatrix(
    i = i, j = j, x = 1,
    dims = c(length(mc_ids), length(cells)),
    dimnames = list(mc_ids, cells)
  )
  pb <- counts %*% t(memb)
  pb
}

mem_beta <- assign_metacells(beta_merged, donor_col = "donor", target_size = TARGET_MC_SIZE, seed = 42)
pb_beta <- compute_pseudobulk(beta_merged, mem_beta, assay_name = "ATAC", layer_name = "counts")

mc_meta_beta <- mem_beta %>%
  group_by(metacell_id, donor, condition) %>%
  summarise(
    n_cells = n(),
    dataset = dplyr::first(beta_merged$dataset[match(cell, colnames(beta_merged))]),
    sex = dplyr::first(beta_merged$sex[match(cell, colnames(beta_merged))]),
    diabetes_status = dplyr::first(beta_merged$diabetes_status[match(cell, colnames(beta_merged))]),
    age = dplyr::first(beta_merged$age[match(cell, colnames(beta_merged))]),
    bmi = dplyr::first(beta_merged$bmi[match(cell, colnames(beta_merged))]),
    .groups = "drop"
  )

cat("  Beta metacells:", ncol(pb_beta), "\n")
cat("  Metacell conditions:\n")
print(table(mc_meta_beta$condition, useNA = "ifany"))

# ---- Save outputs ----
cat("\n[INFO] Saving outputs\n")
qsave(beta_merged, file.path(res_dir, "beta_atac_integrated.qs"), nthreads = 4)
qsave(pb_beta, file.path(res_dir, "pseudobulk_beta_integrated.qs"), nthreads = 4)
write.csv(mc_meta_beta, file.path(res_dir, "metacell_beta_integrated_metadata.csv"), row.names = FALSE)

metacell_beta <- list(
  pb_atac = pb_beta,
  meta_atac = mc_meta_beta,
  beta_merged = beta_merged,
  target_size = TARGET_MC_SIZE,
  note = "Integrated GSE266405 (ND) + GSE169453 (ND/Pre/T2D) beta snATAC"
)
qsave(metacell_beta, file.path(proc_dir, "metacell_beta_integrated.qs"), nthreads = 4)
cat("  Saved:", file.path(proc_dir, "metacell_beta_integrated.qs"), "\n")

# ---- Figures ----
cat("\n[INFO] Generating figures\n")

macaron_palette <- c(
  "ND_F"  = "#C084FC",
  "ND_M"  = "#60A5FA",
  "Pre_F" = "#818CF8",
  "Pre_M" = "#34D399",
  "T2D_F" = "#F472B6",
  "T2D_M" = "#FACC15"
)

dataset_palette <- c("GSE266405" = "#60A5FA", "GSE169453" = "#F472B6")

p1 <- DimPlot(beta_merged, group.by = "dataset", pt.size = 0.1, reduction = "umap") +
  scale_color_manual(values = dataset_palette) +
  theme_bw(base_size = 12) +
  labs(title = "Beta cells by dataset") +
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

p2 <- DimPlot(beta_merged, group.by = "condition", pt.size = 0.15, reduction = "umap") +
  scale_color_manual(values = macaron_palette) +
  theme_bw(base_size = 12) +
  labs(title = "Beta cells by condition") +
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

p3 <- DimPlot(beta_merged, group.by = "sex", pt.size = 0.1, reduction = "umap") +
  scale_color_manual(values = c("F" = "#F9A8D4", "M" = "#93C5FD")) +
  theme_bw(base_size = 12) +
  labs(title = "Beta cells by sex") +
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

# condition proportion by dataset
prop_df <- beta_merged@meta.data %>%
  group_by(dataset, condition) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dataset) %>%
  mutate(prop = n / sum(n))

p4 <- ggplot(prop_df, aes(x = dataset, y = prop, fill = condition)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = macaron_palette) +
  labs(title = "Condition proportion by dataset", x = "Dataset", y = "Proportion") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

# donor cell count bar
dono_df <- beta_merged@meta.data %>%
  group_by(donor, condition, dataset) %>%
  summarise(n = n(), .groups = "drop")

p5 <- ggplot(dono_df, aes(x = reorder(donor, n), y = n, fill = condition)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = macaron_palette) +
  coord_flip() +
  labs(title = "Beta cells per donor", x = "Donor", y = "Cells") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

combined <- (p1 + p2) / (p3 + p4) / p5 +
  plot_annotation(title = "GSE169453 + GSE266405 beta snATAC integration",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(file.path(fig_dir, "integration_summary.pdf"), combined, width = 16, height = 18)
ggsave(file.path(fig_dir, "integration_summary.png"), combined, width = 16, height = 18, dpi = 300)

# ---- Summary ----
summary_df <- data.frame(
  Metric = c(
    "GSE169453_cells_total_est", "GSE266405_beta_cells", "Merged_beta_cells",
    "Common_peaks", "Beta_metacells",
    "ND_F_cells", "ND_M_cells", "Pre_F_cells", "Pre_M_cells",
    "T2D_F_cells", "T2D_M_cells"
  ),
  Value = c(
    length(beta_barcodes),
    ncol(beta_atac_qc),
    ncol(beta_merged),
    length(target_peaks),
    ncol(pb_beta),
    sum(beta_merged$condition == "ND_F", na.rm = TRUE),
    sum(beta_merged$condition == "ND_M", na.rm = TRUE),
    sum(beta_merged$condition == "Pre_F", na.rm = TRUE),
    sum(beta_merged$condition == "Pre_M", na.rm = TRUE),
    sum(beta_merged$condition == "T2D_F", na.rm = TRUE),
    sum(beta_merged$condition == "T2D_M", na.rm = TRUE)
  )
)
write.csv(summary_df, file.path(res_dir, "step5_summary.csv"), row.names = FALSE)
print(summary_df)

cat("\n================================================\n")
cat("  Step 5 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
