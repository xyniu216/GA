# Stage 2 Step 3 (27-donor real-RNA rerun) - Step 1: donor real-RNA expression matrix
#
# 27 donors with REAL RNA:
#   - 15 HP*/SAMN (GSE266405 ATAC <-> GSE266291 scRNA): pseudobulk from
#     beta_rna_qc.qs (same logic as step2_tophits_validation_realRNA.R)
#   - 12 MM* multiome donors (GSE169453 ATAC <-> GSE200044 multiome RNA):
#     beta cells annotated by GSE200044_multiome_beta_annotation.csv,
#     pseudobulk from the GSE200044 RNA matrix
#
# Per donor: sum RNA counts -> CPM -> log1p (same convention as ATAC axis).
# Gene set: union of genes needed = all genes in candidate_pairs.csv (63 genes).
# Donor IDs use the ATAC-side naming (MM122 etc.); joins are normalised
# (strip non-alphanumerics + uppercase).
#
# Output: results/donor_realrna_expr_27donor.csv  (27 rows x genes, no NA)

set.seed(42)

suppressPackageStartupMessages({
  library(qs)
  library(dplyr)
  library(Matrix)
  library(Seurat)
})

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor")
res_dir  <- file.path(step_dir, "results")
log_dir  <- file.path(step_dir, "logs")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step1_expr_matrix_27donor.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 1 (27-donor rerun): donor real-RNA expression matrix\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

norm_id <- function(x) gsub("[^A-Z0-9]", "", toupper(x))

# ---- 27-donor roster (ATAC-side donor IDs, verified against metacell metadata)
donor_27 <- c(
  # 15 GSE266405 (all ND)
  "HP2022801", "HP2024001", "HP2031401", "HP2105501", "HP2106201",
  "HP2107001", "HP2107901", "HP2108601", "HP2108901", "HP2110001",
  "HP2121601", "HP2123201", "HP2132801", "HP2202101", "SAMN15877725",
  # 12 GSE169453 multiome
  "MM122", "MM51",                       # T2D_F (n=2)
  "MM109", "MM60", "MM88", "MM97",       # T2D_M
  "MM89",                                # ND_F
  "MM110", "MM123", "MM59", "MM95", "MM98" # ND_M
)

# ---- Gene set: all genes from the original candidate pairs PLUS the full
# candidate gene universe (7 core + top 2000 HVG), so the expression filter
# in candidate-pair rebuilding is evaluated on real RNA for every gene ----
pairs_old <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
genes_pairs <- sort(unique(pairs_old$gene))
cat("Genes required (from candidate_pairs.csv):", length(genes_pairs), "\n")

core_genes <- c("AKT2", "ALDOA", "PDX1", "CDKN1A", "INS", "GCK", "MAFA")
cat("[INFO] Loading metacell object for the HVG gene universe\n")
mc_tmp <- qread(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = TRUE, nthreads = 2)
gene_var_full <- apply(mc_tmp$expr_mat, 2, var)
top_var_genes <- names(sort(gene_var_full, decreasing = TRUE))[1:2000]
genes_hvg <- unique(c(core_genes, top_var_genes))
rm(mc_tmp, gene_var_full); gc()
genes <- sort(unique(c(genes_pairs, genes_hvg)))
cat("Full gene set (pairs genes + 7 core + top 2000 HVG):", length(genes), "\n")

# =====================================================================
# Part A: 15 HP*/SAMN donors from beta_rna_qc.qs (GSE266291 scRNA)
# =====================================================================
cat("\n[INFO] Part A: HP*/SAMN donors from beta_rna_qc.qs\n")
rna <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step1_scRNA_QC/results/beta_rna_qc.qs"),
  use_alt_rep = TRUE, nthreads = 2)
cat("  Cells:", ncol(rna), " Genes:", nrow(rna), "\n")

counts <- GetAssayData(rna, assay = "RNA", layer = "counts")
lib_size <- colSums(counts)
cell_donor <- as.character(rna$Library)

hp_donors <- donor_27[grepl("^(HP|SAMN)", donor_27)]
cat("  HP-side donors requested:", length(hp_donors), "\n")
missing_hp <- setdiff(hp_donors, cell_donor)
if (length(missing_hp) > 0) stop("HP donors missing from RNA object: ", paste(missing_hp, collapse = ", "))

genes_hp <- intersect(genes, rownames(counts))
cat("  Genes found in HP RNA object:", length(genes_hp), "/", length(genes), "\n")
if (length(setdiff(genes, genes_hp)) > 0)
  cat("  [WARN] genes absent (HP side):", paste(setdiff(genes, genes_hp), collapse = ", "), "\n")

sub_counts <- counts[genes_hp, , drop = FALSE]
expr_hp <- sapply(hp_donors, function(d) {
  cells <- which(cell_donor == d)
  gene_sums <- Matrix::rowSums(sub_counts[, cells, drop = FALSE])
  total <- sum(lib_size[cells])
  log1p(gene_sums / total * 1e6)
})
expr_hp <- as.data.frame(t(expr_hp))
expr_hp$donor <- hp_donors
cat("  HP donor pseudobulk done:", nrow(expr_hp), "donors\n")

# =====================================================================
# Part B: 12 MM* donors from GSE200044 multiome RNA
# =====================================================================
cat("\n[INFO] Part B: MM* donors from GSE200044 multiome\n")
gse_dir <- file.path(base_dir, "01_data/external_datasets/GSE200044")

annot_file <- file.path(gse_dir, "GSE200044_multiome_beta_annotation.csv.gz")
if (!file.exists(annot_file)) {
  # fall back to uncompressed / GEO-style filename
  cand <- list.files(gse_dir, pattern = "annotation", full.names = TRUE)
  if (length(cand) > 0) annot_file <- cand[1]
}
cat("  Annotation file:", annot_file, "\n")
annot <- read.csv(annot_file, stringsAsFactors = FALSE)
cat("  Annotation rows:", nrow(annot), " cols:", paste(head(colnames(annot), 12), collapse = ", "), "\n")

# Identify cell-type, donor/barcode, and condition columns heuristically
cn <- colnames(annot)
pick_col <- function(patterns) {
  for (p in patterns) {
    hit <- grep(p, cn, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}
col_ctype <- pick_col(c("subtype", "cell_?type", "celltype", "annotation", "labels", "cluster"))
col_donor <- pick_col(c("donor", "sample", "patient", "individual"))
col_barcode <- pick_col(c("barcode", "^cell$", "^X$"))
col_disease <- pick_col(c("disease", "diabetes", "status"))
col_sex <- pick_col(c("sex", "gender"))
cat("  Picked columns: ctype=", col_ctype, " donor=", col_donor,
    " barcode=", col_barcode, " disease=", col_disease, " sex=", col_sex, "\n", sep = "")

# Beta-cell rows (annotation wording may vary: beta / Beta / B cell...)
ct_vals <- sort(unique(as.character(annot[[col_ctype]])))
cat("  Cell-type values:\n"); print(ct_vals)
beta_hits <- grep("beta|β", ct_vals, ignore.case = TRUE, value = TRUE)
cat("  Beta-like cell types:", paste(beta_hits, collapse = ", "), "\n")
annot_beta <- annot[as.character(annot[[col_ctype]]) %in% beta_hits, ]
cat("  Beta cells:", nrow(annot_beta), "\n")

# Donor values in annotation are short IDs (A0011 / C0019 / ...), NOT MM names.
# Mapping reference: GSE169453_donor_metadata.csv (donor <-> Short ID, Multiome flag)
donor_vals <- sort(unique(as.character(annot_beta[[col_donor]])))
cat("  Donors in beta annotation:", paste(donor_vals, collapse = ", "), "\n")
mm_donors <- donor_27[grepl("^MM", donor_27)]
gse169453_meta <- read.csv(file.path(base_dir,
  "01_data/external_datasets/GSE169453_donor_metadata.csv"), stringsAsFactors = FALSE)
short_col <- intersect(c("Short.ID", "ID"), colnames(gse169453_meta))[1]
cat("  Mapping table rows:", nrow(gse169453_meta), " short-id col:", short_col, "\n")
mm_meta <- gse169453_meta[gse169453_meta$donor %in% mm_donors, c("donor", short_col, "Multiome")]
print(mm_meta, row.names = FALSE)
if (any(mm_meta$Multiome != "Yes")) stop("Some of the 27-donor MM set are not multiome donors!")
match_mm <- setNames(mm_meta[[short_col]], mm_meta$donor)
# sanity: annotation donor values must contain the mapped short IDs
if (!all(match_mm %in% donor_vals)) stop("Mapped short IDs missing from annotation: ",
  paste(match_mm[!match_mm %in% donor_vals], collapse = ", "))
cat("  MM donor -> annotation short ID:\n"); print(match_mm)

# ---- Load GSE200044 processed matrix ----
# The processed_matrix tarball provides a beta-cell-only RNA matrix:
#   processed_matrix/beta_RNA.mtx + beta_RNA.genes + beta_RNA.barcodes
# Barcodes already carry the donor short-ID prefix (e.g. A0011_AAAC...-1),
# so the beta-cell annotation file serves as a cross-check only.
extract_dir <- file.path(gse_dir, "processed_matrix")
m_file <- file.path(extract_dir, "beta_RNA.mtx")
cat("  Matrix file:", m_file, " exists:", file.exists(m_file), "\n")

mm_counts <- NULL
if (file.exists(m_file)) {
  library(Matrix)
  feats <- read.delim(file.path(extract_dir, "beta_RNA.genes"), header = FALSE, stringsAsFactors = FALSE)
  mm_barcodes <- read.delim(file.path(extract_dir, "beta_RNA.barcodes"), header = FALSE, stringsAsFactors = FALSE)[, 1]
  mm_counts <- readMM(m_file)
  # NOTE: beta_RNA.mtx is stored TRANSPOSED (rows = cells, cols = genes)
  if (nrow(mm_counts) == length(mm_barcodes)) {
    rownames(mm_counts) <- mm_barcodes
    colnames(mm_counts) <- make.unique(feats[, 1])
    mm_counts <- t(mm_counts)   # -> genes x cells
  } else {
    rownames(mm_counts) <- make.unique(feats[, 1])
    colnames(mm_counts) <- mm_barcodes
  }
  mm_counts <- as(mm_counts, "dgCMatrix")
  cat("  Loaded beta_RNA.mtx: genes=", nrow(mm_counts), " cells=", ncol(mm_counts), "\n")
} else {
  stop("beta_RNA.mtx not found under ", extract_dir,
       "; fallback (10x_filtered_matrix tarball) not automated -- see download.log / README")
}

# Match annotation barcodes to matrix barcodes (cross-check only; the matrix is
# already beta-cell-only and barcodes carry the donor prefix directly).
# Annotation barcode format: "<shortID>_<10x barcode>-<suffix>" e.g. A0011_AAACAGCCACTAGGTC-1
bc_annot <- as.character(annot_beta[[col_barcode]])
strip_bc <- function(x) {
  x <- sub("^[^_]+_", "", x)      # drop donor prefix
  sub("-[0-9]+$", "", x)          # drop 10x numeric suffix
}
match_idx <- match(strip_bc(bc_annot), strip_bc(colnames(mm_counts)))
cat("  Annotation barcodes matched to matrix (cross-check):",
    sum(!is.na(match_idx)), "/", length(bc_annot), "\n")

# Per-donor pseudobulk over matrix columns selected by donor-prefix barcode
genes_mm <- intersect(genes, rownames(mm_counts))
cat("  Genes found in MM RNA matrix:", length(genes_mm), "/", length(genes), "\n")
if (length(setdiff(genes, genes_mm)) > 0)
  cat("  [WARN] genes absent (MM side):", paste(setdiff(genes, genes_mm), collapse = ", "), "\n")

lib_all <- colSums(mm_counts)
expr_mm <- sapply(mm_donors, function(d) {
  dv <- match_mm[d]
  cells <- grep(paste0("^", dv, "_"), colnames(mm_counts))
  gene_sums <- Matrix::rowSums(mm_counts[genes_mm, cells, drop = FALSE])
  total <- sum(lib_all[cells])
  log1p(gene_sums / total * 1e6)
})
expr_mm <- as.data.frame(t(expr_mm))
expr_mm$donor <- mm_donors
cat("  MM donor pseudobulk done:", nrow(expr_mm), "donors\n")
mm_cell_n <- sapply(mm_donors, function(d) sum(startsWith(colnames(mm_counts), paste0(match_mm[d], "_"))))
cat("  Cells used per MM donor:\n"); print(mm_cell_n)

# =====================================================================
# Merge: union of genes, 27 donors, no NA
# =====================================================================
cat("\n[INFO] Merging HP + MM expression\n")
all_genes <- sort(union(genes_hp, genes_mm))
mat <- matrix(0, nrow = length(donor_27), ncol = length(all_genes),
              dimnames = list(donor_27, all_genes))
for (g in genes_hp) mat[hp_donors, g] <- as.numeric(expr_hp[[g]])
for (g in genes_mm) mat[mm_donors, g] <- as.numeric(expr_mm[[g]])

out <- data.frame(donor = rownames(mat), mat, check.names = FALSE)
stopifnot(nrow(out) == 27, !any(is.na(out[, -1])))
cat("  Final matrix:", nrow(out), "donors x", ncol(out) - 1, "genes; NA count:", sum(is.na(out[, -1])), "\n")

write.csv(out, file.path(res_dir, "donor_realrna_expr_27donor.csv"), row.names = FALSE)
cat("  Saved:", file.path(res_dir, "donor_realrna_expr_27donor.csv"), "\n")

cat("\n  Per-donor condition check vs ATAC metadata:\n")
meta_mc <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr_metadata.csv"),
  stringsAsFactors = FALSE)
dinfo <- unique(meta_mc[meta_mc$donor %in% donor_27, c("donor", "condition", "dataset", "sex", "diabetes_status")])
dinfo <- dinfo[match(donor_27, dinfo$donor), ]
print(dinfo, row.names = FALSE)
cat("\n  Condition table:\n"); print(table(dinfo$condition))

cat("\n================================================\n")
cat("  Step 1 finished:", format(Sys.time()), "\n")
cat("================================================\n")
sink(type = "output")
sink(type = "message")
close(con)
