# Stage 2 Step 0: Build integrated metacell with gene activity as expr proxy
# Strategy B: use Signac-style GeneActivity computed on pseudobulk ATAC peaks

set.seed(42)

library(Seurat)
library(Signac)
library(qs)
library(dplyr)
library(Matrix)
library(GenomicRanges)
library(rtracklayer)
library(scales)

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell")
res_dir  <- file.path(step_dir, "results")
fig_dir  <- file.path(step_dir, "figures")
log_dir  <- file.path(step_dir, "logs")
for (d in c(res_dir, fig_dir, log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step0_build_integrated_metacell_expr.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Stage 2 Step 0: Build integrated metacell with gene activity\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Load data ----
cat("[INFO] Loading integrated ATAC pseudobulk and metadata\n")
pb_atac <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step5_gse169453_integration/results/pseudobulk_beta_integrated.qs"),
  nthreads = 2)
meta_atac <- read.csv(file.path(base_dir,
  "02_scripts/stage1_data_prep/step5_gse169453_integration/results/metacell_beta_integrated_metadata.csv"),
  stringsAsFactors = FALSE)
rownames(meta_atac) <- meta_atac$metacell_id

cat("  ATAC pseudobulk:", nrow(pb_atac), "peaks x", ncol(pb_atac), "metacells\n")
cat("  Metadata rows:", nrow(meta_atac), "\n")

# Ensure column order matches
meta_atac <- meta_atac[colnames(pb_atac), ]

# ---- Load hg38 gene annotation ----
cat("[INFO] Loading GENCODE v19 gene annotation lifted to hg38\n")
genes <- readRDS(file.path(base_dir, "reference/hg38_genome/gencode.v19.lifted_to_hg38.genes.rds"))
cat("  Genes:", length(genes), "\n")

# ---- Compute gene activity on pseudobulk ATAC ----
cat("[INFO] Computing gene activity (gene body + promoter +/- 2kb)\n")

# gene region: promoter (TSS +/- 2kb) + gene body
make_gene_region <- function(g) {
  gr <- GRanges(
    seqnames = seqnames(g),
    ranges = IRanges(
      start = pmax(1, start(g) - 2000L),
      end = end(g) + 2000L
    ),
    strand = strand(g),
    gene_name = g$gene_name,
    gene_id = g$gene_id
  )
  # if multiple transcripts/genes same name, merge
  gr
}

gene_regions <- make_gene_region(genes)
# collapse by gene_name (some genes have multiple entries)
gene_regions <- split(gene_regions, gene_regions$gene_name)
gene_regions <- reduce(gene_regions)
gene_names <- names(gene_regions)

# peaks GRanges
peak_names <- rownames(pb_atac)
peak_parts <- strsplit(peak_names, "[-:]")
# peak format: chr-start-end (with dash separator)
peak_chr <- sapply(peak_parts, `[`, 1)
peak_start <- as.integer(sapply(peak_parts, `[`, 2))
peak_end <- as.integer(sapply(peak_parts, `[`, 3))
peaks_gr <- GRanges(seqnames = peak_chr,
                    ranges = IRanges(start = peak_start, end = peak_end))

# find overlaps between peaks and gene regions
hits <- findOverlaps(peaks_gr, gene_regions)

# build sparse gene x metacell activity matrix
peak_idx <- queryHits(hits)
gene_idx <- subjectHits(hits)
n_genes <- length(gene_regions)
n_mcs <- ncol(pb_atac)

# use sparse aggregation
A <- sparseMatrix(
  i = gene_idx,
  j = peak_idx,
  x = 1,
  dims = c(n_genes, length(peaks_gr)),
  dimnames = list(gene_names, peak_names)
)

pb_expr <- A %*% pb_atac
cat("  Gene activity matrix:", nrow(pb_expr), "genes x", ncol(pb_expr), "metacells\n")

# ---- Normalization ----
cat("[INFO] Normalizing ATAC and gene activity\n")

# ATAC: log1p(CPM)
atac_lib_size <- colSums(pb_atac)
atac_triplet <- summary(pb_atac)
atac_triplet$x <- log1p(atac_triplet$x / atac_lib_size[atac_triplet$j] * 1e6)
norm_atac <- sparseMatrix(
  i = atac_triplet$i, j = atac_triplet$j, x = atac_triplet$x,
  dims = dim(pb_atac), dimnames = dimnames(pb_atac)
)

# Gene activity: log1p(CPM)
expr_lib_size <- colSums(pb_expr)
expr_triplet <- summary(pb_expr)
expr_triplet$x <- log1p(expr_triplet$x / expr_lib_size[expr_triplet$j] * 1e6)
norm_expr <- sparseMatrix(
  i = expr_triplet$i, j = expr_triplet$j, x = expr_triplet$x,
  dims = dim(pb_expr), dimnames = dimnames(pb_expr)
)

# Convert to dense matrices for LMM (metacells x features)
# For Model 3 LMM, we need vectors per pair; dense is fine
atac_mat <- as.matrix(t(norm_atac))
expr_mat <- as.matrix(t(norm_expr))

cat("  ATAC matrix dims (metacells x peaks):", dim(atac_mat), "\n")
cat("  Expr matrix dims (metacells x genes):", dim(expr_mat), "\n")

# ---- Save integrated metacell object ----
cat("[INFO] Saving integrated metacell with expr proxy\n")
metacell_integrated <- list(
  pb_atac = pb_atac,
  pb_expr = pb_expr,
  atac_mat = atac_mat,
  expr_mat = expr_mat,
  norm_atac = norm_atac,
  norm_expr = norm_expr,
  meta = meta_atac,
  gene_regions = gene_regions,
  peaks_gr = peaks_gr,
  note = "Integrated GSE266405 + GSE169453 beta snATAC with gene activity as expr proxy"
)
qsave(metacell_integrated, file.path(res_dir, "metacell_beta_integrated_with_expr.qs"), nthreads = 4)

# Also save a flattened csv of metadata
write.csv(meta_atac, file.path(res_dir, "metacell_beta_integrated_with_expr_metadata.csv"), row.names = FALSE)

# Save normalized matrices as qs for fast loading
qsave(norm_atac, file.path(res_dir, "norm_atac_metacell.qs"), nthreads = 4)
qsave(norm_expr, file.path(res_dir, "norm_expr_metacell.qs"), nthreads = 4)

cat("  Saved:", file.path(res_dir, "metacell_beta_integrated_with_expr.qs"), "\n")

# ---- Basic QC plots ----
cat("[INFO] Generating QC plots\n")
library(ggplot2)
library(patchwork)

macaron_palette <- c(
  "ND_F"  = "#C084FC", "ND_M"  = "#60A5FA", "Pre_F" = "#818CF8",
  "Pre_M" = "#34D399", "T2D_F" = "#F472B6", "T2D_M" = "#FACC15"
)

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
      axis.text = element_text(color = "black"), axis.ticks = element_line(color = "black")
    )
}

# library size comparison
lib_df <- data.frame(
  metacell = colnames(pb_atac),
  atac_lib = atac_lib_size,
  expr_lib = expr_lib_size,
  condition = meta_atac$condition
)

p_lib <- ggplot(lib_df, aes(x = atac_lib, y = expr_lib, color = condition)) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = macaron_palette) +
  scale_x_log10(labels = comma) + scale_y_log10(labels = comma) +
  labs(title = "Metacell library sizes", x = "ATAC fragments", y = "Gene activity counts") +
  theme_pub() + theme(legend.position = "right")

# condition distribution
cond_df <- meta_atac %>%
  group_by(condition) %>%
  summarise(n = n(), mean_n_cells = mean(n_cells), .groups = "drop")

p_cond <- ggplot(cond_df, aes(x = condition, y = n, fill = condition)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  geom_text(aes(label = n), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = macaron_palette) +
  labs(title = "Metacells per condition", x = "Condition", y = "Metacells") +
  theme_pub() + theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

p_combined <- p_lib + p_cond +
  plot_annotation(title = "Integrated metacell with gene activity QC",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

ggsave(file.path(fig_dir, "metacell_expr_qc.pdf"), p_combined, width = 14, height = 6)
ggsave(file.path(fig_dir, "metacell_expr_qc.png"), p_combined, width = 14, height = 6, dpi = 300)

cat("\n================================================\n")
cat("  Step 0 finished:", format(Sys.time()), "\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
