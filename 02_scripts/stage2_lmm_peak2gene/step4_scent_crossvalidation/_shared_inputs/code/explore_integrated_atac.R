# Exploration: structure of integrated beta ATAC object + barcode matching to GSE200044
set.seed(42)
suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(Signac)
  library(Matrix)
})

base_dir <- "/mnt/data/scATCA"
log_file <- file.path(base_dir, "02_scripts/stage7_extensions/A_association/common/logs/explore_integrated_atac.log")
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("Started:", format(Sys.time()), "\n")

obj <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step5_gse169453_integration/results/beta_atac_integrated.qs"),
  nthreads = 4)
cat("class:", class(obj), " cells:", ncol(obj), "\n")
cat("assays:", paste(names(obj@assays), collapse = ", "), "\n")
cat("meta cols:", paste(colnames(obj@meta.data), collapse = ", "), "\n")

for (nm in names(obj@assays)) {
  a <- obj@assays[[nm]]
  cat("--- assay:", nm, " class:", class(a), "\n")
  if (inherits(a, "ChromatinAssay")) {
    cat("  nfeatures:", length(a@ranges), "\n")
    cat("  feature ex:", paste(head(rownames(a), 3), collapse = " | "), "\n")
    cat("  has counts:", !is.null(a@counts), " has data:", !is.null(a@data), "\n")
    if (!is.null(a@counts)) cat("  counts dim:", paste(dim(a@counts), collapse = "x"), "\n")
  } else {
    cat("  nfeatures:", nrow(a), " ex:", paste(head(rownames(a), 3), collapse = " | "), "\n")
  }
}

# donor / barcode structure
md <- obj@meta.data
donor_col <- intersect(c("donor", "Library", "sample", "orig.ident"), colnames(md))[1]
cat("donor col:", donor_col, "\n")
cat("head cell names:", paste(head(colnames(obj), 5), collapse = " | "), "\n")
print(table(md[[donor_col]], useNA = "ifany")[1:40])

# MM cells and barcode check vs GSE200044
mm_donors <- c("MM122","MM51","MM109","MM60","MM88","MM97","MM89","MM110","MM123","MM59","MM95","MM98")
cells_mm <- colnames(obj)[md[[donor_col]] %in% mm_donors]
cat("MM cells in object:", length(cells_mm), "\n")
cat("MM cell barcode ex:", paste(head(cells_mm, 5), collapse = " | "), "\n")

gse_dir <- file.path(base_dir, "01_data/external_datasets/GSE200044/processed_matrix")
rna_bc <- read.delim(file.path(gse_dir, "beta_RNA.barcodes"), header = FALSE, stringsAsFactors = FALSE)[, 1]
atac_bc <- read.delim(file.path(gse_dir, "beta_ATAC_500bp.barcodes"), header = FALSE, stringsAsFactors = FALSE)[, 1]
cat("GSE200044 RNA cells:", length(rna_bc), " ATAC cells:", length(atac_bc), "\n")

# map MM -> short ID
gse169453_meta <- read.csv(file.path(base_dir, "01_data/external_datasets/GSE169453_donor_metadata.csv"), stringsAsFactors = FALSE)
short_col <- intersect(c("Short.ID","ID"), colnames(gse169453_meta))[1]
mm_map <- setNames(gse169453_meta[[short_col]][gse169453_meta$donor %in% mm_donors],
                   gse169453_meta$donor[gse169453_meta$donor %in% mm_donors])
cat("MM->short:", paste(paste(names(mm_map), mm_map, sep="="), collapse=", "), "\n")

# check prefix presence in object cell names and GSE200044 barcodes
for (d in mm_donors) {
  sid <- mm_map[d]
  n_obj <- sum(grepl(sid, cells_mm, fixed = TRUE))
  # 10x barcode suffix after last dash/underscore patterns
  cat(sprintf("%s (%s): object cells w/ shortID=%d; GSE200044 RNA cells=%d\n",
      d, sid, n_obj, sum(startsWith(rna_bc, paste0(sid, "_")))))
}

# direct barcode overlap: strip object cell names to 10x barcode and compare
strip_to_10x <- function(x) sub("-[0-9]+$", "", sub("^[^_#]+[_#]", "", x))
obj_bc10 <- strip_to_10x(cells_mm)
rna_bc10 <- sub("-[0-9]+$", "", sub("^[^_]+_", "", rna_bc))
cat("stripped overlap (any MM cell vs any RNA cell):", length(intersect(obj_bc10, rna_bc10)), "\n")

# candidate peaks present in each assay?
cp <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
upeaks <- unique(cp$peak)
for (nm in names(obj@assays)) {
  a <- obj@assays[[nm]]
  if (inherits(a, "ChromatinAssay")) {
    rn <- GRangesToString(a@ranges)
    cat("assay", nm, ": candidate peaks found:", sum(upeaks %in% rn), "/", length(upeaks), "\n")
  }
}

cat("Finished:", format(Sys.time()), "\n")
sink(type = "output"); sink(type = "message"); close(con)
