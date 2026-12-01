# Debug script: run up to RunSVD and inspect LSI structure
set.seed(42)
library(Seurat)
library(Signac)
library(qs)
library(dplyr)
library(Matrix)

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step5_gse169453_integration")
res_dir  <- file.path(step_dir, "results")
log_dir  <- file.path(step_dir, "logs")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(log_dir, "step5_debug_lsi.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("Loading beta_atac_qc...\n")
beta_atac_qc <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step2_snATAC_QC/results/beta_atac_qc.qs"),
  use_alt_rep = TRUE, nthreads = 1)
cat("GSE266405 beta cells:", ncol(beta_atac_qc), "\n")

# Use a tiny subset of cells for speed
counts266 <- GetAssayData(beta_atac_qc, assay = "macs2", layer = "counts")
counts266 <- counts266[1:5000, 1:500]
meta266 <- data.frame(cell = colnames(counts266), dataset = "GSE266405", donor = "D1", condition = "ND_F", sex = "F", stringsAsFactors = FALSE)
rownames(meta266) <- meta266$cell
obj266 <- CreateSeuratObject(counts = counts266, assay = "ATAC", meta.data = meta266)

# Simulate GSE169453 with random data at same peaks
counts169 <- counts266[, 1:500]
meta169 <- data.frame(cell = colnames(counts169), dataset = "GSE169453", donor = "D2", condition = "T2D_M", sex = "M", stringsAsFactors = FALSE)
rownames(meta169) <- meta169$cell
obj169 <- CreateSeuratObject(counts = counts169, assay = "ATAC", meta.data = meta169)

beta_merged <- merge(obj266, obj169)
beta_merged <- JoinLayers(beta_merged)
cat("Merged cells:", ncol(beta_merged), "\n")

beta_merged <- RunTFIDF(beta_merged)
beta_merged <- FindTopFeatures(beta_merged, min.cutoff = "q5")
beta_merged <- RunSVD(beta_merged, n = 30)

lsi <- beta_merged[["lsi"]]
cat("LSI cell.embeddings dims:", paste(dim(lsi@cell.embeddings), collapse = " x "), "\n")
cat("LSI feature.loadings dims:", paste(dim(lsi@feature.loadings), collapse = " x "), "\n")
cat("LSI key:", lsi@key, "\n")
cat("LSI assay.used:", lsi@assay.used, "\n")

cat("Scale.data layer present:", "scale.data" %in% Layers(beta_merged, assay = "ATAC"), "\n")

qsave(beta_merged, file.path(res_dir, "debug_beta_merged_preharmony.qs"), nthreads = 2)
cat("Saved debug object\n")
sink(type = "output"); sink(type = "message")
close(con)
