# One-off helper: convert legacy .qs objects to .rds for R>=4.6 plotting.
# Only reads existing objects and writes .rds next to them; no recompute.
suppressPackageStartupMessages({ library(qs); library(Seurat); library(Signac) })

convert <- function(qs_path) {
  rds_path <- sub("\\.qs$", ".rds", qs_path)
  if (file.exists(rds_path)) {
    cat("SKIP (rds exists):", rds_path, "\n")
    return(invisible(NULL))
  }
  cat("Reading:", qs_path, "at", format(Sys.time()), "\n")
  obj <- qread(qs_path, use_alt_rep = FALSE, nthreads = 1)
  cat("  class:", class(obj), "| object.size (GB):",
      format(object.size(obj), units = "GB"), "\n")
  cat("  Saving:", rds_path, "at", format(Sys.time()), "\n")
  saveRDS(obj, rds_path, compress = FALSE)
  cat("  Done:", rds_path, "\n")
  rm(obj); gc()
}

base <- "/mnt/data/scATCA/02_scripts/stage1_data_prep"
convert(file.path(base, "step5_gse169453_integration/results/beta_atac_integrated.qs"))
convert(file.path(base, "step3_label_transfer/results/beta_atac_labeled.qs"))
convert(file.path(base, "step1_scRNA_QC/results/beta_rna_qc.qs"))
cat("ALL DONE\n")
