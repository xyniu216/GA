# 00_export_data.R — one-off export of census / donor matrices to Python-friendly formats
# Run: Rscript=/root/yes/envs/r45/bin/Rscript, R_LIBS_USER=/mnt/data/scATCA/software/Rlib
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges); library(data.table)})

proj <- "/mnt/data/scATCA"
src  <- file.path(proj, "02_scripts/v2_ga_rescue_census/results")
out  <- file.path(proj, "02_scripts/v2_risk_model_search/results/data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

write_npy <- function(mat, path, dtype = "<f8") {
  mat <- as.matrix(mat)
  header <- sprintf("{'descr': '%s', 'fortran_order': False, 'shape': (%d, %d), }",
                    dtype, nrow(mat), ncol(mat))
  pad <- (16 - ((10 + nchar(header) + 1) %% 16)) %% 16
  header <- paste0(header, strrep(" ", pad), "\n")
  con <- file(path, open = "wb")
  writeBin(as.raw(c(147, 78, 85, 77, 80, 89, 1, 0)), con)  # \x93NUMPY\x01\x00
  writeBin(as.integer(nchar(header)), con, size = 2, endian = "little")
  writeBin(charToRaw(header), con)
  if (dtype == "<f8") writeBin(as.double(t(mat)), con) else writeBin(as.integer(t(mat)), con)
  close(con)
}
# note: R matrices are column-major; we transpose so the on-disk (C-order) bytes
# match numpy's default C-order interpretation of the same values.

# ---------- 1. census table ----------
ce <- qread(file.path(src, "rescue_census_full_clean.qs"), nthreads = 4)
setDT(ce)
stopifnot(all(ce$version == "clean"))
keep <- c("pair_id","gene","peak","condition","n_donor","slope","r2","resid_sd",
          "acc_sd","ga_sd","acc_sparsity","focal_share_raw","n_window","focal_share",
          "CAI","tss_dist")
fwrite(ce[, ..keep], file.path(out, "census_clean.tsv.gz"), sep = "\t")
cat("census written:", nrow(ce), "rows\n")

# ---------- 2. donor matrices ----------
dm <- qread(file.path(src, "donor_matrices_clean.qs"), nthreads = 4)
write_npy(dm$ga,       file.path(out, "ga.npy"))
write_npy(dm$acc,      file.path(out, "acc.npy"))
write_npy(dm$acc_raw,  file.path(out, "acc_raw.npy"))
write_npy(dm$win_raw,  file.path(out, "win_raw.npy"))
fwrite(data.frame(name = rownames(dm$ga)),      file.path(out, "ga_rownames.tsv"), sep = "\t")
fwrite(data.frame(name = rownames(dm$win_raw)), file.path(out, "winrownames.tsv"), sep = "\t")
fwrite(dm$donor_meta, file.path(out, "donor_meta.csv"))
cat("donor matrices written\n")

# norm_counts sparse -> triplet
nc <- dm$norm_counts
tri <- summary(nc)  # 1-based i,j
write_npy(cbind(as.numeric(tri$i - 1L), as.numeric(tri$j - 1L)), file.path(out, "norm_ij.npy"))
write_npy(matrix(as.double(tri$x), ncol = 1), file.path(out, "norm_x.npy"))
writeLines(paste(dim(nc), collapse = " "), file.path(out, "norm_dims.txt"))

# consensus peaks (order of norm_counts rows)
pg <- dm$peaks_gr
fwrite(data.frame(chr = as.character(seqnames(pg)), start = start(pg), end = end(pg)),
       file.path(out, "peaks_gr.tsv.gz"), sep = "\t")
cat("norm_counts + peaks written\n")

# ---------- 3. pair index + gene windows (CAI recomputation) ----------
idx <- qread(file.path(src, "pair_donor_index.qs"), nthreads = 2)
pairs <- idx$pairs; tss <- idx$tss
stopifnot(identical(pairs$pair_id, unique(pairs$pair_id)))
fwrite(data.frame(pair_id = pairs$pair_id, gene = pairs$gene, peak = pairs$peak),
       file.path(out, "pairs.tsv"), sep = "\t")

gr <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/peaks_gr_gene_regions.qs"),
            nthreads = 2)$gene_regions
rng <- gr[names(tss)]
f_chr <- vapply(rng, function(r) as.character(seqnames(r))[1], character(1))
f_s   <- vapply(rng, function(r) start(r)[1], integer(1)) - 2000L
f_e   <- vapply(rng, function(r) end(r)[1],   integer(1)) + 2000L
stopifnot(identical(names(rng), rownames(dm$win_raw)))
fwrite(data.frame(gene = names(rng), chr = f_chr, start = f_s, end = f_e),
       file.path(out, "gene_windows.tsv"), sep = "\t")
cat("gene windows written:", length(rng), "\n")

# ---------- 4. 70-pair candidate list ----------
cp <- fread(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"))
fwrite(data.frame(pair_id = cp$pair_id), file.path(out, "candidate_pairs70.tsv"), sep = "\t")
cat("70 pairs:", length(cp$pair_id), "\n")
cat("DONE\n")
