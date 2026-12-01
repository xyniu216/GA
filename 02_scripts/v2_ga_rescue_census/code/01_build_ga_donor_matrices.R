#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 1: donor-level GA matrices (clean + flawed)
#
# GA window definition = EXACT step0 convention (step0_build_integrated_metacell_expr.R):
#   gene region = [gene body start - 2000, gene body end + 2000], collapsed by
#   gene_name via split() + reduce(); GA counts = sum of peak counts overlapping
#   the window (findOverlaps). gene_regions source: v1_accessibility_layer
#   results/peaks_gr_gene_regions.qs ($gene_regions) — verified identical to a
#   fresh rebuild from reference/hg38_genome/gencode.v19.lifted_to_hg38.genes.rds
#   with the step0 code (55,685 genes).
# Normalization (v1_accessibility_layer README convention, donor level):
#   log2((count + 0.5) / ((lib + 1) / 1e6)), lib = donor library size (sum of
#   raw counts over all peaks of the respective matrix).
# Main analysis donors = 41 ND+T2D donors (metadata condition ND_F/ND_M/T2D_F/T2D_M).
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results"); log_dir <- file.path(base, "logs")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(log_dir, "01_build_ga_donor_matrices.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  Step 1: donor-level GA matrices (clean + flawed)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n")

# ---- census pair universe (SAME pairs as step4b old census) ----
gw <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration/results/genome_wide_saturation_census.csv"),
  stringsAsFactors = FALSE)
pairs <- unique(gw[, c("pair_id", "gene", "peak")])
cat("census pairs:", nrow(pairs), "\n")

# ---- donor metadata (41 main donors) ----
dm <- read.csv(file.path(proj,
  "02_scripts/v1_accessibility_layer/results/donor_metadata_used.csv"), stringsAsFactors = FALSE)
main_conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
dm <- dm[dm$condition %in% main_conds, ]
cat("main donors:", nrow(dm), "\n")
print(table(dm$condition))

# ---- gene regions (step0-identical) ----
pg <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/peaks_gr_gene_regions.qs"), nthreads = 2)
gr <- pg$gene_regions
stopifnot(all(pairs$gene %in% names(gr)))
cat("gene_regions:", length(gr), "genes\n")

tss_of <- function(gn) {  # strand-aware TSS of first reduced range (old census convention)
  rng <- gr[[gn]]
  if (as.character(strand(rng))[1] == "+") start(rng)[1] else end(rng)[1]
}
tss <- vapply(unique(pairs$gene), tss_of, numeric(1))

# ---- helper: logCPM prior 0.5 (v1 README) ----
logcpm <- function(counts) {
  lib <- Matrix::colSums(counts)
  x <- as.matrix(counts)
  log2(sweep(x + 0.5, 2, (lib + 1) / 1e6, `/`))
}

# sparse genes x peaks overlap indicator (A[gene, peak] = 1)
build_A <- function(peaks_gr, grl) {
  unl <- unlist(grl)
  gene_of <- rep(names(grl), lengths(grl))
  hits <- findOverlaps(peaks_gr, unl)
  sparseMatrix(i = match(gene_of[subjectHits(hits)], names(grl)),
               j = queryHits(hits), x = 1,
               dims = c(length(grl), length(peaks_gr)),
               dimnames = list(names(grl), NULL))
}

# window peak indicator for focal_share (risk_features_main convention:
# chr of first reduced range; peaks overlapping [start-2000, end+2000])
build_W <- function(peaks_gr, grl, genes) {
  rng <- grl[genes]
  first <- GRanges(seqnames = vapply(rng, function(r) as.character(seqnames(r))[1], character(1)),
                   ranges = IRanges(start = vapply(rng, function(r) start(r)[1], integer(1)) - 2000L,
                                    end   = vapply(rng, function(r) end(r)[1], integer(1)) + 2000L))
  hits <- findOverlaps(first, peaks_gr)
  list(W = sparseMatrix(i = queryHits(hits), j = subjectHits(hits), x = 1,
                        dims = c(length(genes), length(peaks_gr))),
       n_window = tabulate(queryHits(hits), nbins = length(genes)))
}

census_peak_gr <- function(pks) {
  pp <- do.call(rbind, strsplit(pks, "-"))
  GRanges(seqnames = pp[, 1], ranges = IRanges(start = as.numeric(pp[, 2]), end = as.numeric(pp[, 3])))
}

# =========================================================================
# CLEAN matrix (rescued quantification)
# =========================================================================
cat("\n[INFO] CLEAN matrix\n")
mc <- qread(file.path(proj,
  "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts.qs"), nthreads = 4)
cc <- mc$counts            # 406,890 x 49, donors = colnames
cons <- mc$consensus       # GRanges, same order as rows
stopifnot(all(dm$donor %in% colnames(cc)))
# 49 donors include 8 Pre; restrict matrices to the 41 main ND+T2D donors
donor_order <- colnames(cc)[colnames(cc) %in% dm$donor]
cc <- cc[, donor_order]
dm <- dm[match(colnames(cc), dm$donor), ]
stopifnot(identical(dm$donor, colnames(cc)))
cat("clean counts restricted to", ncol(cc), "main donors\n")

A_clean <- build_A(cons, gr)
ga_clean_counts <- A_clean %*% cc          # genes x 41 raw GA counts
cat("GA clean counts:", nrow(ga_clean_counts), "x", ncol(ga_clean_counts),
    " nnz:", length(ga_clean_counts@x), "\n")
ga_clean <- logcpm(ga_clean_counts)
rownames(ga_clean) <- rownames(ga_clean_counts)

# census peak -> consensus mapping (1:1 verified in exploration)
cp_gr <- census_peak_gr(pairs$peak)
hits_cp <- findOverlaps(cp_gr, cons)
stopifnot(length(unique(queryHits(hits_cp))) == nrow(pairs), all(tabulate(queryHits(hits_cp)) == 1))
cons_idx <- subjectHits(hits_cp)[order(queryHits(hits_cp))]
acc_raw_clean <- as.matrix(cc[cons_idx, ])          # 120,363 x 41 raw counts
rownames(acc_raw_clean) <- pairs$peak
acc_clean <- log2(sweep(acc_raw_clean + 0.5, 2, (Matrix::colSums(cc) + 1) / 1e6, `/`))
cat("acc clean logCPM:", nrow(acc_clean), "x", ncol(acc_clean), "\n")

ug <- unique(pairs$gene)
W_clean <- build_W(cons, gr, ug)
win_raw_clean <- as.matrix(W_clean$W %*% cc)        # gene x 41 window raw counts
rownames(win_raw_clean) <- ug
n_window_clean <- W_clean$n_window
names(n_window_clean) <- ug

# normalized accessibility (log1p CPM*1e4 per donor) for CAI, full peak set
lib_c <- Matrix::colSums(cc)
norm_c <- Matrix::t(Matrix::t(cc) / lib_c * 1e4); norm_c@x <- log1p(norm_c@x)

qsave(list(ga = ga_clean, ga_counts = ga_clean_counts, acc = acc_clean,
           acc_raw = acc_raw_clean, win_raw = win_raw_clean, n_window = n_window_clean,
           norm_counts = norm_c, peaks_gr = cons, donor_meta = dm),
      file.path(res_dir, "donor_matrices_clean.qs"), nthreads = 4)
rm(mc, A_clean, ga_clean_counts, W_clean, norm_c); gc()

# =========================================================================
# FLAWED matrix (origflawed, provenance-only quantification) — same pipeline
# =========================================================================
cat("\n[INFO] FLAWED matrix\n")
mf <- qread(file.path(proj,
  "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts_origflawed.qs"), nthreads = 4)
cf <- mf$counts
colnames(cf) <- mf$donors
cf <- cf[, donor_order]     # align donor order with clean
stopifnot(identical(colnames(cf), donor_order))
cf <- cf[, colnames(cf) %in% dm$donor]
stopifnot(identical(colnames(cf), colnames(acc_clean)))

A_fl <- build_A(census_peak_gr(rownames(cf)), gr)
ga_fl_counts <- A_fl %*% cf
ga_fl <- logcpm(ga_fl_counts)
rownames(ga_fl) <- rownames(ga_fl_counts)
cat("GA flawed logCPM:", nrow(ga_fl), "x", ncol(ga_fl), " nnz:", length(ga_fl_counts@x), "\n")

acc_raw_fl <- as.matrix(cf[pairs$peak, ])           # census peaks = rownames (verified 100% match)
acc_fl <- log2(sweep(acc_raw_fl + 0.5, 2, (Matrix::colSums(cf) + 1) / 1e6, `/`))

W_fl <- build_W(census_peak_gr(rownames(cf)), gr, ug)
win_raw_fl <- as.matrix(W_fl$W %*% cf)
rownames(win_raw_fl) <- ug
n_window_fl <- W_fl$n_window; names(n_window_fl) <- ug

lib_f <- Matrix::colSums(cf)
norm_f <- Matrix::t(Matrix::t(cf) / lib_f * 1e4); norm_f@x <- log1p(norm_f@x)

qsave(list(ga = ga_fl, ga_counts = ga_fl_counts, acc = acc_fl,
           acc_raw = acc_raw_fl, win_raw = win_raw_fl, n_window = n_window_fl,
           norm_counts = norm_f, donor_meta = dm),
      file.path(res_dir, "donor_matrices_flawed.qs"), nthreads = 4)

# ---- save shared pair/donor index objects ----
qsave(list(pairs = pairs, dm = dm, tss = tss, main_conds = main_conds),
      file.path(res_dir, "pair_donor_index.qs"), nthreads = 2)

cat("\nFinished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
