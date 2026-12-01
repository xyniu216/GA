# Common input builder for Stage 7 Group A (association cross-validation layer)
#
# Builds cell-level PAIRED multiome inputs from GSE200044 (33,011 beta cells,
# RNA + ATAC 500bp bins, identical barcodes) restricted to the 12 MM* donors
# that overlap the 27-donor LMM donor set.
#
# Outputs (common/results):
#   cell_meta_12donor.csv     cell metadata incl donor/condition/sex/nFrags/nUMI
#   rna_counts_12donor.rds    dgCMatrix genes x cells (all genes, raw counts)
#   peak_counts_candidate.rds dgCMatrix 56 candidate peaks x cells (bin-aggregated)
#   tile5kb_hitgenes.rds      list: tiles (data.frame) + counts dgCMatrix tiles x cells
#
# NOTE on the peak approximation: GSE200044 only ships a 500bp-bin ATAC matrix.
# Candidate peak counts are obtained by summing the 500bp bins overlapping each
# candidate peak; 5kb SCARlink tiles by summing bins within each 5kb window.

set.seed(42)
suppressPackageStartupMessages({
  library(Matrix)
  library(GenomicRanges)
  library(data.table)
  library(qs)
})

base_dir <- "/mnt/data/scATCA"
ext_dir <- file.path(base_dir, "01_data/external_datasets/GSE200044/processed_matrix")
common_dir <- file.path(base_dir, "02_scripts/stage7_extensions/A_association/common")
res_dir <- file.path(common_dir, "results")
log_dir <- file.path(common_dir, "logs")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "build_multiome_inputs.log")
con <- file(log_file, open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  Common input builder: 12-donor GSE200044 multiome\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- Donor roster and metadata ----
mm_donors <- c("MM122","MM51","MM109","MM60","MM88","MM97","MM89",
               "MM110","MM123","MM59","MM95","MM98")
gse169453_meta <- read.csv(file.path(base_dir,
  "01_data/external_datasets/GSE169453_donor_metadata.csv"), stringsAsFactors = FALSE)
short_col <- intersect(c("Short.ID","ID"), colnames(gse169453_meta))[1]
mm_map <- setNames(gse169453_meta[[short_col]][match(mm_donors, gse169453_meta$donor)], mm_donors)
stopifnot(!any(is.na(mm_map)))
donor_info <- gse169453_meta[match(mm_donors, gse169453_meta$donor), ]
cat("MM -> short ID:\n"); print(data.frame(MM = mm_donors, short = mm_map))

# ---- Barcodes ----
rna_bc <- fread(file.path(ext_dir, "beta_RNA.barcodes"), header = FALSE)[[1]]
cell_donor <- vapply(strsplit(rna_bc, "_"), `[`, "", 1)
cat("Donor prefixes in GSE200044:", length(unique(cell_donor)), "\n")
cat("Prefixes covered by our 12 MM donors:", sum(unique(cell_donor) %in% mm_map), "\n")
keep_cells <- cell_donor %in% mm_map
cat("Total GSE200044 cells:", length(rna_bc), " cells in 12 MM donors:", sum(keep_cells), "\n")

# ---- Candidate pairs and hit genes ----
pairs <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
m3 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
hit_genes <- unique(sub("^[^:]+:", "", m3$pair_id[m3$interaction_p < 0.01]))
all_pair_genes <- unique(pairs$gene)
cat("Hit genes (interaction_p<0.01):", length(hit_genes), "\n")
cat("All pair genes:", length(all_pair_genes), "\n")

# peak GRanges
peak_parts <- strsplit(unique(pairs$peak), "[-:]")
peaks_gr <- GRanges(
  seqnames = vapply(peak_parts, `[`, "", 1),
  ranges = IRanges(start = as.integer(vapply(peak_parts, `[`, "", 2)),
                   end   = as.integer(vapply(peak_parts, `[`, "", 3))))
names(peaks_gr) <- unique(pairs$peak)

# gene coordinates from the same annotation used in step0
genes <- readRDS(file.path(base_dir, "reference/hg38_genome/gencode.v19.lifted_to_hg38.genes.rds"))
gene_gr <- genes[genes$gene_name %in% all_pair_genes]
missing_genes <- setdiff(all_pair_genes, gene_gr$gene_name)
if (length(missing_genes)) cat("[WARN] genes missing from annotation:", paste(missing_genes, collapse=", "), "\n")
hit_gr <- gene_gr[gene_gr$gene_name %in% hit_genes]
cat("Hit genes with coordinates:", length(unique(hit_gr$gene_name)), "/", length(hit_genes), "\n")

# ---- ATAC regions: select bins overlapping candidate peaks or hit-gene windows ----
cat("\n[INFO] Selecting 500bp bins (awk prefilter of 6.6G matrix)\n")
regions <- fread(file.path(ext_dir, "beta_ATAC_500bp.regions"), header = FALSE,
                 col.names = c("region"))
reg_parts <- strsplit(regions$region, "[:-]")
reg_ch <- paste0("chr", vapply(reg_parts, `[`, "", 1))
reg_start <- as.integer(vapply(reg_parts, `[`, "", 2))
reg_end <- as.integer(vapply(reg_parts, `[`, "", 3))
regions_gr <- GRanges(seqnames = reg_ch, ranges = IRanges(reg_start, reg_end))

# window per hit gene: +-260kb (SCARlink default window 250kb + margin)
hit_windows <- hit_gr
hit_windows <- resize(hit_windows, width = width(hit_windows) + 520000, fix = "center")
# The GSE200044 500bp bins are a FILTERED subset (not contiguous tiling): many
# peak intervals fall in bin gaps. Map each candidate peak to bins overlapping
# the peak expanded by 500bp each side; fall back to the nearest bin within 2.5kb.
peaks_exp <- resize(peaks_gr, width = width(peaks_gr) + 1000, fix = "center")
ol_peak <- suppressWarnings(findOverlaps(peaks_exp, regions_gr))
pk_hit <- unique(queryHits(ol_peak))
no_hit <- setdiff(seq_along(peaks_gr), pk_hit)
if (length(no_hit) > 0) {
  d <- suppressWarnings(distanceToNearest(peaks_gr[no_hit], regions_gr))
  keep <- !is.na(mcols(d)$distance) & mcols(d)$distance <= 2500
  extra <- data.frame(queryHits = no_hit[keep], subjectHits = to(d)[keep])
  ol_peak <- rbind(as.data.frame(ol_peak), extra)
  cat("Peaks mapped via nearest-bin fallback:", sum(keep), "/", length(no_hit), "\n")
}
ol_win  <- suppressWarnings(findOverlaps(regions_gr, hit_windows))
wanted <- sort(unique(c(ol_peak$subjectHits, queryHits(ol_win))))
cat("Wanted bins:", length(wanted), " of", nrow(regions), "\n")

wanted_file <- file.path(res_dir, "_wanted_bins.txt")
fwrite(data.table(idx = wanted), wanted_file, col.names = FALSE)

# one awk pass: accumulate per-cell nFrags AND dump wanted-bin triplets
filtered_file <- file.path(res_dir, "_atac_filtered.mtx")
atac_mtx <- file.path(ext_dir, "beta_ATAC_500bp.mtx")
cmd <- sprintf(paste0(
  "awk 'BEGIN{while((getline k < \"%s\")>0) want[k]=1}",
  "{s[$1]+=$3; if($2 in want) print $1,$2,$3 >> \"%s\"}",
  "END{for(c in s) print c, s[c] > \"%s\"}' %s"),
  wanted_file, filtered_file, file.path(res_dir, "_cell_nfrags.txt"), atac_mtx)
cat("Running:", cmd, "\n")
system(cmd)
cat("awk pass done:", format(Sys.time()), "\n")

nfrags <- fread(file.path(res_dir, "_cell_nfrags.txt"), header = FALSE,
                col.names = c("cell_idx", "nFrags"))
setkey(nfrags, cell_idx)

trip <- fread(filtered_file, header = FALSE, col.names = c("i", "j", "x"))
cat("Filtered triplets:", nrow(trip), "\n")
unlink(c(wanted_file, filtered_file))

# ---- Assemble ATAC bin matrix (cells x wanted bins) ----
bin_ids <- sort(unique(trip$j))   # column index in regions table
bin_pos <- match(bin_ids, seq_len(nrow(regions)))
trip$jj <- match(trip$j, bin_ids)
sub_gr <- regions_gr[bin_pos]

B <- sparseMatrix(i = trip$i, j = trip$jj, x = trip$x,
                  dims = c(length(rna_bc), length(bin_ids)),
                  dimnames = list(rna_bc, regions$region[bin_pos]))
rm(trip); gc()

# ---- Aggregate bins -> candidate peaks (sum) ----
cat("\n[INFO] Aggregating bins to candidate peaks\n")
# map peaks to sub-matrix bins via the expanded/nearest-bin mapping (ol_peak)
pk_ol <- data.frame(
  queryHits = ol_peak$queryHits,
  subjectHits = match(ol_peak$subjectHits, bin_pos))
pk_agg <- lapply(split(pk_ol$queryHits, names(peaks_gr)[pk_ol$queryHits]), function(x) x[1])
# build aggregation matrix A: peaks x bins
A <- sparseMatrix(i = pk_ol$queryHits, j = pk_ol$subjectHits, x = 1,
                  dims = c(length(peaks_gr), ncol(B)))
# counts per peak per cell = A (peaks x bins) %*% t(B) (bins x cells)
Pk <- A %*% t(B)
rownames(Pk) <- names(peaks_gr)
cat("Peak counts matrix:", nrow(Pk), "peaks x", ncol(Pk), "cells; nnz:", nnzero(Pk), "\n")
cat("Candidate peak detection rate (frac cells >0):\n")
print(round(sort(Matrix::rowMeans(Pk > 0)), 3))

# ---- Aggregate bins -> 5kb tiles within hit-gene windows ----
cat("\n[INFO] Aggregating bins to 5kb tiles (hit-gene windows)\n")
tile_starts <- as.integer((start(sub_gr) - 1L) %/% 5000L * 5000L + 1L)
tile_id <- paste0(seqnames(sub_gr), ":", tile_starts, "-", tile_starts + 5000L)
A_tile <- sparseMatrix(i = match(tile_id, unique(tile_id)), j = seq_along(tile_id), x = 1)
T5 <- A_tile %*% t(B)
rownames(T5) <- unique(tile_id)
cat("Tile matrix:", nrow(T5), "tiles x", ncol(T5), "cells; nnz:", nnzero(T5), "\n")

tiles_df <- data.frame(tile = rownames(T5))
tp <- strsplit(tiles_df$tile, "[:-]")
tiles_df$seqnames <- vapply(tp, `[`, "", 1)
tiles_df$start <- as.integer(vapply(tp, `[`, "", 2))
tiles_df$end <- as.integer(vapply(tp, `[`, "", 3))

# ---- Locus accessibility: aggregate tiles within peak +-25kb (locus feature) ----
cat("\n[INFO] Aggregating tiles to peak loci (+-25kb)\n")
tgr <- GRanges(tiles_df$seqnames, IRanges(tiles_df$start, tiles_df$end))
loci_exp <- resize(peaks_gr, width(peaks_gr) + 50000, fix = "center")
ol_locus <- findOverlaps(loci_exp, tgr)
A_loc <- sparseMatrix(i = queryHits(ol_locus), j = subjectHits(ol_locus), x = 1,
                      dims = c(length(loci_exp), nrow(T5)))
L25 <- A_loc %*% T5
rownames(L25) <- names(peaks_gr)
cat("Locus matrix:", nrow(L25), "loci x", ncol(L25), "cells; nnz:", nnzero(L25), "\n")
cat("Locus detection (frac cells >0): median", round(median(Matrix::rowMeans(L25 > 0)), 4), "\n")

# ---- RNA counts ----
cat("\n[INFO] Reading RNA matrix (1.7G)\n")
R <- readMM(file.path(ext_dir, "beta_RNA.mtx"))   # cells x genes
rna_genes <- fread(file.path(ext_dir, "beta_RNA.genes"), header = FALSE)[[1]]
colnames(R) <- make.unique(rna_genes)
rownames(R) <- rna_bc
cat("RNA matrix:", nrow(R), "cells x", ncol(R), "genes\n")
numi <- data.frame(cell = rna_bc, nUMI = Matrix::rowSums(R))
R <- t(R)  # genes x cells
R <- R[, keep_cells]
cat("RNA subset:", nrow(R), "genes x", ncol(R), "cells\n")

# ---- Cell metadata ----
cat("\n[INFO] Building cell metadata\n")
meta <- data.frame(
  cell = colnames(R),
  stringsAsFactors = FALSE)
meta$short_id <- vapply(strsplit(meta$cell, "_"), `[`, "", 1)
meta$donor <- names(mm_map)[match(meta$short_id, mm_map)]
di <- donor_info
meta$sex <- di$Gender[match(meta$donor, di$donor)]
meta$disease <- di[["Sample.Description.Name"]][match(meta$donor, di$donor)]
meta$disease <- ifelse(meta$disease == "Non", "ND", "T2D")
meta$age <- di$Age[match(meta$donor, di$donor)]
meta$bmi <- di$BMI[match(meta$donor, di$donor)]
meta$nFrags <- nfrags$nFrags[match(match(meta$cell, rna_bc), nfrags$cell_idx)]
meta$nUMI <- numi$nUMI[match(meta$cell, numi$cell)]
stopifnot(!any(is.na(meta$nFrags)), !any(is.na(meta$nUMI)))
print(table(meta$donor, meta$disease))
print(table(meta$donor, meta$sex))

# ---- Save ----
cat("\n[INFO] Saving common outputs\n")
Pk <- Pk[, meta$cell]
T5 <- T5[, meta$cell]
write.csv(meta, file.path(res_dir, "cell_meta_12donor.csv"), row.names = FALSE)
saveRDS(R, file.path(res_dir, "rna_counts_12donor.rds"))
saveRDS(Pk, file.path(res_dir, "peak_counts_candidate.rds"))
saveRDS(list(tiles = tiles_df, counts = T5), file.path(res_dir, "tile5kb_hitgenes.rds"))
saveRDS(L25, file.path(res_dir, "locus25kb_counts.rds"))
saveRDS(list(peaks_gr = peaks_gr, hit_gr = hit_gr, genes = genes),
        file.path(res_dir, "granges_annotations.rds"))

cat("\nDone:", format(Sys.time()), "\n")
sink(type = "output"); sink(type = "message"); close(con)
