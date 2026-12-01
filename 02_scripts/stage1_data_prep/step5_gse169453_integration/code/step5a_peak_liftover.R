# scATCA Stage 1 - Step 5a: Build GSE169453 (hg19) -> GSE266405 (hg38) peak mapping
# Uses liftOver chain from reference/hg38_genome and GSE266405 macs2 peak set

set.seed(42)

library(GenomicRanges)
library(rtracklayer)
library(Signac)
library(qs)

base_dir <- "/mnt/data/scATCA"
ext_dir  <- file.path(base_dir, "01_data/external_datasets/GSE169453")
ref_dir  <- file.path(base_dir, "reference/hg38_genome")
res_dir  <- file.path(base_dir, "02_scripts/stage1_data_prep/step5_gse169453_integration/results")

dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("[INFO] Loading GSE266405 peak set from pseudobulk_atac_matched.qs\n")
pb_atac <- qread(file.path(base_dir,
  "02_scripts/stage1_data_prep/step4_metacell_build/results/pseudobulk_atac_matched.qs"),
  nthreads = 1)
gse266_peaks <- rownames(pb_atac)
cat("  GSE266405 peaks:", length(gse266_peaks), "\n")

gr266 <- StringToGRanges(gse266_peaks, sep = c("-", "-"))
gr266 <- keepStandardChromosomes(gr266, pruning.mode = "coarse")
seqlevelsStyle(gr266) <- "UCSC"

cat("[INFO] Building GSE169453 union peak set from 10x matrices\n")
mat_dir <- file.path(base_dir, "01_data/10x_filtered_matrix")
donor_dirs <- list.dirs(mat_dir, full.names = FALSE, recursive = FALSE)
cat("  donors:", length(donor_dirs), "\n")

gr169_list <- lapply(donor_dirs, function(d) {
  bed <- read.table(file.path(mat_dir, d, "peaks.bed"),
    stringsAsFactors = FALSE, header = FALSE, sep = "\t", comment.char = "")
  GRanges(seqnames = bed[, 1], ranges = IRanges(start = bed[, 2] + 1, end = bed[, 3]))
})
gr169 <- reduce(unlist(GRangesList(gr169_list)))
gr169 <- keepStandardChromosomes(gr169, pruning.mode = "coarse")
seqlevelsStyle(gr169) <- "UCSC"
names(gr169) <- paste0(seqnames(gr169), "-", start(gr169), "-", end(gr169))
cat("  GSE169453 union peaks:", length(gr169), "\n")

cat("[INFO] liftOver GSE169453 peaks from hg19 to hg38\n")
chain_gz <- file.path(ref_dir, "hg19ToHg38.over.chain.gz")
chain_tmp <- tempfile(fileext = ".over.chain")
system(paste("gunzip -c", chain_gz, ">", chain_tmp))
chain <- import.chain(chain_tmp)
gr169_hg38 <- liftOver(gr169, chain)
unlink(chain_tmp)
gr169_hg38 <- unlist(gr169_hg38, use.names = TRUE)
gr169_hg38 <- keepStandardChromosomes(gr169_hg38, pruning.mode = "coarse")
cat("  Lifted hg38 fragments:", length(gr169_hg38), "\n")

cat("[INFO] Finding overlaps with min overlap = 100 bp\n")
hits <- findOverlaps(gr169_hg38, gr266, minoverlap = 100L)
overlap_width <- width(pintersect(gr169_hg38[queryHits(hits)], gr266[subjectHits(hits)]))

mapping <- data.frame(
  gse169_peak_hg19 = names(gr169_hg38)[queryHits(hits)],
  gse169_peak_hg38 = paste0(seqnames(gr169_hg38)[queryHits(hits)], "-",
                            start(gr169_hg38)[queryHits(hits)], "-", end(gr169_hg38)[queryHits(hits)]),
  gse266_peak = paste0(seqnames(gr266)[subjectHits(hits)], "-",
                       start(gr266)[subjectHits(hits)], "-", end(gr266)[subjectHits(hits)]),
  overlap_width = as.integer(overlap_width),
  stringsAsFactors = FALSE
)

cat("  Overlap pairs:", nrow(mapping), "\n")
cat("  Unique GSE169453 hg19 peaks with match:", length(unique(mapping$gse169_peak_hg19)), "\n")
cat("  Unique GSE266405 peaks with match:", length(unique(mapping$gse266_peak)), "\n")

out_file <- file.path(ext_dir, "GSE169453_peak_liftover.qs")
qsave(list(mapping = mapping, gr169_hg19 = gr169, gr169_hg38 = gr169_hg38, gr266 = gr266),
      out_file, nthreads = 4)
cat("[INFO] Saved:", out_file, "\n")
