# Step 9c: Mean cell-type bigWig signal (GSE194401, Weng 2023) over the 56 tested peaks.
# Genome build of bigWigs is detected empirically (overlap of known peak set as hg38 vs hg19).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(rtracklayer); library(GenomicRanges); library(data.table); library(GenomicAlignments)})
S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
BW <- "/mnt/data/scATCA/01_data/raw/GSE194401/bigwig"
bg <- fread(file.path(S9, "results/tested_peaks_56.csv"))
gr <- GRanges(bg$chrom, IRanges(bg$start, bg$end))   # hg38
chain <- import.chain("/mnt/data/scATCA/reference/hg38_genome/hg38ToHg19.over.chain")
gr19 <- liftOver(gr, chain)
gr19 <- GRanges(sapply(gr19, function(x) as.character(seqnames(x))[1]),
                IRanges(sapply(gr19, function(x) start(x)[1]),
                        sapply(gr19, function(x) end(x)[1])))

cts <- c("Beta","Alpha","Delta","PP","Duct","Epsilon","PSC")
bw_paths <- function(ct) c(file.path("/mnt/data/scATCA", paste0("GSE194401_", ct, ".bw")),
                           file.path(BW, paste0(ct, ".bw")))
res <- list()
for (ct in cts) {
  f <- Filter(file.exists, bw_paths(ct))[1]
  if (is.na(f)) next
  bw <- BigWigFile(f)
  si <- seqinfo(bw); sl <- seqlengths(si)
  use19 <- isTRUE(sl["chr1"] == 249250621)   # hg19 chr1 length; hg38 = 248956422
  cat(ct, "build:", if (use19) "hg19" else "hg38", "\n")
  g <- if (use19) gr19 else gr
  cov <- NULL
  for (ff in bw_paths(ct)) {
    if (!file.exists(ff)) next
    cov <- tryCatch(suppressWarnings(import.bw(ff, as = "RleList")), error = function(e) NULL)
    if (!is.null(cov)) { cat(ct, "using", ff, "\n"); break }
  }
  if (is.null(cov)) { cat(ct, "SKIP corrupt bigWig\n"); next }
  ms <- sapply(seq_along(g), function(i) {
    ch <- as.character(seqnames(g[i]))
    if (!(ch %in% names(cov))) return(0)
    mean(cov[[ch]][start(g[i]):end(g[i])])
  })
  res[[ct]] <- data.table(peak = bg$peak, celltype = ct, mean_signal = ms)
}
out <- rbindlist(res)
out <- merge(out, bg[, .(peak, is_hit)], by = "peak")
fwrite(out, file.path(S9, "results/gse194401_bigwig_signal_per_peak.csv"))
