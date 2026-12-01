.libPaths("/mnt/data/scATCA/software/Rlib")
suppressPackageStartupMessages(library(GenomicRanges))

genes <- readRDS("/mnt/data/scATCA/reference/hg38_genome/gencode.v19.lifted_to_hg38.genes.rds")
cat("Genes:", length(genes), "\n")

gr <- GRanges(
  seqnames = seqnames(genes),
  ranges = IRanges(start = pmax(1, start(genes) - 2000L), end = end(genes) + 2000L),
  strand = strand(genes),
  gene_name = genes$gene_name
)
grl <- split(gr, gr$gene_name)
red <- reduce(grl)
n_int <- elementNROWS(red)
df <- data.frame(
  gene_name = rep(names(red), n_int),
  chr = as.character(unlist(seqnames(red), use.names = FALSE)),
  start = unlist(start(red), use.names = FALSE),
  end = unlist(end(red), use.names = FALSE),
  stringsAsFactors = FALSE
)
out <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc/results/gencode_v19_hg38_gene_regions.tsv"
write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", nrow(df), "intervals for", length(red), "genes\n")
