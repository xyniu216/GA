# Step 9b: Annotate 19 interaction-hit peaks (hg38) with Weng 2023 Nat Commun
# (GSE194401) supplementary islet peak catalog (MOESM5, hg19) and T2D gene sets (MOESM6).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(readxl); library(rtracklayer); library(GenomicRanges); library(data.table)})
S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
hits <- fread(file.path(S9, "results/hits_19.csv"))
bg   <- fread(file.path(S9, "results/tested_peaks_56.csv"))

## --- lift tested peaks hg38 -> hg19 to match Weng MOESM5 ---
chain <- import.chain("/mnt/data/scATCA/reference/hg38_genome/hg38ToHg19.over.chain")
mk_gr <- function(df) GRanges(df$chrom, IRanges(df$start, df$end))
gr_all <- mk_gr(bg)
gr19 <- liftOver(gr_all, chain)
bg$hg19_start <- sapply(gr19, function(x) if (length(x)) start(x)[1] else NA)
bg$hg19_end   <- sapply(gr19, function(x) if (length(x)) end(x)[1] else NA)
bg$hg19_chrom <- sapply(gr19, function(x) if (length(x)) as.character(seqnames(x))[1] else NA)
fwrite(bg, file.path(S9, "results/tested_peaks_56_hg19lift.csv"))

## --- MOESM5: Weng islet peak catalog (hg19) with cell-type columns + cluster ---
m5 <- as.data.frame(read_excel("/mnt/data/scATCA/01_data/raw/GSE194401/supp/Weng2023_MOESM5_peak_celltype.xlsx"))
colnames(m5)[1] <- "region"; colnames(m5)[ncol(m5)] <- "cluster"
m5$chrom <- sub("^([^_]+)_[0-9]+_[0-9]+$", "\\1", m5$region)
m5$start <- as.integer(sub("^.*_([0-9]+)_[0-9]+$", "\\1", m5$region))
m5$end   <- as.integer(sub("^.*_([0-9]+)$", "\\1", m5$region))
gr_m5 <- GRanges(m5$chrom, IRanges(m5$start, m5$end))
keep <- !is.na(bg$hg19_start)
ov <- findOverlaps(GRanges(bg$hg19_chrom[keep], IRanges(bg$hg19_start[keep], bg$hg19_end[keep])), gr_m5)
bg$peak_hg19idx <- seq_len(nrow(bg))
ann <- data.table(peak = bg$peak[bg$peak_hg19idx[keep][queryHits(ov)]],
                  weng_celltype = apply(m5[subjectHits(ov), c("Beta","Delta","Alpha","PP","Duct","Acinar","PSC")], 1,
                                        function(r) paste(names(r)[nzchar(as.character(r))], collapse=";")),
                  weng_cluster = m5$cluster[subjectHits(ov)])
ann <- ann[, .(weng_celltype = paste(unique(weng_celltype), collapse="|"),
               weng_cluster  = paste(unique(weng_cluster), collapse="|")), by = "peak"]
bg <- merge(bg, ann, by = "peak", all.x = TRUE)
bg$in_weng_catalog <- !is.na(bg$weng_cluster)
fwrite(bg, file.path(S9, "results/tested_peaks_56_weng_annot.csv"))

## enrichment: hit vs non-hit peaks in Weng catalog (Fisher)
tab <- table(bg$is_hit, bg$in_weng_catalog)
print(tab)
ft <- fisher.test(tab)
cat("Fisher enrichment hits in Weng catalog: OR =", ft$estimate, "p =", ft$p.value, "\n")

## --- MOESM6: Weng T2D differential gene sets (intra-donor / inter-donor) ---
m6 <- as.data.frame(read_excel("/mnt/data/scATCA/01_data/raw/GSE194401/supp/Weng2023_MOESM6_T2D_genesets.xlsx"))
colnames(m6)[1:5] <- c("gene","slope","qvalue","tag","sources")
m6h <- m6[m6$gene %in% hits$gene, c("gene","slope","tag","sources")]
hits <- merge(hits, m6h, by = "gene", all.x = TRUE)
hits$weng_gene_direction <- ifelse(is.na(hits$tag), NA,
                            ifelse(grepl("DN", hits$tag), "down_in_T2D",
                            ifelse(grepl("UP", hits$tag), "up_in_T2D", hits$tag)))
hits$weng_gene_dir_consistent <- ifelse(is.na(hits$weng_gene_direction), NA,
                                 sign(hits$disease_main) == ifelse(hits$weng_gene_direction=="down_in_T2D", -1, 1))
fwrite(hits, file.path(S9, "results/hits_19_weng_genelevel.csv"))

cat("Weng gene-level replication (disease direction): ",
    sum(hits$weng_gene_dir_consistent %in% TRUE, na.rm=TRUE), "consistent /",
    sum(!is.na(hits$weng_gene_dir_consistent)), "testable /", nrow(hits), "hits\n")
cat("Genes in Weng T2D sets:", paste(hits$gene[!is.na(hits$weng_gene_direction)], collapse=", "), "\n")
