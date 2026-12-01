# Step 9d: Overlap of 56 tested peaks (hg38 -> hg19 lift) with Chiou 2021 (GSE160472)
# independent non-diabetic human islet snATAC cCRE catalog (228,873 sites, cell-type resolved).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(rtracklayer); library(GenomicRanges); library(data.table)})
S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
bg <- fread(file.path(S9, "results/tested_peaks_56.csv"))
chain <- import.chain("/mnt/data/scATCA/reference/hg38_genome/hg38ToHg19.over.chain")
gr_all <- GRanges(bg$chrom, IRanges(bg$start, bg$end))
gr19 <- liftOver(gr_all, chain)
bg$hg19_chrom <- sapply(gr19, function(x) if (length(x)) as.character(seqnames(x))[1] else NA)
bg$hg19_start <- sapply(gr19, function(x) if (length(x)) start(x)[1] else NA)
bg$hg19_end   <- sapply(gr19, function(x) if (length(x)) end(x)[1] else NA)

chi <- fread("/mnt/data/scATCA/01_data/raw/GSE160472/GSE160472_islet_snATAC.merged_sites.bed.gz")
gr_chi <- GRanges(chi[[1]], IRanges(chi[[2]], chi[[3]]))
# per-cell-type accessibility in catalog
ct_cols <- colnames(chi)[4:ncol(chi)]
chi_mat <- as.matrix(chi[, ..ct_cols])

keep <- !is.na(bg$hg19_start)
ov <- findOverlaps(GRanges(bg$hg19_chrom[keep], IRanges(bg$hg19_start[keep], bg$hg19_end[keep])), gr_chi)
idx <- bg$peak_hg19idx <- NULL
ann <- data.table(peak = bg$peak[keep][queryHits(ov)], chi_row = subjectHits(ov))
ann <- ann[, .(n_chiou_sites = .N,
               chiou_beta = any(chi_mat[chi_row, grep("beta", ct_cols)] > 0),
               chiou_alpha = any(chi_mat[chi_row, grep("alpha", ct_cols)] > 0),
               chiou_delta = any(chi_mat[chi_row, grep("delta", ct_cols)] > 0),
               chiou_ductal = any(chi_mat[chi_row, grep("ductal", ct_cols)] > 0),
               chiou_endo = any(chi_mat[chi_row, grep("alpha|beta|delta|gamma", ct_cols)] > 0)), by = "peak"]
bg <- merge(bg, ann, by = "peak", all.x = TRUE)
bg$in_chiou_catalog <- !is.na(bg$n_chiou_sites)
fwrite(bg, file.path(S9, "results/tested_peaks_56_chiou_annot.csv"))

tab <- table(bg$is_hit, bg$in_chiou_catalog)
print(tab)
ft <- fisher.test(tab)
cat("Fisher enrichment hits in Chiou cCRE catalog: OR =", unname(ft$estimate), "p =", ft$p.value, "\n")

# beta-cell-specific accessibility comparison hit vs non-hit (per-peak binary)
bg$chiou_beta <- ifelse(is.na(bg$chiou_beta), FALSE, bg$chiou_beta)
tab2 <- table(bg$is_hit, bg$chiou_beta)
print(tab2)
ft2 <- fisher.test(tab2)
cat("Fisher enrichment hits in Chiou beta-cell-accessible sites: OR =", unname(ft2$estimate), "p =", ft2$p.value, "\n")
