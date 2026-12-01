#!/usr/bin/env Rscript
# Sex-stratified DEG on 27-donor real-RNA pseudobulk (Qadir EMBO J 2024 style):
#  - male DEG: limma ~ T2D + dataset (n=4 T2D vs 11 ND)
#  - female DEG: descriptive logFC only (T2D_F n=2 vs ND_F n=10; dataset-confounded)
#  - chrX/chrY vs autosome stratification; pathway asymmetry via GSEA ranks.
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(limma); library(ggplot2)})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step7_sex_stratified_deg"
dir.create(file.path(base, "results"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(base, "figures"), showWarnings = FALSE, recursive = TRUE)

expr <- fread("/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/donor_realrna_expr_27donor.csv")
meta <- data.frame(donor = expr$donor, stringsAsFactors = FALSE)
meta$sex <- ifelse(meta$donor %in% c("HP2022801","HP2024001","HP2105501","HP2106201","HP2108601","HP2108901","HP2121601","HP2132801","HP2202101","MM122","MM51","MM89"), "F", "M")
meta$disease <- "ND"
meta$disease[meta$donor %in% c("MM122","MM51","MM109","MM60","MM88","MM97")] <- "T2D"
meta$dataset <- ifelse(grepl("^(HP|SAMN)", meta$donor), "GSE266405", "GSE169453")
print(table(meta$sex, meta$disease))

X <- as.matrix(expr[, -1]); rownames(X) <- expr$donor
genes <- colnames(X)

# gene -> chromosome from MAGMA NCBI37.3.gene.loc
gloc <- fread("/mnt/data/scATCA/software/magma_pkg/build37/NCBI37.3.gene.loc", header = FALSE)
setnames(gloc, c("gid", "chr", "start", "end", "strand", "symbol"))
gchr <- gloc[, .(chr = first(as.character(chr))), by = symbol]
gchr$chr <- paste0("chr", gchr$chr)
gene_chr <- gchr$chr[match(genes, gchr$symbol)]
gene_chr[is.na(gene_chr)] <- "chrNA"

run_deg <- function(sx) {
  idx <- meta$sex == sx
  m <- meta[idx, ]; E <- t(X[idx, , drop = FALSE])
  design <- model.matrix(~ disease + dataset, data = m)
  fit <- lmFit(E, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "diseaseT2D", number = Inf, sort.by = "none")
  data.frame(gene = genes, chr = gene_chr, logFC = tt$logFC, t = tt$t,
             p = tt$P.Value, padj = tt$adj.P.Val, row.names = NULL,
             n_t2d = sum(m$disease == "T2D"), n_nd = sum(m$disease == "ND"))
}
deg_m <- run_deg("M")
# female: no inferential stats (n=2 T2D); report mean difference
fm <- meta[meta$sex == "F", ]; Ef <- X[fm$donor, ]
fc_f <- colMeans(Ef[fm$disease == "T2D", , drop = FALSE]) - colMeans(Ef[fm$disease == "ND", , drop = FALSE])
deg_f <- data.frame(gene = genes, chr = gene_chr, logFC = fc_f, t = NA, p = NA, padj = NA)
fwrite(deg_m, file.path(base, "results/deg_male.csv"))
fwrite(deg_f, file.path(base, "results/deg_female_descriptive.csv"))

cat("Male DEG (padj<0.05):", sum(deg_m$padj < 0.05, na.rm = TRUE), "of", nrow(deg_m), "\n")
print(deg_m[order(deg_m$p)[1:10], c("gene","chr","logFC","p","padj")])

# chrX/chrY vs autosome stratification (male DEG)
deg_m$chrclass <- ifelse(deg_m$chr %in% c("chrX", "chrY"), deg_m$chr, "autosome")
ss <- split(deg_m, deg_m$chrclass)
cat("\nMale DEG counts by chr class (padj<0.05):\n")
print(sapply(ss, function(d) c(n_genes = nrow(d), sig = sum(d$padj < 0.05, na.rm = TRUE),
  median_abs_logFC = round(median(abs(d$logFC)), 3))))
# direction test: fraction up in T2D among chrX vs autosome
deg_m$up <- deg_m$logFC > 0
tab <- table(deg_m$chrclass %in% c("chrX","chrY"), deg_m$up)
cat("\nUp-fraction chrX/Y vs autosome (male):\n"); print(round(prop.table(tab, 1), 3))

# volcano male
deg_m$sig <- with(deg_m, ifelse(padj < 0.05, "FDR<0.05", "ns"))
deg_m$col <- ifelse(deg_m$chr == "chrX", "#F472B6", ifelse(deg_m$chr == "chrY", "#A78BFA", "#60A5FA"))
deg_m$mlab <- ifelse(rank(deg_m$p) <= 8 & deg_m$padj < 0.2, deg_m$gene, NA)
p1 <- ggplot(deg_m, aes(logFC, -log10(p))) +
  geom_point(aes(color = col), alpha = 0.7, size = 1.2) +
  scale_color_identity() +
  geom_text(aes(label = mlab), size = 2.5, vjust = -1, color = "grey20") +
  theme_bw(base_family = "Times New Roman") + labs(title = "Male-stratified DEG: T2D vs ND (n=4 vs 11 donors)",
                    x = "log2 fold-change (T2D - ND)", y = "-log10(p)")
ggsave(file.path(base, "figures/volcano_male.pdf"), p1, width = 6.5, height = 5, device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(base, "figures/volcano_male.png"), p1, width = 6.5, height = 5, dpi = 200)

# female descriptive plot (logFC distribution, chrX highlighted)
deg_f$col <- ifelse(deg_f$chr == "chrX", "#F472B6", "#60A5FA")
p2 <- ggplot(deg_f, aes(logFC)) + geom_histogram(aes(fill = col), bins = 60, alpha = 0.8) +
  scale_fill_identity() + theme_bw(base_family = "Times New Roman") +
  labs(title = "Female-stratified effect sizes (descriptive; T2D n=2 vs ND n=10)",
       x = "mean log-expression difference (T2D - ND)", y = "genes")
ggsave(file.path(base, "figures/female_logfc_hist.pdf"), p2, width = 6, height = 4, device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(base, "figures/female_logfc_hist.png"), p2, width = 6, height = 4, dpi = 200)

# GSEA on male t-stats; female on logFC ranks (exploratory); then asymmetry
gmt_path <- file.path(base, "results/gmt/h.all.v7.5.1.symbols.gmt")
gmt <- strsplit(readLines(gmt_path), "\t")
names(gmt) <- sapply(gmt, `[`, 1)
gmt <- lapply(gmt, function(x) x[-c(1, 2)])

gsea_one <- function(stats) {
  stats <- stats[!is.na(stats) & names(stats) != ""]
  stats <- stats[!duplicated(names(stats))]
  stats <- sort(stats, decreasing = TRUE)
  if (requireNamespace("fgsea", quietly = TRUE)) {
    fgsea::fgseaMultilevel(pathways = gmt, stats = stats, minSize = 5, maxSize = 500)
  } else NULL
}
gm <- gsea_one(setNames(deg_m$t, deg_m$gene))
gf <- gsea_one(setNames(deg_f$logFC, deg_f$gene))
if (!is.null(gm)) {
  gm$sex <- "Male"; gf$sex <- "Female(exploratory)"
  fwrite(rbind(as.data.frame(gm), as.data.frame(gf)), file.path(base, "results/gsea_hallmark_sexstratified.csv"))
  cmp <- merge(gm[, c("pathway", "NES", "padj")], gf[, c("pathway", "NES", "padj")],
               by = "pathway", suffixes = c("_M", "_F"))
  p3 <- ggplot(cmp, aes(NES_M, NES_F)) + geom_point(color = "#A78BFA", size = 2) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
    geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
    theme_bw(base_family = "Times New Roman") + labs(title = "Pathway NES asymmetry: male vs female DEG ranks",
                      x = "Male NES (limma t)", y = "Female NES (logFC rank, exploratory)")
  ggsave(file.path(base, "figures/gsea_nes_asymmetry.pdf"), p3, width = 6, height = 5.5, device = cairo_pdf, family = "Times New Roman")
  ggsave(file.path(base, "figures/gsea_nes_asymmetry.png"), p3, width = 6, height = 5.5, dpi = 200)
  cat("\nTop male pathways:\n"); print(gm[order(gm$pval)[1:8], c("pathway", "NES", "pval", "padj")])
} else cat("\nfgsea not available - GSEA skipped\n")

# gene-level overlap between male top genes and female top |logFC|
top_m <- deg_m$gene[rank(deg_m$p) <= 200]
top_f <- deg_f$gene[rank(-abs(deg_f$logFC)) <= 200]
ov <- length(intersect(top_m, top_f))
ft <- fisher.test(table(deg_m$gene %in% top_m, deg_m$gene %in% top_f))
cat(sprintf("\nTop-200 gene overlap M vs F: %d; Fisher OR=%.2f p=%.3g\n", ov, ft$estimate, ft$p.value))
fwrite(data.frame(male_top200 = top_m), file.path(base, "results/top200_male_genes.csv"))
fwrite(data.frame(female_top200 = top_f), file.path(base, "results/top200_female_genes.csv"))
