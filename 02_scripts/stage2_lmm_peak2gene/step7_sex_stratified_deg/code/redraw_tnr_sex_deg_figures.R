# Redraw-only script: volcano_male + female_logfc_hist with Times New Roman.
# Extracted from step1_sex_deg.R (plotting section only); reads existing
# results/deg_male.csv and results/deg_female_descriptive.csv.
# No limma / GSEA recomputation.

.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(ggplot2)})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step7_sex_stratified_deg"
dir.create(file.path(base, "figures"), showWarnings = FALSE, recursive = TRUE)

deg_m <- fread(file.path(base, "results/deg_male.csv"))
deg_f <- fread(file.path(base, "results/deg_female_descriptive.csv"))

# volcano male
deg_m$sig <- with(deg_m, ifelse(padj < 0.05, "FDR<0.05", "ns"))
deg_m$col <- ifelse(deg_m$chr == "chrX", "#F472B6", ifelse(deg_m$chr == "chrY", "#A78BFA", "#60A5FA"))
deg_m$mlab <- ifelse(rank(deg_m$p) <= 8 & deg_m$padj < 0.2, deg_m$gene, NA)
p1 <- ggplot(deg_m, aes(logFC, -log10(p))) +
  geom_point(aes(color = col), alpha = 0.7, size = 1.2) +
  scale_color_identity() +
  geom_text(aes(label = mlab), size = 2.5, vjust = -1, color = "grey20") +
  theme_bw(base_family = "Times New Roman") +
  labs(title = "Male-stratified DEG: T2D vs ND (n=4 vs 11 donors)",
       x = "log2 fold-change (T2D - ND)", y = "-log10(p)")
ggsave(file.path(base, "figures/volcano_male.pdf"), p1, width = 6.5, height = 5,
       device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(base, "figures/volcano_male.png"), p1, width = 6.5, height = 5, dpi = 200)

# female descriptive plot (logFC distribution, chrX highlighted)
deg_f$col <- ifelse(deg_f$chr == "chrX", "#F472B6", "#60A5FA")
p2 <- ggplot(deg_f, aes(logFC)) + geom_histogram(aes(fill = col), bins = 60, alpha = 0.8) +
  scale_fill_identity() + theme_bw(base_family = "Times New Roman") +
  labs(title = "Female-stratified effect sizes (descriptive; T2D n=2 vs ND n=10)",
       x = "mean log-expression difference (T2D - ND)", y = "genes")
ggsave(file.path(base, "figures/female_logfc_hist.pdf"), p2, width = 6, height = 4,
       device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(base, "figures/female_logfc_hist.png"), p2, width = 6, height = 4, dpi = 200)

cat("volcano_male + female_logfc_hist redrawn with Times New Roman:", format(Sys.time()), "\n")
