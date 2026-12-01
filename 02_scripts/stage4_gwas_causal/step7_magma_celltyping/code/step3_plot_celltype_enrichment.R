#!/usr/bin/env Rscript
# MAGMA cell-typing (plot-only): redraw magma_celltype_enrichment from
# results/t2d_celltype_gsa.csv (MAGMA --gene-results competitive gene-set
# output, converted to CSV). Reproduces the original figure layout: bars
# ordered by BETA (descending from top after coord_flip), macaron colours
# (pink = FDR < 0.05, purple = nominal P < 0.05, blue = otherwise).
# Font: Times New Roman.

.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(ggplot2)})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base <- "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step7_magma_celltyping"
gsa <- fread(file.path(base, "results/t2d_celltype_gsa.csv"))

gsa$fill <- ifelse(gsa$FDR < 0.05, "#F472B6",
            ifelse(gsa$P < 0.05, "#A78BFA", "#60A5FA"))
gsa$VARIABLE <- factor(gsa$VARIABLE, levels = gsa$VARIABLE[order(gsa$BETA)])

p <- ggplot(gsa, aes(VARIABLE, BETA, fill = fill)) +
  geom_col() + coord_flip() +
  scale_fill_identity() +
  labs(title = "MAGMA cell-typing: T2D heritability enrichment by islet cell-type markers",
       x = NULL, y = "Effect (beta) of marker-set on T2D gene association") +
  theme_bw(base_size = 12) +
  theme(text = ggplot2::element_text(family = "Times New Roman"))

ggsave(file.path(base, "figures/magma_celltype_enrichment.pdf"), p, width = 7.5, height = 5.5, device = cairo_pdf)
ggsave(file.path(base, "figures/magma_celltype_enrichment.png"), p, width = 7.5, height = 5.5, dpi = 200)
cat("magma_celltype_enrichment redrawn:", format(Sys.time()), "\n")
