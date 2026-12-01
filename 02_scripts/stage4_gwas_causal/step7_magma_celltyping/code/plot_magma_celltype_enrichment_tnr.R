#!/usr/bin/env Rscript
# Replot-only script (Times New Roman redraw): MAGMA cell-typing enrichment bar chart.
# Reads the existing MAGMA GSA results and redraws figures/magma_celltype_enrichment.{pdf,png}.
# Original figure-generating code was an interactive session; this reproduces it faithfully
# (same data, colours, layout) with Times New Roman as the only change.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))

base <- "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step7_magma_celltyping"
fig  <- file.path(base, "figures")
dir.create(fig, showWarnings = FALSE, recursive = TRUE)

gsa <- fread(file.path(base, "results/t2d_celltype_gsa.csv"))
gsa$colour <- ifelse(gsa$FDR < 0.05, "#F472B6", ifelse(gsa$P < 0.05, "#A78BFA", "#60A5FA"))
gsa$VARIABLE <- reorder(gsa$VARIABLE, gsa$BETA)

p <- ggplot(gsa, aes(VARIABLE, BETA, fill = colour)) +
  geom_col(width = 0.85) + coord_flip() +
  scale_fill_identity() +
  labs(title = "MAGMA cell-typing: T2D heritability enrichment by islet cell-type marker sets",
       x = NULL, y = "Effect (beta) of marker-set on T2D gene association") +
  theme_bw()

ggsave(file.path(fig, "magma_celltype_enrichment.pdf"), p, width = 7.5, height = 5.5)
ggsave(file.path(fig, "magma_celltype_enrichment.png"), p, width = 7.5, height = 5.5, dpi = 200)
cat("MAGMA REPLOT DONE\n")
