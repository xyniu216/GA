# Step 9e: Figures for external replication (macaron palette, theme_bw, PDF+PNG).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(ggplot2); library(scales)})
S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
FIG <- file.path(S9, "figures")
c_blue <- "#60A5FA"; c_pink <- "#F472B6"; c_purple <- "#A78BFA"; c_yellow <- "#FACC15"
save_fig <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

hits <- fread(file.path(S9, "results/hits_19.csv"))
weng <- fread(file.path(S9, "results/tested_peaks_56_weng_annot.csv"))
chi  <- fread(file.path(S9, "results/tested_peaks_56_chiou_annot.csv"))

## Fig 1: catalog membership, hit vs non-hit (Weng + Chiou side by side)
w <- weng[, .(catalog = "Weng2023\n(GSE194401)", is_hit, in_cat = in_weng_catalog)]
c <- chi[,  .(catalog = "Chiou2021\n(GSE160472)", is_hit, in_cat = in_chiou_catalog)]
m <- rbind(w, c)
m$set <- ifelse(m$is_hit, "19 interaction\nhits", "37 tested\nnon-hits")
m$in_cat <- ifelse(m$in_cat, "In independent islet cCRE catalog", "Not in catalog")
p1 <- ggplot(m, aes(set, fill = in_cat)) + geom_bar(position = "fill") +
  facet_wrap(~catalog) + scale_fill_manual(values = c(c_blue, c_pink)) +
  scale_y_continuous(labels = percent) + theme_bw() +
  labs(x = NULL, y = "Fraction of peaks", fill = NULL,
       title = "Membership of tested peaks in independent islet snATAC cCRE catalogs")
save_fig(p1, "fig1_catalog_membership", 8, 4.5)

## Fig 2: bigWig mean signal per cell type (if download finished)
bwcsv <- file.path(S9, "results/gse194401_bigwig_signal_per_peak.csv")
if (file.exists(bwcsv)) {
  s <- fread(bwcsv)
  s$set <- ifelse(s$is_hit, "19 interaction\nhits", "37 tested\nnon-hits")
  ct_lev <- c("Beta","Alpha","Delta","PP","Epsilon","Duct","PSC")
  s$celltype <- factor(s$celltype, levels = ct_lev[ct_lev %in% s$celltype])
  p2 <- ggplot(s, aes(celltype, log10(mean_signal + 1e-3), color = set, fill = set)) +
    geom_boxplot(alpha = 0.55, outlier.size = 0.6, position = position_dodge(width = 0.8)) +
    scale_color_manual(values = c("19 interaction\nhits" = "#A78BFA",
                                  "37 tested\nnon-hits" = "#60A5FA")) +
    scale_fill_manual(values = c("19 interaction\nhits" = "#F472B6",
                                 "37 tested\nnon-hits" = "#FACC15")) +
    theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = "Cell type", y = expression(log[10] ~ "(mean bigWig signal + 1e-3)"),
         color = NULL, fill = NULL,
         title = "GSE194401 cell-type accessibility at tested peaks",
         subtitle = "Pooled ND+T2D donor tracks; cell types resolved, disease status not")
  save_fig(p2, "fig2_bigwig_celltype_signal", 7.5, 5)
  # heatmap over 19 hits
  h <- s[is_hit == TRUE]
  hits$peak_coord <- sub(":.*$", "", hits$pair_id)
  h <- merge(h, hits[, .(peak = peak_coord, label = pair_id, fdr = interaction_fdr)], by = "peak")
  h$label <- factor(h$label, levels = hits$pair_id[order(hits$interaction_fdr)])
  h$celltype <- factor(h$celltype, levels = ct_lev[ct_lev %in% s$celltype])
  p2b <- ggplot(h, aes(celltype, label, fill = log10(mean_signal + 1e-3))) +
    geom_tile() + scale_fill_gradient(low = "white", high = "#F472B6") + theme_bw() +
    labs(x = "Cell type", y = NULL, fill = expression(log[10] ~ signal),
         title = "19 interaction-hit peaks across islet cell types (GSE194401)",
         subtitle = "Pooled ND+T2D donor tracks (mean bigWig signal, hg19); peaks ordered by interaction FDR")
  save_fig(p2b, "fig2b_bigwig_hit_heatmap", 6.5, 7)
}

## Fig 3: our LMM effect sizes colored by external evidence tier
hits$evidence <- "not testable externally (raw data inaccessible)"
hits$evidence[hits$gene == "RCAN2"] <- "gene-level direction tested (Weng2023 T2D.DN: inconsistent)"
hits$pair_id <- factor(hits$pair_id, levels = hits$pair_id[order(hits$disease_main)])
p3 <- ggplot(hits, aes(disease_main, pair_id, color = evidence)) +
  geom_point(size = 2.4) + geom_vline(xintercept = 0, linetype = 2) +
  scale_color_manual(values = c(c_purple, c_pink)) + theme_bw() +
  labs(x = "LMM disease_main beta (this study)", y = NULL, color = "External replication",
       title = "19 disease x sex interaction hits: external testability status")
save_fig(p3, "fig3_hits_external_status", 8.5, 6)

cat("figures written to", FIG, "\n")
