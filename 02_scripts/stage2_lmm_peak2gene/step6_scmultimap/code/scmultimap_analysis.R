# scMultiMap cross-validation of 70 LMM peak-gene pairs
#
# Data: 12 MM* donors from GSE200044 (paired multiome beta cells, 22,619 cells)
# Method: scMultiMap v1.0.1 (Su et al., Nat Commun 2025; R package -- the task
#         brief said Python, corrected after checking the official repo).
# Design:
#   Primary: locus level -- one accessibility feature per candidate peak
#            (peak +-25kb locus aggregated from 5kb tiles; same feature as
#            SCENT Tier-2), bsample = donor.
#   Secondary: tile level -- scMultiMap's native resolution; pairs (gene, 5kb
#            tile) for tiles within the peak locus; aggregated per candidate
#            pair (best p, median cor, fraction padj<0.2).
#
# NOTE: the GSE200044 ATAC matrix is a filtered 500bp-bin matrix; peak-level
# accessibility is approximated (see common/README).

set.seed(42)
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({
  library(scMultiMap)
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(GenomicRanges)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "/mnt/data/scATCA"
A_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene")
common_res <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation/_shared_inputs/results")
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step6_scmultimap")
res_dir <- file.path(step_dir, "results")
fig_dir <- file.path(step_dir, "figures")
log_dir <- file.path(step_dir, "logs")
for (d in c(res_dir, fig_dir, log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "scmultimap_analysis.log")
con <- file(log_file, open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  scMultiMap cross-validation (12-donor GSE200044 multiome)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

meta <- read.csv(file.path(common_res, "cell_meta_12donor.csv"), stringsAsFactors = FALSE)
rna <- readRDS(file.path(common_res, "rna_counts_12donor.rds"))
L25 <- readRDS(file.path(common_res, "locus25kb_counts.rds"))
tl <- readRDS(file.path(common_res, "tile5kb_hitgenes.rds"))
cat("cells:", nrow(meta), " genes:", nrow(rna), " loci:", nrow(L25),
    " tiles:", nrow(tl$tiles), "\n")

pairs <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)[, c("gene", "peak", "pair_id")]
pairs <- pairs[pairs$gene %in% rownames(rna) & pairs$peak %in% rownames(L25), ]
cat("pairs to test:", nrow(pairs), "\n")

cells <- meta$cell
rna_sub <- as(rna[unique(pairs$gene), cells], "dgCMatrix")
# Seurat renames features containing underscores -> pre-emptively rename genes
rownames(rna_sub) <- gsub("_", "-", rownames(rna_sub))
pairs$gene <- gsub("_", "-", pairs$gene)
# ChromatinAssay derives feature names from ranges as "chr-start-end":
# use that format everywhere for loci/tiles
fix_name <- function(x) gsub(":", "-", x, fixed = TRUE)
L_sub <- as(L25[unique(pairs$peak), cells], "dgCMatrix")
rownames(L_sub) <- fix_name(rownames(L_sub))
pairs$peak <- fix_name(pairs$peak)

# locus GRanges (for ChromatinAssay)
lp <- strsplit(rownames(L_sub), "[-:]")
locus_gr <- GRanges(
  seqnames = vapply(lp, `[`, "", 1),
  ranges = IRanges(start = as.integer(vapply(lp, `[`, "", 2)),
                   end = as.integer(vapply(lp, `[`, "", 3))))
names(locus_gr) <- rownames(L_sub)

obj <- CreateSeuratObject(counts = rna_sub, assay = "RNA",
  meta.data = data.frame(row.names = cells, donor = meta$donor,
                         sex = meta$sex, disease = meta$disease, celltype = "beta"))
obj[["peak"]] <- CreateChromatinAssay(counts = L_sub, ranges = locus_gr,
                                      seqlevelsStyle = "UCSC")
cat("Seurat object:", ncol(obj), "cells\n")

# ---- Primary: locus level ----
cat("\n[INFO] Primary run: locus level, bsample = donor\n")
t0 <- Sys.time()
res_locus <- scMultiMap(obj, pairs[, c("gene", "peak")], bsample = "donor",
                        gene_assay = "RNA", peak_assay = "peak",
                        p.adjust.method = "BH", irls = TRUE, verbose = TRUE)
cat("runtime:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min; rows:", nrow(res_locus), "\n")
res_locus$pair_id <- paste0(res_locus$peak, ":", res_locus$gene)
write.csv(res_locus, file.path(res_dir, "scMultiMap_locus_results.csv"), row.names = FALSE)

# ---- Secondary: tile level ----
cat("\n[INFO] Secondary run: 5kb-tile level\n")
tiles_gr <- GRanges(tl$tiles$seqnames, IRanges(tl$tiles$start, tl$tiles$end))
names(tiles_gr) <- tl$tiles$tile
loci_exp <- resize(locus_gr[unique(pairs$peak)], width(locus_gr[unique(pairs$peak)]) + 0, "center")
# tiles within +-25kb of each candidate peak
ol <- findOverlaps(resize(locus_gr, width(locus_gr) + 50000, fix = "center"), tiles_gr)
tile_pairs <- data.frame(
  gene = pairs$gene[queryHits(ol)],
  peak = fix_name(names(tiles_gr)[subjectHits(ol)]),
  tile_orig = names(tiles_gr)[subjectHits(ol)],
  pair_id = pairs$pair_id[queryHits(ol)],
  stringsAsFactors = FALSE)
cat("tile-level pairs:", nrow(tile_pairs), " unique tiles:", length(unique(tile_pairs$peak)), "\n")

T_sub <- as(tl$counts[unique(tile_pairs$tile_orig), cells], "dgCMatrix")
rownames(T_sub) <- fix_name(rownames(T_sub))
obj2 <- CreateSeuratObject(counts = rna_sub, assay = "RNA",
  meta.data = data.frame(row.names = cells, donor = meta$donor,
                         sex = meta$sex, disease = meta$disease, celltype = "beta"))
obj2[["peak"]] <- CreateChromatinAssay(counts = T_sub,
                                       ranges = tiles_gr[match(rownames(T_sub), fix_name(names(tiles_gr)))],
                                       seqlevelsStyle = "UCSC")
t0 <- Sys.time()
res_tile <- scMultiMap(obj2, tile_pairs[, c("gene", "peak")], bsample = "donor",
                       gene_assay = "RNA", peak_assay = "peak",
                       p.adjust.method = "BH", irls = TRUE, verbose = TRUE)
cat("runtime:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min; rows:", nrow(res_tile), "\n")
write.csv(res_tile, file.path(res_dir, "scMultiMap_tile_results.csv"), row.names = FALSE)

# aggregate tile-level to candidate-pair level
res_tile$pair_id <- tile_pairs$pair_id[match(paste0(res_tile$peak, ":", res_tile$gene),
                                             paste0(tile_pairs$peak, ":", tile_pairs$gene))]
tile_agg <- res_tile %>%
  group_by(pair_id) %>%
  summarise(n_tiles = n(),
            n_sig_tiles = sum(padj < 0.2, na.rm = TRUE),
            frac_sig = n_sig_tiles / n_tiles,
            min_p = min(pval, na.rm = TRUE),
            cor_best = cor[which.min(pval)],
            cor_med = median(cor, na.rm = TRUE),
            .groups = "drop")
write.csv(tile_agg, file.path(res_dir, "scMultiMap_tile_aggregated.csv"), row.names = FALSE)

# ---- Compare with LMM ----
m3 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
p1 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv"),
  stringsAsFactors = FALSE)
p1_pool <- p1[p1$condition == "pooled", c("pair_id", "beta", "se", "pvalue")]
hits <- m3$pair_id[m3$interaction_p < 0.01]

cmp <- res_locus %>%
  rename(mm_cor = cor, mm_pval = pval, mm_padj = padj, mm_covar = covar) %>%
  left_join(tile_agg, by = "pair_id") %>%
  left_join(m3, by = "pair_id") %>%
  left_join(p1_pool, by = "pair_id", suffix = c("", "_lmm"))
cmp$is_hit <- cmp$pair_id %in% hits
write.csv(cmp, file.path(res_dir, "scMultiMap_vs_LMM.csv"), row.names = FALSE)

cat("\n---- scMultiMap (locus) vs LMM ----\n")
cat("locus rows:", nrow(res_locus), " pairs merged:", nrow(cmp), "\n")
cat("sign concordance (mm_cor vs LMM pooled beta):",
    round(mean(sign(cmp$mm_cor) == sign(cmp$beta), na.rm = TRUE), 3), "\n")
cat("mm padj<0.2:", sum(cmp$mm_padj < 0.2, na.rm = TRUE),
    " padj<0.05:", sum(cmp$mm_padj < 0.05, na.rm = TRUE), "\n")
cat("LMM pooled p<0.05:", sum(cmp$pvalue < 0.05, na.rm = TRUE),
    " overlap with mm padj<0.2:", sum(cmp$mm_padj < 0.2 & cmp$pvalue < 0.05, na.rm = TRUE), "\n")
cat("hits recovered (mm padj<0.2):", sum(cmp$is_hit & cmp$mm_padj < 0.2, na.rm = TRUE),
    "/", sum(cmp$is_hit), "\n")
cat("tile-level: pairs with >=1 sig tile (padj<0.2):",
    sum(cmp$n_sig_tiles >= 1, na.rm = TRUE), "/", sum(!is.na(cmp$n_sig_tiles)), "\n")

# ---- Figures ----
macaron <- c("#60A5FA", "#F472B6", "#A78BFA", "#FACC15")
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
          axis.text = element_text(color = "black"), axis.ticks = element_line(color = "black"))
}

p1 <- ggplot(cmp, aes(x = beta, y = mm_cor, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  scale_color_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "scMultiMap (locus) vs LMM peak-to-gene association",
       subtitle = "12-donor GSE200044 multiome, 22,619 beta cells; color: interaction hit",
       x = "LMM pooled real-RNA beta (27 donors)",
       y = "scMultiMap estimated correlation (per-cell)") +
  theme_pub() + theme(legend.position = "none")

cmp$neglog_mm <- -log10(cmp$mm_pval + 1e-300)
cmp$neglog_lmm <- -log10(cmp$pvalue + 1e-300)
p2 <- ggplot(cmp, aes(x = neglog_lmm, y = neglog_mm, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = c("FALSE" = macaron[3], "TRUE" = macaron[4])) +
  labs(title = "scMultiMap significance vs LMM",
       x = "-log10(LMM pooled p)", y = "-log10(scMultiMap locus p)") +
  theme_pub() + theme(legend.position = "none")

p3 <- ggplot(cmp[!is.na(cmp$frac_sig), ],
             aes(x = reorder(pair_id, -frac_sig), y = frac_sig, fill = is_hit)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "Tile-level support per candidate pair",
       subtitle = "fraction of 5kb tiles within the locus with scMultiMap padj < 0.2",
       x = NULL, y = "fraction significant tiles") +
  theme_pub() + theme(legend.position = "none",
                      axis.text.x = element_text(angle = 60, hjust = 1, size = 7))

ggsave(file.path(fig_dir, "scmultimap_vs_lmm_effect.pdf"), p1, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scmultimap_vs_lmm_effect.png"), p1, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scmultimap_vs_lmm_pvalue.pdf"), p2, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scmultimap_vs_lmm_pvalue.png"), p2, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scmultimap_tile_support.pdf"), p3, width = 12, height = 6)
ggsave(file.path(fig_dir, "scmultimap_tile_support.png"), p3, width = 12, height = 6, dpi = 300)

cat("\nFinished:", format(Sys.time()), "\n")
sink(type = "output"); sink(type = "message"); close(con)
