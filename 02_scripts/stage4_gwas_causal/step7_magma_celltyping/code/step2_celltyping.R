#!/usr/bin/env Rscript
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
# Build cell-type marker gene sets from the annotated seurat subsets + curated islet markers,
# run MAGMA competitive gene-set (cell-typing) analysis for T2D.
suppressMessages({library(Seurat); library(data.table)})

base <- "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step7_magma_celltyping"
res  <- file.path(base, "results")

m <- readRDS("/root/data/seurat_Male_annotated.rds")
f <- readRDS("/root/data/seurat_Female_annotated.rds")
# combine; keep cell barcodes unique
f2 <- f
colnames(f2) <- paste0("F_", colnames(f2))
colnames(m) <- paste0("M_", colnames(m))
DefaultAssay(m) <- "RNA"; DefaultAssay(f2) <- "RNA"
obj <- merge(m, f2)
obj <- JoinLayers(obj)
obj <- NormalizeData(obj, verbose = FALSE)
Idents(obj) <- obj$celltype
major <- c("Beta", "Alpha", "Delta", "PP", "Epsilon", "Acinar", "Ductal",
           "Endothelial", "Stellate", "Macrophage", "Mast", "NK", "DC", "CD4_T", "CD8_T", "B_cell")
obj <- subset(obj, subset = celltype %in% major)
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5,
                     test.use = "wilcox", verbose = FALSE)
fwrite(mk, file.path(res, "seurat_celltype_markers.csv"))
mk <- as.data.table(mk)
sets <- mk[p_val_adj < 0.01, .(genes = list(head(gene[order(-avg_log2FC)], 100))), by = cluster]

curated <- list(
  Beta_curated   = c("INS","IAPP","PDX1","MAFA","SLC30A8","DLK1","PPP1R1A","G6PC2","IGF2","ADCYAP1","SLC38A5","SYT13","DLK1","RIMS2"),
  Alpha_curated  = c("GCG","DPP4","IRX2","ARX","MAFB","GC","SLC38A5","C1QL1","LOXL4"),
  Delta_curated  = c("SST","LEPR","HHEX","BCHE","LPL"),
  PP_curated     = c("PPY","SST"),
  Acinar_curated = c("PRSS1","CPA1","AMY2A","CELA3A","REG1A","REG3A","CPB1","PNLIP"),
  Ductal_curated = c("KRT19","SOX9","CFTR","MUC1","SLC4A4","KRT7","ANXA4"),
  Endothelial_curated = c("VWF","PECAM1","KDR","CD34","ENG","ESAM"),
  Stellate_curated    = c("COL1A1","COL1A2","DCN","PDGFRB","ACTA2","SPARC","COL3A1")
)
for (nm in names(curated)) sets <- rbind(sets, data.table(cluster = nm, genes = list(unique(curated[[nm]]))))

# MAGMA two-column set-annot format
gloc <- fread("/mnt/data/scATCA/software/magma_pkg/build37/NCBI37.3.gene.loc", header = FALSE)
setnames(gloc, c("gid", "chr", "s", "e", "st", "symbol"))
sym2gid <- gloc$gid; names(sym2gid) <- gloc$symbol

lines <- c()
for (i in seq_len(nrow(sets))) {
  g <- sets$genes[[i]]
  gid <- sym2gid[g]
  gid <- gid[!is.na(gid)]
  if (length(gid) >= 5)
    lines <- c(lines, paste0(sets$cluster[i], "\t", paste(gid, collapse = "\n", sep = ""), "\t", sets$cluster[i]))
}
# build two-column properly
rec <- data.table()
for (i in seq_len(nrow(sets))) {
  g <- sets$genes[[i]]
  gid <- sym2gid[g]; gid <- gid[!is.na(gid)]
  if (length(gid) >= 5) rec <- rbind(rec, data.table(set = sets$cluster[i], gid = gid))
}
fwrite(rec, file.path(res, "celltype_marker_sets.txt"), sep = "\t", col.names = FALSE)
fwrite(sets[, .(set = cluster, n_genes = sapply(genes, length))], file.path(res, "celltype_marker_sets_summary.csv"))
print(sets[, .(cluster, n = sapply(genes, length))])
