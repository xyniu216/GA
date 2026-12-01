# scATCA Stage 1: Data QC and Integration
# 运行环境: micromamba scatca env

setwd("/mnt/nfs_scATAT/scATCA")

library(Seurat)
library(Signac)
library(qs)
library(ggplot2)
library(patchwork)

# 输出目录
stage1_dir <- "/mnt/nfs_scATAT/scATCA/stage1_data_prep"
results_dir <- file.path(stage1_dir, "results")
figures_dir <- file.path(stage1_dir, "figures")
logs_dir <- file.path(stage1_dir, "logs")

dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(logs_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(logs_dir, "stage1_run.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  scATCA Stage 1: Data QC and Integration\n")
cat("  运行时间:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ===================== Step 1: scRNA-seq QC and Beta subset =====================

cat("========== Step 1: scRNA-seq 数据加载与质控 ==========\n")

rna_qs_path <- "/mnt/nfs_scATAT/scATCA/GSE266291_scRNA/processed_rna.qs"
cat("[Stage1] 加载 scRNA-seq 对象...\n")
cat("  文件:", rna_qs_path, "\n")
cat("  大小:", round(file.size(rna_qs_path) / 1024^3, 2), "GB\n")

rna_obj <- qread(rna_qs_path, use_alt_rep = TRUE, nthreads = 1)
cat("  总细胞数:", ncol(rna_obj), "\n")
cat("  总基因数:", nrow(rna_obj), "\n\n")

# 检查关键列
cat("[Stage1] RNA metadata 关键列:\n")
cat("  donor_col: Library\n")
cat("  sex_col: Sex\n")
cat("  cond_col: diabetes_status\n")
cat("  celltype_col: celltype_qadir\n\n")

# 添加 condition 标签
rna_obj$condition <- paste0(rna_obj$diabetes_status, "_", rna_obj$Sex)
rna_obj$condition <- gsub(" ", "", rna_obj$condition)
rna_obj$condition <- gsub("T2DM", "T2D", rna_obj$condition)
rna_obj$condition <- gsub("Female", "F", rna_obj$condition)
rna_obj$condition <- gsub("Male", "M", rna_obj$condition)

# 质控前统计
cat("[Stage1] 质控前细胞统计:\n")
cat("  线粒体比例中位数:", median(rna_obj$percent.mt), "%\n")
cat("  nFeature_RNA 中位数:", median(rna_obj$nFeature_RNA), "\n")
cat("  nCount_RNA 中位数:", median(rna_obj$nCount_RNA), "\n\n")

# 质控阈值 (Regner et al. 标准)
# percent.mt < 20%, nFeature_RNA > 500 & < 8000
rna_qc <- subset(
  rna_obj,
  subset = percent.mt < 20 & nFeature_RNA > 500 & nFeature_RNA < 8000
)
cat("[Stage1] 质控后细胞数:", ncol(rna_qc), "\n")
cat("[Stage1] 质控去除细胞数:", ncol(rna_obj) - ncol(rna_qc), "\n\n")

# 提取 Beta 细胞
beta_rna <- subset(rna_qc, subset = celltype_qadir == "beta")
cat("[Stage1] Beta 细胞数:", ncol(beta_rna), "\n\n")

# Beta 细胞 condition 统计
beta_rna_meta <- beta_rna@meta.data
beta_donor_table <- table(beta_rna_meta$condition, beta_rna_meta$Library)
beta_donor_per_condition <- apply(beta_donor_table > 0, 1, sum)
beta_cell_per_condition <- table(beta_rna_meta$condition)

cat("[Stage1] Beta 细胞中每 condition 的 donor 数量:\n")
print(beta_donor_per_condition)
cat("\n")

cat("[Stage1] Beta 细胞中每 condition 的细胞数量:\n")
print(beta_cell_per_condition)
cat("\n")

# 保存 Beta RNA 对象
beta_rna_path <- file.path(results_dir, "beta_rna_qc.qs")
qsave(beta_rna, beta_rna_path, nthreads = 4)
cat("[Stage1] Beta RNA 对象已保存:", beta_rna_path, "\n")
cat("  大小:", round(file.size(beta_rna_path) / 1024^3, 2), "GB\n\n")

# QC 可视化
qc_plot <- VlnPlot(
  beta_rna,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3,
  pt.size = 0
)
ggsave(
  filename = file.path(figures_dir, "beta_rna_qc_violin.pdf"),
  plot = qc_plot,
  width = 12, height = 4
)
cat("[Stage1] Beta RNA QC violin plot 已保存\n\n")

# 保存关键统计量
rna_total_cells <- ncol(rna_obj)
rna_qc_cells <- ncol(rna_qc)

# 释放内存
rm(rna_obj, rna_qc)
gc()

# ===================== Step 2: snATAC-seq QC and Beta subset =====================

cat("========== Step 2: snATAC-seq 数据加载与质控 ==========\n")

atac_qs_path <- "/mnt/nfs_scATAT/scATCA/GSE266405_snATAC/hm.integrated.dfree.macs2.chromvarmacs2.conns.qs"
cat("[Stage1] 加载 snATAC-seq 对象...\n")
cat("  文件:", atac_qs_path, "\n")
cat("  大小:", round(file.size(atac_qs_path) / 1024^3, 2), "GB\n")

atac_obj <- qread(atac_qs_path, use_alt_rep = TRUE, nthreads = 1)
cat("  总细胞数:", ncol(atac_obj), "\n")
cat("  Metadata 列数:", ncol(atac_obj@meta.data), "\n\n")

# 检查关键列
cat("[Stage1] ATAC metadata 关键列:\n")
cat("  donor_col: sample\n")
cat("  sex_col: sex\n")
cat("  celltype_col: celltype\n\n")

# ATAC 对象可能没有 diabetes_status，需要从 RNA label transfer 推断或使用 sample 映射
# 这里先使用现有列，后续 Stage 2 再做 label transfer
atac_obj$condition <- paste0(atac_obj$disease_status, "_", atac_obj$sex)
# 如果 disease_status 不存在，则创建 NA
if (!"disease_status" %in% colnames(atac_obj@meta.data)) {
  cat("[Stage1] ATAC 对象缺少 disease_status，需要后续通过 label transfer 或 sample 映射添加\n")
  atac_obj$disease_status <- NA
  atac_obj$condition <- NA
} else {
  atac_obj$condition <- gsub(" ", "", atac_obj$condition)
  atac_obj$condition <- gsub("T2DM", "T2D", atac_obj$condition)
  atac_obj$condition <- gsub("female", "F", atac_obj$condition)
  atac_obj$condition <- gsub("male", "M", atac_obj$condition)
}

# ATAC QC 阈值: TSS enrichment > 8, nCount_ATAC > 1000
# 注: ATAC 对象已经是处理后的，这里只做基本筛选
atac_qc <- subset(
  atac_obj,
  subset = TSS.enrichment > 8 & nCount_ATAC > 1000
)
cat("[Stage1] ATAC 质控后细胞数:", ncol(atac_qc), "\n")
cat("[Stage1] ATAC 质控去除细胞数:", ncol(atac_obj) - ncol(atac_qc), "\n\n")

# 提取 Beta 细胞
beta_atac <- subset(atac_qc, subset = celltype == "beta")
cat("[Stage1] Beta ATAC 细胞数:", ncol(beta_atac), "\n\n")

# 保存 Beta ATAC 对象
beta_atac_path <- file.path(results_dir, "beta_atac_qc.qs")
qsave(beta_atac, beta_atac_path, nthreads = 4)
cat("[Stage1] Beta ATAC 对象已保存:", beta_atac_path, "\n")
cat("  大小:", round(file.size(beta_atac_path) / 1024^3, 2), "GB\n\n")

# ATAC QC 可视化
if ("TSS.enrichment" %in% colnames(beta_atac@meta.data)) {
  atac_qc_plot <- VlnPlot(
    beta_atac,
    features = c("nCount_ATAC", "nFeature_ATAC", "TSS.enrichment"),
    ncol = 3,
    pt.size = 0
  )
  ggsave(
    filename = file.path(figures_dir, "beta_atac_qc_violin.pdf"),
    plot = atac_qc_plot,
    width = 12, height = 4
  )
  cat("[Stage1] Beta ATAC QC violin plot 已保存\n\n")
}

# 保存关键统计量
atac_total_cells <- ncol(atac_obj)
atac_qc_cells <- ncol(atac_qc)

# 释放内存
rm(atac_obj, atac_qc)
gc()

# ===================== Step 3: 保存 Stage 1 摘要 =====================

summary_df <- data.frame(
  Metric = c(
    "RNA total cells", "RNA QC cells", "RNA Beta cells",
    "ATAC total cells", "ATAC QC cells", "ATAC Beta cells",
    "ND_F donors (RNA Beta)", "ND_M donors (RNA Beta)",
    "T2D_F donors (RNA Beta)", "T2D_M donors (RNA Beta)"
  ),
  Value = c(
    rna_total_cells, rna_qc_cells, ncol(beta_rna),
    atac_total_cells, atac_qc_cells, ncol(beta_atac),
    as.numeric(beta_donor_per_condition["ND_F"]),
    as.numeric(beta_donor_per_condition["ND_M"]),
    as.numeric(beta_donor_per_condition["T2D_F"]),
    as.numeric(beta_donor_per_condition["T2D_M"])
  )
)

summary_csv <- file.path(results_dir, "stage1_summary.csv")
write.csv(summary_df, summary_csv, row.names = FALSE)
cat("[Stage1] 摘要已保存:", summary_csv, "\n\n")

cat("================================================\n")
cat("  Stage 1 完成\n")
cat("================================================\n")

sink(type = "output")
sink(type = "message")
close(con)
