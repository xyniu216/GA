# Step 4b: 全基因组 GeneActivity 近饱和校准（v2 最薄一环补强，2026-10-16）

## 动机

v2 的核心定量证据（13/280 条件近饱和、模拟 FPR≈100%、风险模型 AUC 0.998/0.985）
均基于 70 对候选集。"从候选集外推全基因组"是反驳准备中标记的**最薄一环**。
本步骤将推断升级为**全基因组普查**（非抽样）。

## 方法

- 普查全集：全部 120,363 个 peak–基因对（peaks 重叠 GA 窗口 gene body+TSS±2kb，
  与 step0 构建 GA 的 findOverlaps 口径完全一致）× 4 条件
  （ND_F/ND_M/T2D_F/T2D_M）= 481,452 个条件级拟合。
- 拟合口径与 `step4_accessibility_recalc/code/collect_ga_saturation_diagnostics.R`
  一致：每对×每条件在 metacell（n=2,170）上 OLS `GA ~ accessibility`，
  取残差 SD、R²、斜率。
- 37.5%（180,607/481,304）的条件级拟合因条件内可及性零方差不可检验（NA），
  近饱和率以可检验拟合为分母。
- CAI 口径与 `run_cai_parameter_space.R` 一致（metacell 级原始计数相关，
  窗口 cap 50 peaks）。
- 风险模型外验：以 70 对集（280 条件行）训练的 logistic(3feat) 原样应用于
  全基因组背景（仅在非候选对上评估）。

## 核心结果（2026-10-16，logs/analyze_genome_wide_calibration.log）

| 指标 | 数值 |
|---|---|
| 全基因组近饱和率（resid_sd<0.05） | **17.27%**（51,943/300,697 可检验；95%CI 17.14–17.41%） |
| 严格定义（+R²>0.9） | 17.27%（51,938/300,697）——与宽松定义几乎相同，证明是**自相关饱和**而非低方差假象 |
| 每条件近饱和率 | ND_F 13.5%、ND_M 17.0%、T2D_F **29.1%**、T2D_M 22.4% |
| 残差 SD 分布 | **双峰**：健康峰 ~0.5–1.5，近饱和峰 ~0.005–0.02，两峰分离清晰 |
| 70 对候选集分位数 | 残差 SD 处于全基因组**中位 84.4 百分位**（IQR 69.1–94.6）——候选集并非挑选自饱和区 |
| 风险模型全基因组外验 | AUC 0.761；置换重要性 ga_sd 主导（ΔAUC 0.257） |
| 候选集阈值 0.202 迁移 | PPV 降至 10.5%（灵敏度 98.1%、特异度 10.0%）——**阈值不可跨背景迁移，需按代表背景重标定** |
| 假阳性负担 | 每检验 1 万对，期望 1,727 对落入近饱和区（严格 1,079）→ 按模拟 FPR≈100%，期望假阳性 ~1,700/万对 |

## 论文叙事含义

1. 近饱和是**全基因组普遍现象**（17.3%），不是候选集人为产物——"定量证据"从
   70 对升级为 481,452 个拟合的普查；
2. 70 对候选集分位中位 84%：19 个假 hit 并非来自"选了一批病态对"，而是来自
   候选集中 13/280（4.6%）意外落入饱和区的拟合——即使污染率仅 4.6%，在
   饱和区 FPR≈100% 的条件下足以产生整条假 hit 列表；
3. 风险模型排序能力可迁移（AUC 0.761）但阈值不可迁移——支持论文"清单优先、
   评分需按背景重标定"的建议；
4. T2D_F 条件近饱和率最高（29.1%）——解释了为什么假 hit 的性别交互方向
   系统性偏向女性。

## 文件

| 文件 | 说明 |
|---|---|
| `code/run_genome_wide_calibration.R` | 全普查主计算（12 万对×4 条件） |
| `code/analyze_genome_wide_calibration.R` | 分析+图 |
| `results/genome_wide_saturation_census.csv` | 481,452 行全量结果 |
| `results/candidate_percentile_genomewide.csv` | 70 对候选集逐条件分位数 |
| `figures/fig11A_genomewide_residSD_distribution.{pdf,png}` | 残差 SD 双峰分布+候选 rug |
| `figures/fig11B_danger_map_genomewide.{pdf,png}` | focal_share×CAI 全基因组危险图 |
| `logs/run_genome_wide_calibration.log` | 主计算日志 |
| `logs/analyze_genome_wide_calibration.log` | 分析日志（全部数字） |

## 环境

R 4.5（`/root/yes/envs/r45/bin/Rscript`）+ qs/Matrix/GenomicRanges；
输入 `step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs`
（2,170 metacells × 137,811 peaks ATAC；× 55,685 genes GA）。
