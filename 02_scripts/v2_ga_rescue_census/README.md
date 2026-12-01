# v2 GA Rescue Census — donor-level re-computation of the genome-wide GA near-saturation census on rescued quantification

Date: 2026-10-16. Directory: `02_scripts/v2_ga_rescue_census/` (`code/ results/ figures/ logs/`).
Purpose: v2 投稿前救援复算。用定量正确的救援矩阵（`v1_accessibility_layer/results/donor_peak_pseudobulk_counts.qs`，406,890 consensus peaks × 49 供者，整数计数）在**供者级**重算 GA 近饱和普查，判定 v2 核心现象（GA 在供者级 peak–基因耦合分析中制造伪显著疾病×性别交互）在干净定量下是否依然成立，并与缺陷版（`donor_peak_pseudobulk_counts_origflawed.qs`，provenance only）做**同一 grain** 的对照。

## 口径（与旧普查/v1 的对齐）

- **普查对全集**：与 step4b 旧普查完全同一批 120,363 个 peak–基因对（`step4b_genome_wide_calibration/results/genome_wide_saturation_census.csv` 的 pair 列表）× 4 条件（ND_F/ND_M/T2D_F/T2D_M）= 481,452 个条件级拟合。
- **GA 窗口**：与 step0（`step0_build_integrated_metacell_expr.R`）完全一致——gene body + 两侧各 2 kb（TSS 侧为 TSS−2kb），按 gene_name split+reduce；GA = 窗口内 peak 计数之和（findOverlaps）。gene regions 来源：`v1_accessibility_layer/results/peaks_gr_gene_regions.qs$gene_regions`（55,685 基因），已验证与用 `reference/hg38_genome/gencode.v19.lifted_to_hg38.genes.rds` 按 step0 代码重建的结果完全一致。
- **供者与归一化**：主分析 41 供者（ND_F 10 / ND_M 16 / T2D_F 4 / T2D_M 11；Pre 8 供者排除）。GA 与 accessibility 均为供者级 logCPM，先验 0.5（v1_accessibility_layer README 口径）：`log2((count+0.5)/((lib+1)/1e6))`，lib 为该矩阵全部 peak 的供者计数总和。clean 版 accessibility 的 census peak → consensus peak 映射为 1:1（98,360/98,360 峰恰好重叠 1 个 consensus peak）。
- **拟合**：每对 × 每条件 OLS `GA ~ accessibility`（条件内 n = 10/16/4/11），取残差 SD（df = n−2）、R²、斜率。NA 口径同旧普查（条件内可及性零方差 sxx<1e-12 记 NA）；供者级伪 bulk 后零方差几乎不出现（clean/flawed 均 0 NA，而旧 metacell 级普查 37.5% NA）。
- **批量化**：全部 481,452 个拟合用矩阵投影向量化（每条件一次 `rowSums(dx*dy)`），无逐对循环。
- **focal_share / n_window（census 表内）**：沿用旧普查口径（n_window = 基因 reduce 后 range 数，focal_share = 1/n_window，直接从旧普查表结转，纯注释）。
- **focal_share_raw / acc_sparsity / n_window_peaks**：风险模型特征，口径同 `build_risk_features_main.R`——focal_share_raw = 条件内各供者 `acc_raw / max(win_raw, 1)` 的均值（窗口 = 基因首个 reduced range ±2 kb 内容纳的 peak 集，clean 用 406,890 consensus 峰、flawed 用 137,811 旧峰）；acc_sparsity = 条件内原始计数为零的供者比例。
- **CAI**：供者级类比 `run_cai_parameter_space.R`——窗口（同 focal_share_raw 定义）内 peak（cap 50，seed 42）在 log1p(库归一 ×1e4) 供者计数上跨 41 供者的平均 |r|；窗口 peak <2 记 NA。
- **饱和定义**：resid_sd < 0.05（近饱和）；严格定义 + R² > 0.9。阈值与旧普查相同（注意：旧普查为 metacell 级 log1p-CPM 尺度，本普查为供者级 prior-0.5 logCPM 尺度，绝对值不直接可比，结论以同一 grain 的 clean-vs-flawed 对比为准）。

## 核心结果（2026-10-16；logs/03_analysis.log）

### 1. 全基因组近饱和率（供者级，481,452 拟合全部可检验）

| 版本 | 总体 rate (95%CI) | 严格 rate (95%CI) | ND_F | ND_M | T2D_F | T2D_M |
|---|---|---|---|---|---|---|
| **clean（救援定量）** | **9.80% (9.72–9.89)** | **9.14% (9.06–9.22)** | 3.99% | 2.47% | **19.63%** | 13.12% |
| flawed（原缺陷定量） | 0.57% (0.55–0.59) | 0.57% | 2.28% | 0% | **0%** | 0% |

- 干净定量下近饱和**依然全基因组普遍存在**（9.8%，47,205/481,452），且 T2D_F 最高（19.6%）——v2 核心方向性结论（T2D_F 偏斜解释假 hit 的性别交互方向）在干净定量下**保持**。
- 同 grain 对照：缺陷版几乎完全检测不到近饱和（0.57%；T2D 条件全 0，因全部 15 个 T2D 供者都在 GSE169453，其片段只定量到 GSE266405 的 peak 上 → GA/可及性近恒定 → 残差巨大）。**17× 的差异说明旧 metacell 级数字（17.27%）混入了定量缺陷的扭曲，但"近饱和普遍存在且 T2D_F 最高"不是缺陷制造的假象。**

### 2. 双峰（fig2 / rescue_bimodality_em.csv）

- clean 供者级残差 SD **保持双峰**：2-成分高斯 EM（log10 尺度，模态初始化）得近饱和峰 mode ≈ 0.007（权重 6.3%）、主峰 mode ≈ 0.32；直方图谷位于 resid_sd ≈ 0.018（谷 bin 计数 1,031 vs 近饱和峰 bin 8,478、主峰 bin >19,000）。
- 注：主峰位置（~0.2–0.5）与旧 metacell 级（0.5–1.5）不同，为 grain/归一化尺度差异；双峰结构与"自相关饱和"机制在干净定量下成立。

### 3. 70 对候选集（rescue_70pairs_saturation.csv，原口径 B 13/280 的供者级类比）

| 版本 | sat (resid_sd<0.05) | 严格 (+R²>0.9) | 中位 resid_sd |
|---|---|---|---|
| clean 供者级 | **22/280 (7.9%)** | 5/280 (1.8%) | 0.235 |
| flawed 供者级 | 0/280 | 0/280 | 2.37 |
| （参考）原 metacell 级 | 13/280 | — | — |

- 分条件（clean）：T2D_F 13/70、T2D_M 9/70、ND_F 0、ND_M 0。
- 候选集在干净基因组背景同条件分布中的残差 SD 分位数：中位 45.5%（IQR 21–68%）——候选集并非来自极端饱和区（与旧结论一致）。

### 4. 风险模型（risk_model_rescue.csv；3 特征 logistic，口径同 step4b）

- 训练：clean 70 对 × 4 条件 = 280 行（22 个饱和）。训练 AUC = **0.958**（glm 有近分离警告：fitted 0/1、未收敛；系数方向可解释但数值不稳定，原样报告）。
- 全基因组背景外验（非候选对，467,784 行）：AUC = **0.407**（<0.5）。原因：供者级饱和由**低** ga_sd 驱动（训练集 ga_sd 系数 −27.8），而该关系在基因组背景下反转/不成立——**供者级风险评分的排序能力不可迁移**（比旧 metacell 级的 0.761 外验更差）。
- 阈值迁移：训练集 Youden 最优阈值 0.470 移到背景 → 灵敏度 5.9%、特异度 99.8%、**PPV 72.9%**（背景流行率 8.2%；n_pos = 3,118）。高 PPV 但极低灵敏度：只能回收一小部分饱和区。
- 置换重要性（背景 AUC 下降）：ga_sd −0.093（主导，且为负向），acc_sparsity / focal_share_raw ≈ 0。
- 对照：缺陷版训练集 0 个饱和行 → 模型退化（训练 AUC NaN，背景 AUC 0.619 无意义）。

### 5. CAI 危险图（fig3，fig11B 对应新版）

- clean：focal_share_raw 0.2–0.5 区间近饱和率 18–69%（CAI 越高越危险；CAI NA 行——窗口 <2 peak 的基因——饱和率 55–94%，即单峰窗口退化情形）；focal_share_raw ≤0.05 仅 3–7%。
- flawed：全参数空间 ≈ 0%。**focal 主导（GA 窗口物理构造）在干净定量下仍是近饱和的首要决定因素。**

## 判定

**GA 的物理构造缺陷（focal peak 主导 GA 窗口 → GA 与可及性自相关饱和）是伪显著交互的主凶，且不是定量缺陷的假象**：干净定量下近饱和依然存在（9.8% 全基因组、双峰、T2D_F 最高 19.6%、危险图由 focal_share 主导）；原缺陷矩阵只是**掩盖**了它（同 grain 0.57%，T2D 条件为 0），同时毁掉了一切基于 GSE169453 的疾病信号。v2 论文需要修订的数字：全基因组近饱和率 17.27%（metacell 级、含缺陷定量）→ 供者级干净定量 **9.80% (9.72–9.89)**；T2D_F 29.1% → **19.63% (19.41–19.85)**；候选集 13/280（metacell 级）→ 供者级 **22/280**（严格 5/280）；风险模型背景 AUC 0.761 → **0.407**（排序不可迁移，论文"评分需按背景重标定"建议加强）；阈值迁移 PPV 10.5% → 72.9%（但灵敏度 5.9%，仍不可直接迁移）。

## 文件

| 文件 | 说明 |
|---|---|
| `code/01_build_ga_donor_matrices.R` | 供者级 GA/acc 矩阵构建（clean+flawed，窗口口径同 step0） |
| `code/02_run_census.R` | 481,452 拟合向量化普查 + 供者级 CAI |
| `code/02b_70pairs_fits.R` | 全部 70 对（含 9 对窗口外 peak）供者级拟合 + 风险特征 |
| `code/03_analysis.R` | 近饱和率/双峰/70 对/风险模型 |
| `code/04_figures.R` | 4 张图（Macron 配色、serif、PDF+PNG 300dpi） |
| `results/rescue_census_genomewide.csv` | 主结果表：clean/flawed × 总体+分条件的近饱和率与 CI |
| `results/rescue_vs_flawed_comparison.csv` | 同 grain 干净 vs 缺陷对比（含差值） |
| `results/rescue_census_full_clean.qs` / `..._flawed.qs` | 481,452 行全量分对结果（qs 分批存储） |
| `results/rescue_70pairs_saturation.csv` (+ `_bycond.csv`) | 70 对饱和数（22/280 类比 13/280） |
| `results/risk_model_rescue.csv` (+ `_coefficients.csv`) | 风险模型 AUC/置换重要性/阈值迁移 |
| `results/rescue_bimodality_em.csv` | 双峰 EM 参数 |
| `results/cai_donor_level.qs` | 供者级 CAI（clean+flawed） |
| `results/donor_matrices_clean.qs` / `..._flawed.qs` | 供者级 GA logCPM、acc logCPM/raw、窗口原始计数、norm_counts |
| `figures/fig1_residSD_clean_vs_flawed.{pdf,png}` | 干净 vs 缺陷残差 SD 分布（双面板） |
| `figures/fig2_residSD_bimodal_clean.{pdf,png}` | 干净矩阵双峰（fig11A 对应新版） |
| `figures/fig3_danger_map_cai.{pdf,png}` | CAI×focal_share 危险图（fig11B 对应新版，clean/flawed 双面板） |
| `figures/fig4_condition_rate_bars.{pdf,png}` | 分条件近饱和率条形图（干净 vs 缺陷） |
| `logs/` | 01–04 全部运行日志 |

## 环境

R 4.5（`/root/yes/envs/r45/bin/Rscript`），R_LIBS_USER=`/mnt/data/scATCA/software/Rlib`；qs 0.27.3、Matrix 1.7.6、GenomicRanges 1.62.1、data.table、ggplot2 4.0.3。

## 注意事项 / 局限

1. 供者级 n 小（T2D_F 仅 4 供者）：残差 SD 的抽样噪声大，近饱和率分条件解释需谨慎（T2D_F 19.6% 基于 n=4 的拟合）。
2. 旧普查（metacell 级，n=2170）与新普查（供者级，n≈10）grain 不同：绝对率与分布形状不可直接比，论文中并列呈现时须注明。
3. 风险模型 glm 在 280 行训练集上近分离（警告 fitted 0/1、未收敛）；如需稳定系数建议 Firth logistic（未安装）。
4. focal_share_raw 均值对窗口外（intergenic）peak 的对比可有 >1 的离群值（与 build_risk_features_main.R 原口径一致）。
