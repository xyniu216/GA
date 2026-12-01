# Step 4: 可及性为因变量的重算（发现层纠错，2026-10-12）

本目录是论文 v2（方法学警示论文）的核心数据来源，用于替换原 GeneActivity
斜率耦合框架（`step1_model_comparison`，其 19 个"交互 hit"经诊断确认为
GeneActivity 近饱和拟合产生的伪显著，存档备查、不再作为结论依据）。

## 内容

| 文件 | 说明 |
|---|---|
| `code/run_accessibility_recalc.R` | 主分析：供者级 pseudobulk `logCPM ~ 糖尿病×性别 + 数据集 + 年龄 + BMI`，56 个候选 peak，41 供者 |
| `code/run_sensitivity_estimators.R` | 敏感性：metacell OLS + 供者聚类 SE（手写三明治）；供者存在率 logit |
| `code/run_screen105.R` | 105 个四条件可及性 peak 全筛（主估计量） |
| `code/collect_ga_saturation_diagnostics.R` | 70 对 × 4 条件 GeneActivity 近饱和诊断（残差 SD） |
| `code/run_power_analysis.R` | 交互检验功效计算（σ=2.19，臂样本量固定/变动） |
| `code/build_coupling_magma_sets.R` + `results/magma_coupling_sets/` | 耦合基因集 MAGMA 富集 + 2,000 随机集经验零分布 |
| `code/make_cautionary_figures.R` | 论文图 1–3（马克龙配色，PDF+PNG） |
| `results/tableS1_three_layer_comparison.csv` | 附表 S1：70 对三层结果对照（GA / 可及性重算 / 真实 RNA） |
| `results/tableS2_saturated_fits.csv` | 附表 S2：13 个近饱和拟合全表 |

## 核心结论（全部经至少两种独立估计量交叉验证）

1. 56 候选 peak 可及性重算：交互/疾病/性别均无一 FDR<0.05（交互最小 p=0.023）；
2. 105-peak 全筛：交互最小 p=0.0093（FDR=0.10），无 FDR 级发现；
3. 旧 19 个 GA hit：仅 1/19 达 nominal（PTPN1 关联 peak，p=0.037）；
4. GeneActivity 近饱和：280 个条件拟合中 13 个残差 SD<0.01（6 个精确为 0）；
5. 功效：T2D_F=4 时功效 0.16–0.81；|β|≤3 即便 T2D_F=500 功效天花板 <0.8。

## 环境

R 4.5（`/root/yes/envs/r45/bin/Rscript`）+ Rlib；除 qs/Matrix 外无依赖
（聚类标准误为手写实现，不依赖 lme4）。MAGMA v1.10：
`/mnt/data/scATCA/software/magma_bin`。
