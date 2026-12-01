# Step 9 external replication — GSE194401 / GSE160472

## 目的
在**独立人群**中复现 19 个 disease x sex 交互 hit（`step1_model_comparison/results/model3_phase2.csv`
中 `interaction_fdr<0.05` 的 19 行；`results/hits_19.csv`）的 ND-vs-T2D 可及性差异方向
（与本研究 LMM `disease_main` 符号比较）。

## 队列可用性结论（详见 results/cohort_feasibility.csv）
| 队列 | 判定 |
|---|---|
| GSE266291/GSE266405 | 本研究自身队列，排除 |
| **GSE194401 (Weng 2023 Nat Commun)** | **唯一有 T2D 供体（7 ND + 4 T2D）且可下载的人胰岛 scATAC 独立队列 → 选定** |
| GSE160472 (Chiou 2021 Nat Genet) | 仅 4 个非糖尿病供体，无 T2D → 作独立 islet cCRE 参照 |
| GSE195460 | 人肾皮质（DKD），组织不符 |
| GSE142465 / GSE150687 | 分别为 scRNA(药物处理)/下丘脑，不符 |
| AMP-T2D | dbGaP 受控访问 |

## Donor 水平 ND-vs-T2D 方向复现（主检验，已完成 2026-09-23）

**管线**：46 plate R1 fastq → bowtie2(bowtie2-align-s --wrapper basic-0, -p 6, hg38 index)
→ SAM 流式解析（python 纯标准库；MAPQ≥30）→ read→cell 条码（plate
`*.SRR_readName_BC_map.txt.gz`，**空格分隔** 3 列：SRR read 名 / 原始 read 名 / `TA:Z:` 条码）
→ QC 细胞过滤（MOESM8 白名单）→ donor×peak Tn5 insertion 计数 → per-donor logCPM →
`glm(logCPM ~ group)` 每 peak 符号检验。脚本：`step9e_prepare_qc.py`（QC 条码集）、
`step9f_run_align_count.sh` + `step9f_count_donor_peak.py`（比对+计数）、
`step9g_donor_level_test.R`（检验+图）、`step9h_chrx_validation.sh`（性别交叉验证）。

**关键实现发现**：
1. 条码 map 文件为**空格分隔**（非 tab）。
2. 不同 prep batch 的 cell key 不同：CW1/CW2 batch 用全 28nt `TA:Z:` 标签，
   918CW1/918CW2/1030CW1/1205CW1/0130PCR batch 用后 16nt（经验证 QC 表存储的是
   16nt 后缀；后缀-16 匹配可恢复全部 batch 的作者 QC 细胞）。统一采用后缀-16 匹配。
3. 比对索引（hg38_index）的序列为 `chr` 前缀命名（SAM rname 为 chr 风格），
   与目录下 Ensembl 命名的 hg38.fa.gz 不同，计数按 chr 风格无误。
4. MOESM8 中 HT6 的 4525 个 QC 细胞与 GEO 全部 3 个 HT6 plate 的条码空间零重叠
   （该供体 QC 细胞对应的文库不在本次下载中），HT6 无法进入检验；
   T2D2 不在 QC 表 → 不过滤（已标注）。

**比对汇总**（46/46 成功，见 results/donor_level/alignment_summary.csv）：
总 read 约 10.2 亿；平均 overall alignment 97.8%（93.5–98.9%），其中 ~60% unique
（其余 multi-mapping 由 MAPQ≥30 过滤）。

**供体水平数据**（results/donor_level/donor_sex_disease.csv）：

| donor | group | plates(有read) | QC reads | 进入检验 |
|---|---|---|---|---|
| HT1 | ND | 6/6 | 128.7M | ✓ |
| HT2 | ND | 1/2 | 45.8M | ✓ |
| HT3 | ND | 1/2 | 0.74M | ✓ |
| HT4 | ND | 3/7 | 7.9M | ✓ |
| HT5 | ND | 1/4 | 1.1M | ✓ |
| HT6 | ND | 0/3 | 0 | ✗ |
| HT7 | ND | 4/4 | 0.25M | ✓ |
| T2D1 | T2D | 2/2 | 29.7M | ✓ |
| T2D2 | T2D | 6/6 | 98.2M | ✓（无 QC 过滤） |
| T2D3 | T2D | 5/5 | 12.0M | ✓ |
| T2D4 | T2D | 5/5 | 14.9M | ✓ |

**性别**：全部 11 个供体 chrY 比例 ≤0.16%（MAPQ≥30）/ ≤0.40%（无 MAPQ 过滤），
无男性双峰信号 → 外部队列**全部为女性**。本研究 LMM 中 sex reference = F、
disease reference = ND（step1 代码），即 `disease_main` 恰为**女性 stratum** 的
T2D 效应，与全女性外部队列直接可比。文献（Weng 2023 正文/MOESM）未公布供体性别，
chrX 比例（0.015–0.026）在该分辨率下无判别力，仅作描述。→ 性别协变量无变异，
模型为 `logCPM ~ group`；男性 stratum 的交互复现不可行（外部队列限制）。

**复现结果**（results/donor_level/replication_per_peak.csv；图 fig4/fig4b）：
- **5/19 方向一致**（CPEB3、KIRREL3、RCN1、ABCB9、RIN3）
- 单侧 binomial p = 0.990；双侧 p = 0.064；Pearson cor(disease_main, beta_ext) = 0.03
- 外部队列 14/19 beta 为负、5/19 为正（5个正效应恰为方向一致hit），而本研究 19/19 disease_main 为正 → **方向未复现**
  （双侧 p=0.064 提示存在反一致的弱趋势）
- 单 peak 均不显著（最小 p = 0.096, PTPN1）；统计功效有限（10 供体，4 T2D）

**结论措辞建议**：在独立的全女性人胰岛 scATAC 队列（GSE194401, 7 ND + 4 T2D）
供体水平 pseudobulk 检验中，19 个 disease×sex 交互 hit 的 T2D 可及性差异方向
**未获复现**（5/19 一致，binomial p≈0.99，双侧 p=0.064）。这提示本研究发现的
disease_main 方向可能为队列特异性或受限于外部队列的小样本（4 T2D）与混杂
（供体来源、病程、批次）；不能排除真交互效应依赖本队列人群特征。 hit peaks 的
独立 islet cCRE 身份（下）支持其为真实调控元件。

## 已完成的降级旁证分析
1. **Weng 2023 islet peak 目录重叠（MOESM5, hg19, 72k peaks）**：19 hit 中 8 个
   （42%）落在其 islet peak 目录，相对 37 个 tested 非 hit（27%）OR=1.94, Fisher p=0.37
   （无显著富集，但 hits 确为 islet 可及元件）。liftOver hg38→hg19。
2. **Chiou 2021 cCRE 目录重叠（GSE160472, hg19, 228,873 细胞类型解析位点）**：
   14/19 (74%) hit 在目录中 vs 28/37 背景，OR=0.90, p=1.0；
   β 细胞可及：11/19 vs 23/37, OR=0.84, p=0.78。
   → 两个独立目录均确认 hit peaks 是一般 islet cCRE，但不特异富集（β 细胞层面同样）。
3. **Weng 2023 T2D 差异基因集（MOESM6, gene 水平）**：19 个 hit 基因中仅 RCAN2 进入
   Weng T2D 基因集（tag=T2D.DN, slope=-0.86）。本研究 RCAN2 disease_main=+0.254（T2D 升高），
   **基因水平方向不一致**（注意 Weng 为基因表达/可及 gene-activity 层面，非同一 peak）。
   → 可检测基因水平方向 0/1。
4. **GSE194401 细胞类型 bigWig 信号（全部 7 种细胞类型，hg19）**：`step9c_bigwig_signal.R`
   计算 56 个 tested peaks 的 mean bigWig 信号（`results/gse194401_bigwig_signal_per_peak.csv`，
   392 行）。**19/19 hit peaks 在 Beta 细胞轨道有可检测信号**（median 3.68 vs 非 hit 4.56,
   Wilcox p=0.86，无差异但均可及）；bigWig 为 ND+T2D 合并轨道，不能区分疾病状态。

## 复现数字汇总（2026-09-23 最终）
- **donor 水平 ND-vs-T2D 方向复现：5/19 一致，binomial p(单侧)=0.99（双侧 0.064）→ 未复现**；
  全女性队列（10 供体进入检验），disease_main 恰对应女性 stratum
- 基因水平（Weng T2D 基因集）：0/1 一致（仅 RCAN2 可测）
- peak 水平独立 cCRE 旁证：8/19 (Weng 目录)、14/19 (Chiou 目录) 为 islet 可及；
  19/19 在 GSE194401 β 细胞 bigWig 有可及信号

## 目录
- `code/` step9a 可行性 → step9b Weng 注释 → step9c bigWig 信号 → step9d Chiou 重叠
  → step9e 图 → step9f/g donor 水平管线（就绪待跑）
- `results/` 各步 CSV（hits_19.csv, tested_peaks_56*.csv, gse194401_bigwig_signal_per_peak.csv,
  donor_qc, 注释表）
- `figures/` fig1 目录成员率; fig2 分细胞类型信号箱线图; fig2b 19-hit x 7 细胞类型热图;
  fig3 hit 外部可测状态; fig4 donor 水平复现散点（外部 beta vs disease_main）;
  fig4b 每 peak 外部 beta 条形图
- `logs/` step9a–h 运行日志 + align/ 每 plate bowtie2 日志

## 环境备注
- R: `export PATH=/mnt/data/scATCA/micromamba/envs/scatca/bin:$PATH`；
  R 包经 `.libPaths("/mnt/data/scATCA/software/Rlib")`（readxl）。
- bowtie2 独立二进制：`software/external_step9/bowtie2-2.5.4-linux-x86_64/`
  （wrapper 缺 perl Sys::Hostname，直接调 `bowtie2-align-s --wrapper basic-0`）。
- 下载器：`software/external_step9/pdl2.sh`（分块并行+错误页校验+断点续传）。
- 坐标：本项目 peaks 为 hg38；Weng MOESM5 与 Chiou GSE160472 为 hg19（已验证：
  按 hg19 lift 后 43/56 重叠，按 hg38 仅 6/56）。
- Weng scATAC 供体：HT1-HT7/T2D1-4（GEO 46 plates）；MOESM8 QC 表另含 HT8/T2D5
  （不在 scATAC series 内，未用）。
- bigWig 完整性：根目录与 bigwig/ 目录各有一份下载副本，部分副本损坏（zlib/r-tree 错误）；
  `step9c_bigwig_signal.R` 对每个细胞类型自动选择第一个可成功 import 的副本，
  最终 7 种细胞类型全部来自有效副本（见 logs/step9c.log 的 "using" 行）。
