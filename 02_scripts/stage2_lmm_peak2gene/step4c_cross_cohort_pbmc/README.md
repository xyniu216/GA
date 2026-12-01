# step4c: Independent-cohort validation of the GeneActivity near-saturation diagnosis (10x PBMC 10k multiome)

## Purpose

The main cohort (human islet scATAC) showed that GeneActivity (GA) — the ATAC-derived
gene-activity proxy — undergoes "near-saturation" in donor-level peak–gene coupling fits
(residual SD < 0.05 in OLS `GA ~ accessibility`), with a genome-wide census rate of **17.27%**.
A reviewer noted the census was still internal to the same cohort. This step replicates the
identical diagnosis on a **fully independent dataset**: the 10x Genomics PBMC 10k multiome
(RNA + ATAC, single donor, granulocyte-sorted peripheral blood mononuclear cells).

## Data

- `pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5` (10x Cell Ranger ARC 1.0.0,
  downloaded from the 10x CDN, 162 MB), stored under
  `/mnt/data/scATCA/01_data/external_datasets/10x_pbmc_10k/`
- 11,909 cells × 144,978 features (36,601 Gene Expression + 108,377 Peaks), GRCh38.
- Gene annotation: `gencode.v19.lifted_to_hg38.genes.rds` exported to
  `results/gencode_v19_hg38_gene_regions.tsv` (55,685 genes, 57,619 intervals after
  start−2000/end+2000 then `reduce` per gene name — identical to step0).

## Methods (identical pipeline to the main cohort)

1. **GA construction** (mirrors `step0_build_integrated_metacell_expr.R` lines 60–135):
   gene region = gene body + 2 kb on each side; same-name transcripts merged by `reduce`;
   GA raw counts = sum of counts of all peaks overlapping the window (`A %*% counts`);
   GA and ATAC each normalized independently by `log1p(CPM)` using their **own** library size.
2. **Cell grouping**: no cell annotation ships with the h5, so clusters were assigned from
   RNA marker scores (log1p mean expression): T cell (CD3D/CD3E), B cell (CD79A/MS4A1),
   NK cell (NKG7/GNLY), Monocyte (LYZ/S100A8); everything else → Other. Cluster sizes:
   Monocyte 5,450; T cell 3,648; NK cell 1,630; B cell 905; Other 276. Only clusters with
   > 300 cells were kept (Monocyte, T cell, NK cell, B cell), standing in for the
   condition strata of the main cohort.
3. **Census**: pair universe = all (gene, peak-in-window) pairs = **160,803** (< 200k, so no
   subsampling was needed). For each pair × cluster, OLS `GA ~ accessibility` was fit at
   cell level on log1p(CPM) values (vectorized closed-form; fits with zero variance in
   either variable were excluded as non-testable). Recorded: residual SD (df-corrected,
   ddof = 2), R², slope.
4. **GA vs true RNA** (unique to this dataset): for each of 5,000 randomly sampled expressed
   genes (rng seed 42; 18,968 expressed genes shared between GA windows and the RNA modality),
   Pearson correlation between GA and true RNA across **all 11,909 cells**.

Re-run: `code/export_genes_tsv.R` → `code/pbmc_saturation_census.py` → `code/make_figures.py`.
Full log: `logs/pbmc_saturation_census.log`. Runtime ≈ 70 s.

## Key results

### Near-saturation census (per cluster, testable fits as denominator)

| Cluster  | n cells | testable pairs | near-saturation rate (resid SD < 0.05) | strict (also R² > 0.9) | resid SD median | R² median | bimodal (Hartigan dip) |
|----------|---------|----------------|------------------------------------------|--------------------------|-----------------|-----------|--------------------------|
| Monocyte | 5,450   | 159,747        | **16.65%**                               | 16.65%                   | 1.93            | 0.123     | yes (dip p < 1e-16)      |
| T cell   | 3,648   | 157,326        | **16.65%**                               | 16.65%                   | 1.73            | 0.093     | yes (dip p < 1e-16)      |
| NK cell  | 1,630   | 156,848        | **16.84%**                               | 16.84%                   | 1.76            | 0.111     | yes (dip p < 1e-16)      |
| B cell   | 905     | 153,311        | **16.99%**                               | 16.99%                   | 1.80            | 0.111     | yes (dip p < 1e-16)      |

The near-saturation rate is essentially identical across four blood cell types and matches
the islet main-cohort census (**17.27%**) to within ~1 percentage point.

### Mechanistic decomposition (per unique pair)

- Pairs whose gene window contains exactly **one peak**: 26,470 / 160,065 (16.5% of the
  universe) → **100% near-saturated**. When the window has a single peak, GA is that peak's
  count sum, so after per-modality CPM normalization GA is an (almost) deterministic linear
  function of the peak's accessibility — trivially "saturated".
- Two-peak genes: 0.7% near-saturated; ≥3-peak genes: 0.0%.
- 99.4% of all near-saturated pairs come from single-peak windows. The overall census rate
  (≈16.5%) is therefore the fraction of the pair universe with single-peak windows — the
  same mechanism as in islets.

### Support sensitivity

Restricting to pairs whose peak is detected in ≥1% (≥5%) of cells in a cluster, the
near-saturation rate remains 13.7–15.4% (11.3–13.4%) — the near-saturated subpopulation is
not driven by ultra-sparse peaks (median peak detection among near-saturated pairs ≈ 1.6% of
cells, i.e. tens to hundreds of cells).

### GA vs true RNA (this cohort's unique evidence)

Across all 11,909 cells, for 4,993 sampled expressed genes (five-number summary of Pearson r):
min −0.033, Q1 0.006, **median 0.022**, Q3 0.045, max 0.780. Mean r = 0.039.
- |r| > 0.5: **0.24%** of genes; |r| < 0.3: 98.7% of genes.

At cell level, GA is essentially uncorrelated with true RNA for the overwhelming majority of
genes — an independent, genome-wide, second-tissue, RNA-grounded quantification that
**GA ≠ expression**, while a reproducible near-saturated subpopulation (driven by
single-peak windows) exists in parallel.

## Figures (`figures/`)

- `fig12_pbmc_residSD_distribution.{pdf,png}` — per-cluster residual-SD distribution with
  0.05 threshold line and zoom inset on the near-zero near-saturation spike.
- `fig12_ga_vs_rna_cor.{pdf,png}` — distribution of GA–RNA Pearson r across genes.
  Macaron palette, Times serif, ~7×4.5 in, PDF + 300 dpi PNG.

## Limitations

- **Single donor** — no donor-level replication within this cohort; between-cluster
  agreement (16.6–17.0%) is the internal consistency check available here.
- **Cell-level vs metacell units** — the main cohort fit metacells; this cohort fits single
  cells, so overall R² is much lower (median ≈ 0.1) and residual SD is not on the same
  absolute scale. The diagnostic statistic (resid SD < 0.05 with testable fits as
  denominator) is, however, a property of the GA construction (per-modality CPM + window
  aggregation), not of the unit size: single-peak windows are deterministically saturated at
  any aggregation level, which the decomposition above makes explicit.
- **PBMC ≠ islet** — this is a *mechanism* validation (GA construction artefact under
  peak–gene coupling), not a biological generalization of islet-specific coupling rates.
- Marker-based coarse clustering is a deliberate stand-in for annotation; "Other" (276 cells)
  was excluded by the >300-cell rule.
- gencode v19 (lifted to hg38) is used to match the main cohort exactly; PBMC data were
  aligned to GRCh38 by 10x.

## Verdict

The near-saturation mechanism replicates in an independent tissue, technology context, and
genome build: near-saturation rate 16.6–17.0% across four PBMC cell types vs 17.27% in
islets; residual-SD distribution significantly bimodal everywhere; the effect is fully
explained by single-peak GA windows (100% saturated). Simultaneously, GA correlates with
true RNA weakly at best for 98.7% of genes (median r = 0.022). **Validation successful.**
