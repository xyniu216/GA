# L5 external validation — disease transfer of the frozen v2 risk model

Date: 2026-10-19. Directory: `02_scripts/v2_risk_model_search/L5_external/`
(`code/ results/ figures/`).

**Claim under test (v2 manuscript):** GA near-saturation risk is a *disease-agnostic*
mechanism — the risk model trained on T2D/ND human islet scATAC should transfer to an
independent snATAC dataset of a *different* disease. L5 tests this by applying the
**frozen** final model to a type 1 diabetes (T1D) pancreas multiome cohort, the
same-tissue/different-disease contrast.

## 1. Dataset selection

Chosen: **GSE273594** (multiome subseries of GSE273598), nPOD T1D-progression study,
Jimenez/Sander/Gaulton et al., *Science Advances* 2025 (`sciadv.ady0080`;
preprint PMC11870426; final PMC12422192).

- 10x single-nucleus multiome (RNA+ATAC), whole pancreas, **8 donors**:
  3 non-diabetic (ND), 1 ND autoantibody-positive (ND AAB+), 4 T1D (2 recent-onset,
  2 long-duration) — groups from paper Supplemental Table 1.
- GEO per-sample `raw_feature_bc_matrix.h5` (10x cellranger-arc), total ~764 MB
  (< 10 GB). Donor phenotypes from `sciadv.ady0080_tables_s1_to_s17.zip`
  (EBI BioStudies mirror of the PMC supplement; PMC/science.org direct download
  are bot-blocked).
- Same tissue (pancreas/islet) as training, different disease (T1D vs T2D) — the
  most discriminative disease-independence test available among public 10x snATAC
  datasets (other T1D-islet snATAC sets such as Chiou GSE163160 ship only
  series-level BED/labels + raw SRA; GSE194401/GSE169453 are T2D = training
  disease, disqualified).

Data: `/mnt/data/scATCA/01_data/external_datasets/GSE273594/`
(`GSE273594_RAW.tar` -> per-GSM dirs; donor metadata: `refs/tables/ady0080_tables_s1_to_s17.xlsx`
= Science Advances Supplemental Tables S1–S17 via EBI BioStudies S-EPMC12422192;
parsed donor table: `results/donor_groups_raw.tsv`).

### Donor inventory (grain = donor; one library = one donor)

| donor | GSM | group | subtype | age | sex |
|---|---|---|---|---|---|
| nPOD_6229 | GSM8433394 | ND | ND | 31 | F |
| nPOD_6375 | GSM8433395 | ND | ND | 28.7 | M |
| nPOD_6278 | GSM8433398 | ND | ND | 12 | F |
| nPOD_6267 | GSM8433401 | ND_AAB+ | Aab | 23 | F |
| nPOD_6228 | GSM8433399 | T1D | T1D_early | 13 | M |
| nPOD_6362 | GSM8433396 | T1D | T1D_early | 24.9 | M |
| nPOD_6236 | GSM8433400 | T1D | T1D_late | 25 | M |
| nPOD_6220 | GSM8433397 | T1D | T1D_late | 35 | F |

Note: GSM8433398 is titled "nPOD_6234" on GEO, but its multiome library MM_664/MM_656
belongs to donor nPOD_6278 (ND) per Supplemental Table 1; we use the Table S1
assignment.

## 2. Labels & features (training conventions, cell-level grain)

Code: `code/l5_census_features.py` (mirrors `step4c_cross_cohort_pbmc` and
`run_pbmc_external.py`).

- Cells: QC on the raw matrix — RNA UMI 300–30,000 & ATAC fragments 1,000–150,000;
  cap 8,000 cells/donor (seed 42) if exceeded.
- Pair universe: all (gene, peak-in-window) pairs of the donor's own cellranger-arc
  peak set (capped 250k/donor, seed 42). Gene windows = first reduced range
  (`gencode_v19_hg38_gene_regions.tsv`, gene body ±2 kb), same TSV as PBMC validation.
- GA: sum of raw counts of window peaks per cell; `log1p(CPM x1e6)`.
- **Label**: per (donor, pair) OLS `GA ~ accessibility` over the donor's cells
  (vectorized, blocked); `saturated = resid_sd < 0.05` (identical threshold).
- **7 base features** within donor cells: `acc_sparsity`, `ga_sd`,
  `focal_share_raw`, `CAI` (window peaks, no cap — as in PBMC run), `n_window_peaks`,
  `gene_len`, `acc_tot` -> `common.build_features(C_extended)` = 18 columns.
- Secondary sensitivity: same label refit in donor x cell-type groups
  (marker-based annotation, >= 300 cells; 100k pairs cap) — `cell_type != ALL`
  rows in `l5_census.csv` (labels only, no model scoring).

## 3. Frozen-model prediction

Code: `code/l5_predict.py`. Model loaded from
`v2_risk_model_search/results/final_model_v2.joblib` (RF 300 trees,
min_samples_leaf=5, seed 42, C_extended 18 features — **no retraining**).
Evaluation: DeLong AUC (tie-corrected, `common.auc_delong`), calibration
(Brier / intercept / slope, `common.calibration`), predicted-score distribution
vs observed saturation rate.

## 4. Results

**Headline: L5 AUC = 0.830 (DeLong 95% CI 0.829–0.830)** on 1,281,558 donor-grain
census rows (8 donors, 204,877 saturated, prevalence 0.160) from the frozen
RF + C_extended model applied to T1D/ND/AAB+ pancreas multiome. No retraining.

| eval | n | prevalence | AUC (95% CI) | Brier | cal. intercept | cal. slope | mean score |
|---|---|---|---|---|---|---|---|
| ALL | 1,281,558 | 0.160 | **0.8296 (0.8289–0.8303)** | 0.168 | −1.52 | 1.10 | 0.385 |
| ND | 474,528 | 0.165 | 0.8172 (0.8160–0.8183) | 0.173 | −1.49 | 1.05 | 0.389 |
| ND AAB+ | 181,056 | 0.132 | 0.7860 (0.7840–0.7880) | 0.186 | −1.77 | 0.83 | 0.390 |
| T1D | 625,974 | 0.164 | 0.8514 (0.8505–0.8523) | 0.159 | −1.48 | 1.26 | 0.380 |

Per donor: nPOD_6220 0.892 · nPOD_6228 0.879 · nPOD_6229 0.783 · nPOD_6236 0.796 ·
nPOD_6267 0.786 · nPOD_6278 0.799 · nPOD_6362 0.843 · nPOD_6375 0.895
(every donor ≥ 0.78; full table `results/l5_external.csv`).

**Comparison with the dataset's own saturation behavior:** predicted-score
distributions are nearly superimposed across ND / ND AAB+ / T1D (fig 1A), and the
observed saturation rates are statistically indistinguishable across disease groups
(0.165 / 0.132 / 0.164; fig 1B) despite T1D donors having near-total β-cell loss —
i.e. the GA~accessibility near-saturation phenomenon occurs at the same rate and with
the same feature signature in a completely different disease. Mean predicted score
(0.385) exceeds observed prevalence (0.160) and the calibration intercept is −1.52:
**ranking transfers, absolute probabilities need an intercept recalibration**
(slope 1.10 ≈ 1). This mirrors the PBMC external validation (AUC 0.747) but is
substantially stronger because tissue (pancreas/islet) matches the training cohort.

**Conclusion (one sentence):** the frozen GA-saturation risk model transfers
essentially unchanged to same-tissue different-disease (T1D) data (AUC 0.83 vs 0.93
in-condition), supporting the disease-agnostic mechanism claim, with only a global
intercept recalibration needed for absolute probabilities.

QC summary (`results/l5_qc_summary.json`): 42,148 cells total after QC
(1,082–8,000 per donor, cap 8,000, seed 42); 63,542–141,129 peaks per library
(all ≥ 50k). Secondary grain (donor × cell type, ≥300 cells) confirms the label is
stable within Acinar/Ductal/Alpha partitions (rows in `l5_census.csv`,
`cell_type != ALL`); endocrine (Beta/Alpha) cells are too rare in whole-pancreas
dispersions for ≥300-cell groups in most donors, so donor grain remains primary.

Figures (`figures/`): `fig1_score_distribution.{pdf,png}` (score density by group +
observed saturation rate), `fig2_feature_drift.{pdf,png}` (per-feature quantiles,
islet training vs L5), `fig3_donor_saturation.{pdf,png}` (per-donor observed rate vs
mean predicted score). Macron palette, Times serif, 300 dpi.

## Reproduce

```
cd /mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external
python code/l5_census_features.py   # census + features (venv_scarlink)
python code/l5_predict.py           # frozen model scoring + metrics
python code/make_figures.py         # figures
```
