# L3 external validation — frozen v2 risk model on an independent human-islet snATAC cohort (GSE194401)

Date: 2026-10-19. Directory: `02_scripts/v2_risk_model_search/L3_external/` (`code/ results/ figures/ logs/`).

## Question

Does the frozen near-saturation risk model (`results/final_model_v2.joblib`:
RF 300 trees, `min_samples_leaf=5`, seed 42, C_extended 18 features; trained on
the GSE266405+GSE169453 islet census, 127,205 rows) transfer to a **fully
independent human-islet snATAC dataset** — new donors, new study, new
laboratory, different library protocol — when features and labels are rebuilt
with the exact training-pipeline conventions?

## Dataset selection

Chosen cohort: **GSE194401 (Weng et al. 2023)**, human islet snATAC-seq
(plate-based combinatorial indexing, single-nucleus).

| criterion | status |
|---|---|
| not GSE266405 / GSE169453 (training cohorts) | yes — independent study, zero donor/study/lab overlap |
| T2D or prediabetes contrast (preferred) | **yes — 7 healthy (HT1–HT7) + 4 T2D (T2D1–T2D4) donors**, 46 libraries ("plates") |
| 10x or processable format | yes — raw FASTQ + author read-name→cell-barcode maps (single-end R1, 45 bp) |
| ≥ 5 donors | yes — 11 donors (46 plates) |
| download size | 0 new bytes — raw data (17 GB R1 FASTQ + 16 GB barcode maps) already staged on disk by an earlier step |

Why no fresh GEO/SRA download: the pre-specified fallback cohort GSE194401
turned out to satisfy **every** selection criterion including the
T2D-vs-healthy contrast, with raw data already on disk. A new download (~5–40
GB plus reprocessing) would have added no methodological value over this
strictly independent, disease-contrasted cohort, so the fallback was elevated
to the primary choice (the README of the parent task explicitly allows this;
the reason is recorded here as required).

Donor composition (plates per donor): HT1: 6, HT2: 2, HT3: 2, HT4: 7, HT5: 4,
HT6: 3, HT7: 4 (28 HT plates); T2D1: 2, T2D2: 6, T2D3: 5, T2D4: 5 (18 T2D
plates).

## Data & grain

- **Primary grain: donor-level** — donor pseudobulks summed over plates
  (matches the training census exactly). Conditions: **HT (7 donors)** and
  **T2D (4 donors)**.
- **Sensitivity grain: plate-level** (28 HT + 18 T2D libraries). Plates are
  technical replicates nested in donors; at this grain the
  `resid_sd < 0.05` label almost never fires (98/240,726 positives — technical
  scatter dominates), so plate-grain AUCs are reported but not interpretable
  as validation; donor grain is primary.

## Label definition (identical to training)

Per peak–gene pair × condition: vectorized OLS `GA_donor ~ accessibility_donor`
across the condition's donors on `log2((count+0.5)/((lib+1)/1e6))` values;
**label = residual SD < 0.05** (df-corrected, `sqrt(SSE/(n−2))`; NA when
condition accessibility variance < 1e-12, excluded from evaluation). GA =
windowed peak-count sum (gene body ±2 kb, gencode v19→hg38, step0-identical
regions), GA and accessibility normalized by their **own** library sizes.

## Processing pipeline (code/)

1. **Alignment & counting** (`count_plate.py`, driver `run_all.sh`): per plate,
   align R1 to hg38 (`bowtie2-align-s` 2.5.4, `-k 1 --no-unal --seed 42`,
   MAPQ ≥ 10), join read names to cell barcodes via the author
   `SRR_readName_BC_map` files, whitelist barcodes with ≥ 100 reads in the
   plate (data-driven substitute for the authors' cell QC — their MOESM8 QC
   spreadsheet uses a different library nomenclature that does not map onto
   the 46 GEO plates), shift to Tn5 cut sites (+4/−5 on the 5′ mapping
   position), and count cut sites per **training consensus peak** (406,890
   peaks) so that all peak-geometry features match training exactly.
   Throughput: 46/46 plates, 770 M QC cell reads, 365 M cut sites in peaks
   (37–62% of QC reads per plate), reverse-strand fraction exactly 0.50.
   Validation: counts reproduce an earlier independent test counter on shared
   peaks (e.g. HT1.1 RCN1 peak: 31 = 31; CPEB3 72 vs 78; KIRREL3 10 vs 9).
2. **Census + features** (`build_census.py`): mirrors
   `v2_ga_rescue_census/01–02` and `common.py` — donor/plate raw matrices,
   GA and accessibility logCPM (prior 0.5), CAI (`mean |r|` among ≤50 window
   peaks, per-gene seed-42 subsample, on `log1p(CPM×1e4)` across all 11
   donors, mirroring the 41-donor training convention), 7 base features per
   census convention, then `build_features` → the frozen 18-column
   `feature_spec`. Window geometry (`n_window_peaks`, capped window lists,
   `gene_len`) recomputed and **verified identical** to the training
   implementation (0/30,911 count mismatches; 0/300 capped-list mismatches).
3. **Scoring**: `joblib.load(final_model_v2.joblib) → predict_proba` under the
   training environment (`venv_scarlink`, sklearn 1.2.1). **No retraining.**
   Islet training reference features cached by `cache_islet_ref.py`
   (127,205 × 18, 47,205 positives — exactly matching the joblib metadata).

## Results

### Headline (donor grain, raw feature scale)

| subset | n | positives | prevalence | **AUC (DeLong 95% CI)** | Brier | cal. intercept | cal. slope |
|---|---|---|---|---|---|---|---|
| ALL (HT+T2D) | 240,726 | 7,924 | 3.3% | **0.805 (0.800–0.810)** | 0.086 | −2.76 | 0.50 |
| HT (7 donors) | 120,363 | 333 | 0.3% | **0.890 (0.875–0.906)** | 0.070 | −5.24 | 0.59 |
| T2D (4 donors) | 120,363 | 7,591 | 6.3% | **0.776 (0.770–0.782)** | 0.101 | −2.16 | 0.50 |

Quantile-mapping each feature column into the islet training distribution
(the PBMC sensitivity recipe) **lowers** AUC (ALL 0.713; HT 0.766; T2D 0.697):
unlike PBMC, this cohort is already on the training measurement scale (same
peak set, same logCPM conventions), so mapping only distorts informative
extremes — raw-scale scores are the appropriate evaluation.

### Comparison across validation levels

| validation level | AUC |
|---|---|
| islet training, genome-wide LOCO (internal, held-out conditions) | 0.925 |
| **GSE194401 islet, donor grain (this step, independent cohort + protocol)** | **0.805 (0.800–0.810)** |
| 10x PBMC 10k multiome (cross-tissue) | 0.747 |

The frozen model ranks near-saturation risk in an independent islet cohort
**above** its cross-tissue PBMC transfer and below the within-cohort LOCO
estimate — the expected ordering for genuine but imperfect cross-study
transfer.

### Why the prevalence is lower here (3.3%) than in training (9.8%)

The dominant near-saturation mechanism — single-peak GA windows — is intact
but attenuated: per-donor `log2(lib_pk/lib_ga)` (GA vs accessibility library
offset, which for single-peak windows is a donor-varying additive term in the
OLS) has **SD 0.088 across the 11 donors**, so single-peak-window fits scatter
around the 0.05 threshold (median resid_sd 0.086–0.099 here vs 0.033 in
training; single-peak saturated rate 1.3%/14.1% [HT/T2D] vs 65.9% in
training). Contributing factors: R1-only quantification (no fragment mate),
fewer donors per condition (7/4 vs 10–16; T2D labels gain from the smaller
df = 2), and the smaller-df `resid_sd` estimator. Calibration intercepts ≪ 0
reflect exactly this prevalence shrinkage; the slope ≈ 0.5 shows scores
retain monotonic information but are over-confident in absolute terms.

### Mechanism-resolved AUC (donor grain)

| subset | n | prevalence | AUC (95% CI) |
|---|---|---|---|
| single-peak windows | 6,524 | 7.7% | 0.547 (0.521–0.573) — chance |
| multi-peak windows | 234,088 | 3.2% | 0.809 (0.804–0.814) |
| HT × multi-peak | 117,044 | 0.25% | 0.896 (0.879–0.913) |
| T2D × multi-peak | 117,044 | 6.1% | 0.778 (0.772–0.783) |

Within single-peak windows (all mechanically identical to the model: focal
share = 1) the residual label noise is random w.r.t. model features → chance
ranking. The discriminative signal lives in multi-peak windows, where the
model reaches 0.81–0.90.

### Feature drift (donor grain; full islet census reference, same pair universe)

| feature | islet median (p05–p95) | GSE194401 median (p05–p95) |
|---|---|---|
| acc_sparsity | 0.50 (0–1) | **0** (0–0.27) — deeper libs, fewer zero donors |
| ga_sd | 0.58 (0.13–4.01) | 0.27–0.36 (0.08–1.03) — fewer donors/condition |
| focal_share_raw | 0.021 (0–0.85) | 0.049 (0.004–0.98) |
| CAI | 0.383 (0.21–0.60) | 0.272 (0.15–0.39) — 11-donor, R1-only correlations |
| n_window_peaks | 21 (2–132) | 21 (2–132) — **identical by construction** |
| gene_len | 98,454 (9,011–689,990) | identical — **by construction** |
| acc_tot | 1,158 (14–16,383) | 1,708–2,059 (70–7,086) — deeper quantification |

## Figures

- `figures/fig_L3_risk_distributions.{pdf,png}` — frozen-model score
  distributions: training reference vs PBMC vs GSE194401 HT/T2D (A); by
  condition × label (B; saturated pairs shift to high scores, median 0.63 HT /
  0.42 T2D vs 0.06–0.10 for non-saturated).
- `figures/fig_L3_feature_drift.{pdf,png}` — 7 base features against the
  islet training p05–p95 band.

Macron palette (#AF7AA1 / #E7A5C9 / #76B7B2 / #EDC948 / #F28E2B), Times serif,
PDF + 300 dpi PNG.

## Outputs (results/)

- `counts/<plate>.npz|.json` — per-plate sparse consensus-peak counts + QC stats
- `gse194401_donor_peak_counts.npz`, `gse194401_plate_peak_counts.npz`
- `gse194401_donor_census_scored.csv`, `gse194401_plate_census_scored.csv` —
  full feature frames (7 base + label + prediction)
- `gse194401_external.csv` — AUC (DeLong CI) + calibration per grain/eval/subset
- `gse194401_feature_drift.csv`, `gse194401_mechanism_checks.json`,
  `gse194401_summary.json`, `gse194401_donor_qc_summary.csv`
- `islet_ref_features_C.npy`, `islet_ref_subsample.csv`,
  `islet_full_features.csv/.npy` — cached islet reference (audit trail)

## Limitations

- T2D condition: 4 donors → `resid_sd` df = 2; T2D prevalence (6.3%) is
  inflated relative to HT (0.3%) by the smaller df, not necessarily by
  biology. HT (0.890) is the cleaner read.
- R1-only quantification (the R2 download was never staged); single-end cut
  sites add counting noise versus the training 10x fragment pseudobulks.
- ≥100-read barcode whitelist is a pragmatic substitute for the authors' QC
  (non-mappable nomenclature).
- Quantified **on the training consensus peak set**: the test is donor/protocol
  generalization at fixed peak geometry; cross-study peak-calling differences
  appear as coverage (37–62% of QC reads in peaks) and feature drift.
- Plate-grain sensitivity labels are degenerate (98 positives) — reported,
  not interpretable.

## Verdict

**L3 validation positive.** The frozen RF risk model transfers to a fully
independent, disease-contrasted human-islet snATAC cohort with
**AUC 0.805 (0.800–0.810)** at donor grain (HT 0.890, T2D 0.776; multi-peak
windows 0.81–0.90) — between its within-cohort LOCO performance (0.925) and
its cross-tissue PBMC transfer (0.747), with the expected calibration
penalties from protocol-driven library-offset noise and fewer donors per
condition. No retraining; model, features, and labels exactly per training
conventions.
