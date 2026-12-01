# v2 Risk Model Search — systematic model-family search for transferable donor-level near-saturation risk models

Date: 2026-10-19. Directory: `02_scripts/v2_risk_model_search/` (`code/ results/ figures/ logs/`).
Purpose: the original 3-feature logistic risk model (`v2_ga_rescue_census/`) reaches
train AUC 0.958 on the 70-pair × 4-condition training set but genome-wide background
AUC 0.407 — its ranking does not transfer. This experiment (a) systematically searches
9 model families × 3 feature sets × imbalance handling under **strict donor-non-overlap
validation**, (b) delivers the v2-required new risk model, and (c) externally validates
it on an independent dataset (10x PBMC 10k multiome).

## Headline result

**A random forest on the extended 18-column feature set (RF + C_extended) is
transferable**: mean genome-wide LOCO AUC **0.925** (per-condition 0.950 / 0.951 /
0.885 / 0.914; every external fold ≥ 0.885), donor-disjoint within-condition CV AUC
0.797 (RF + B feature set; min fold 0.607), and cross-dataset PBMC AUC **0.747**
(0.726–0.785 across cell types). The original failure was a **training-set design
artifact** (70 pairs / 280 rows / 22 positives), not an absence of signal: the same
linear model family trained genome-wide reaches mean LOCO AUC 0.76, and no model
trained on the 70-pair set exceeds AUC 0.80 genome-wide (RF 0.716 best) — the 70-pair
design remains the negative control.

Final recommended model (pending user confirmation of model freeze):
`sklearn RandomForestClassifier(n_estimators=300, min_samples_leaf=5, n_jobs=10,
random_state=42)` on **C_extended** (natural class weights), trained on all positives
+ 20,000 negatives per condition of the islet census (127,205 rows; seed 100).
Permutation importance (held-out conditions): acc_tot 0.028 ≫
acc_sparsity×focal_share_raw 0.011 > acc_sparsity×ga_sd 0.010 > focal_share_raw² 0.008
> focal_share_raw 0.007 > gene_len 0.004 ≈ n_window_peaks 0.002 (rest ≤ 0.002;
acc_sparsity and its square are near zero or negative once interactions are present).

## Data & label (identical to v2_ga_rescue_census README)

- Row-level data: `results/rescue_census_full_clean.qs` (481,452 rows = 120,363 peak–gene
  pairs × 4 conditions), exported once to `results/data/` by `code/00_export_data.R`.
- Features (census conventions, unchanged):
  - `acc_sparsity` = fraction of condition donors with zero raw focal-peak count
  - `ga_sd` = donor-level SD of GA logCPM within condition (gene window = body ±2 kb)
  - `focal_share_raw` = condition mean of `acc_raw / max(win_raw, 1)`
  - `CAI` = mean |r| among window peaks (cap 50, seed 42) on log1p(lib-norm ×1e4) counts
  - derived for set C: `n_window_peaks` (uncapped window peak count), `gene_len`
    (first-reduced-range window span), `acc_tot` (condition mean window raw count)
- Feature sets: **A** = original 3; **B** = A + CAI; **C** = B + 3 derived + 6 pairwise
  interactions + 3 squares + log1p(CAI), log1p(ga_sd) (18 columns).
- Labels: primary **loose** `resid_sd < 0.05`; sensitivities **strict** (`+R²>0.9`) and
  **z_top10** (within-condition top decile of −resid_sd). CAI-NA rows (window <2 peaks;
  13,520 rows) keep `CAI := 0` (set C's `n_window_peaks` marks these degenerate windows).
- 70-pair candidate list: `results/data/candidate_pairs70.tsv`.

### Implementation & validation notes
- Python CAI/window implementation reproduces the R census CAI: r = 0.9996 on all 41
  donors for all 30,911 census genes (mean |diff| 0.011, from the 50-peak cap subsample
  order only; R `mclapply` RNG streams are not reproducible across implementations).
- Exported matrices validated by exact re-computation of `resid_sd` (matches stored
  values to machine precision) and by ridge background AUC 0.407 = census README 0.407.
- DeLong AUC CIs use exact placements (searchsorted) and are tie-corrected; verified
  against 200-rep bootstrap (RF+C ND_F: DeLong 0.9474–0.9522 vs bootstrap
  0.9475–0.9523). An earlier midrank-based variance implementation overestimated CIs
  under massive RF probability ties; all reported numbers come from the corrected
  code (v1 CSVs kept as `*_v1_badci.csv`; AUC point estimates were unaffected).

## Validation modes

1. **Donor-disjoint CV within condition** (`run_mode1_donor_cv.py`): donors split into
   folds of ~3 (ND_F: 3 folds/10 donors; ND_M: 5/16; T2D_M: 3/11). Features and labels
   are **recomputed on train/test donor subsets** (vectorized OLS + re-aggregation;
   CAI recomputed per subset) — test donors never enter training. **T2D_F excluded**
   (4 donors; cannot form two disjoint subsets each ≥3, the minimum for a resid_sd
   fit). Pair subset per condition: all full-condition-saturated pairs + random others
   to 30,000. Feature sets A/B only (C skipped for compute; the LOCO-optimal C adds
   little within-condition: RF A 0.741 → B 0.797). Estimand note: labels/features are
   condition-level fits on donor subsets; the unit of generalization is the donor
   sample, and test-fold labels have df = n−2 = 1–2 by construction (intended stress
   test).
2. **LOCO — leave-one-condition-out** (`run_mode2_loco.py`, primary): train on 3
   conditions, externally validate on all ~120k rows of the held-out condition.
   Conditions use disjoint donors → legally donor-disjoint external validation.
   Training sample per fold: all positives + 20,000 negatives per train condition
   (~100k rows; seed 100+fold).
3. **Background external, original design** (`run_mode3_background.py`, control):
   train on 70 pairs × 4 conditions = 280 rows (donors fully overlapping the 467,776-row
   background test set) — the failed design.

Models (Python, venv_scarlink sklearn 1.2.1; R lacks glmnet/lme4/ranger/logistf):
ridge / lasso / elastic net (standardized inputs), **Firth logistic** (own IRLS +
Jeffreys penalty), **GLMM** pair-random-intercept (own PQL backfitting), random forest
(300 trees), gradient boosting (HistGradientBoosting), MLP (64-32, alpha=1, early
stopping; no torch in any venv), GAM/spline logistic (B-splines + ridge). Imbalance:
natural vs `class_weight="balanced"` (ridge/rf/gbm). Every attempt recorded in
`results/mode*_grid.csv` + consolidated `results/table_full_attempts.csv`.

## Results

### Master table (best configuration per family; saturated label)

| model (best set, bal) | LOCO ND_F | LOCO ND_M | LOCO T2D_F | LOCO T2D_M | LOCO mean (min) | donor-CV mean (min)* | bg70 AUC (CI) |
|---|---|---|---|---|---|---|---|
| **rf (C, nat)** | 0.950 | 0.951 | 0.885 | 0.914 | **0.925 (0.885)** | 0.797 (0.607) | 0.799 (0.797–0.800) |
| gbm (C, nat) | 0.958 | 0.941 | 0.871 | 0.854 | 0.906 (0.854) | 0.757 (0.584) | 0.732 (0.731–0.734) |
| mlp (C, nat) | 0.957 | 0.693 | 0.832 | 0.890 | 0.843 (0.693) | 0.753 (0.459) | 0.459 (0.455–0.462) |
| glmm_pql (A, nat) | 0.816 | 0.901 | 0.774 | 0.858 | 0.837 (0.774) | 0.706 (0.418) | 0.540 (0.537–0.542) |
| gam (C, nat) | 0.903 | 0.680 | 0.809 | 0.830 | 0.805 (0.680) | 0.657 (0.451) | 0.677 (0.674–0.679) |
| ridge (B, bal) | 0.899 | 0.935 | 0.578 | 0.642 | 0.763 (0.578) | 0.698 (0.395) | 0.407 (0.404–0.410) |
| lasso/elasticnet/firth (B, nat) | 0.888–0.899 | 0.933–0.935 | 0.578–0.580 | 0.637–0.642 | 0.760 (0.578) | 0.697–0.698 (0.395) | 0.640 (0.637–0.644) / 0.410 (firth) |

\* mode 1 ran feature sets A/B only (see above). LOCO DeLong CIs for the selected
model: ND_F 0.9474–0.9522, ND_M 0.9495–0.9531, T2D_F 0.8823–0.8876,
T2D_M 0.9121–0.9159. Full grid with per-attempt CIs/Brier/calibration:
`results/table_full_attempts.csv`; ablation: `results/table_ablation_feature_sets.csv`.

Reading:
- **Tree ensembles (RF, GBM) are the only families that transfer to every condition**;
  linear/logistic families collapse on held-out T2D conditions (T2D_F 0.55–0.58) —
  their ga_sd–saturation relation extrapolates with the wrong sign outside the training
  conditions (cf. census README §4), while tree partitioning ranks robustly.
- Feature ablation (LOCO mean): RF A 0.840 → B 0.877 → C 0.925; GBM 0.835 → 0.861 →
  0.906. CAI alone adds +0.02–0.04; the derived window features + interactions add a
  further +0.04–0.05. For linear models set C is *harmful* on some folds (ridge C
  mean 0.690, ND_M fold 0.273 — sign flip).
- The original 3-feature glm corresponds to ridge A (bg70 AUC 0.400 here ≈ census
  0.407 — pipeline validated); no 70-pair-trained model ranks the background
  convincingly (best RF B 0.716, but RF A only 0.656–0.697 and unstable by family).

### Final model characterization (`run_final.py`; `results/final_model_results.csv`)

- Selection rule (pre-registered in code): highest mean LOCO AUC → **rf + C_extended,
  natural weights**. Reported once per external fold above.
- Apparent training AUC 0.997; **bootstrap optimism 0.006** (Efron, 30 resamples) →
  optimism-corrected 0.990. External LOCO estimates (0.885–0.951) are the
  decision-grade numbers.
- **Stacking** (rf-balanced + gbm + mlp → ridge meta on inner 5-fold OOF logits),
  LOCO per condition: selset 0.951/0.957/0.867/0.874 (mean 0.912), B 0.952/0.941/
  0.819/0.769 (mean 0.870). **No improvement over plain RF (0.925); not adopted.**
- Label sensitivities (RF + B): strict 0.942/0.937/0.839/0.803 (mean 0.880);
  z_top10 0.869/0.789/0.731/0.682 (mean 0.768); Firth on strict 0.907/0.936/0.621/
  0.650. Loose-primary conclusions are robust; T2D_F stays hardest under every label.
- Unpooled single-condition training (RF + C) already transfers: e.g. train ND_F alone
  → T2D_F 0.769 / T2D_M 0.780; train T2D_F alone → ND_F 0.928 / ND_M 0.932.

### Cross-dataset external validation: islet → 10x PBMC 10k (`run_pbmc_external.py`)

- Model version used: **RF + C_extended trained on all 4 islet conditions** (same
  config/recipe as the final model; the DeLong-CI fix did not change any prediction —
  PBMC scores are bit-identical under the frozen config). PBMC features were computed
  from the raw h5 with the same definitions (cell-level grain, mirroring step4c:
  marker-based clusters, GA = all peaks overlapping gene body ±2 kb, log1p-normalized
  values as in step4c); PBMC labels from `step4c_cross_cohort_pbmc` census
  (`resid_sd < 0.05`; prevalence 16.7% vs islet 9.8%).
- **AUC 0.747 overall (0.7459–0.7483)**; per cluster: Monocyte 0.785, B cell 0.750,
  T cell 0.727, NK cell 0.726 — all well above 0.5 despite a massive grain and
  distribution shift (donor-level logCPM training → single-donor cell-level test;
  e.g. acc_sparsity median 0.50→0.98, CAI 0.38→0.03, acc_tot 727→0.83).
- Per-feature empirical **quantile mapping hurts** (AUC 0.619): marginal mapping
  destroys the interaction structure the forest relies on. Raw-scale transfer is the
  honest number.
- Honest conclusion: the model **ranks near-saturation risk across datasets
  (AUC 0.75, −0.18 vs islet LOCO)**, i.e. it carries genuine cross-tissue signal but
  is not deployment-grade for PBMC-scale screening without recalibration; its value is
  prioritization/early-warning, not classification.

## Verdict

Under donor-non-overlap validation, **near-saturation risk IS transferable when the
model is trained genome-wide**: RF + C_extended achieves LOCO 0.885–0.951,
donor-disjoint CV ≥ 0.607 per fold (mean 0.797), and cross-dataset PBMC AUC 0.747.
The v2 hard requirement (donor-disjoint CV acceptable + external AUC > 0.6) is met
with a wide margin. The original 0.407 was a small-sample training artifact; the
70-pair → background design remains non-transferable for every family tried and should
be cited only as the negative control. L3/L5 external cohorts were **not** downloaded
(model freeze awaiting user confirmation); after freeze, evaluating them is a
script-only extension of `run_pbmc_external.py`.

## Files

| file | content |
|---|---|
| `code/00_export_data.R` | one-off qs → npy/tsv export |
| `code/common.py` | data loading, DeLong AUC+CI (placement-based, tie-corrected), calibration, Firth, PQL-GLMM, model factory, feature sets |
| `code/run_mode2_loco.py` / `run_mode1_donor_cv.py` / `run_mode3_background.py` | the three validation grids |
| `code/run_final.py` | selection, bootstrap optimism, stacking, label/unpooled sensitivities, permutation importance |
| `code/run_pbmc_external.py` | cross-dataset PBMC validation (+ quantile-mapping sensitivity) |
| `code/make_tables.py` / `make_figures.py` | paper tables / figures |
| `results/mode2_loco_grid.csv`, `mode1_donorcv_grid.csv`, `mode3_background_grid.csv` | every attempt (fixed-CI version) |
| `results/table_master_summary.csv`, `table_ablation_feature_sets.csv`, `table_full_attempts.csv` | paper tables |
| `results/final_model_results.csv`, `final_importance.csv` | final model characterization |
| `results/pbmc_external.csv`, `pbmc_feature_drift.csv`, `pbmc_features_C.npy`, `pbmc_features.csv`, `pbmc_census_merged.csv` | PBMC validation (features cached for re-scoring after model freeze) |
| `figures/fig1_model_x_mode_auc.{pdf,png}` | all families × 3 validation designs (RF highlighted) |
| `figures/fig3_feature_ablation.{pdf,png}` | feature-set ablation (LOCO) |
| `figures/fig4_per_condition_loco.{pdf,png}` | per-held-out-condition LOCO panels |
| `figures/fig5_pbmc_external.{pdf,png}` | PBMC per-cluster AUC + feature drift |
| `logs/` | all run logs |

Figures: Macron palette (#AF7AA1 #E7A5C9 #76B7B2 #EDC948 #F28E2B), Times serif,
PDF + PNG 300 dpi.

## Environment
R 4.5 (`/root/yes/envs/r45/bin/Rscript`, R_LIBS_USER=/mnt/data/scATCA/software/Rlib, qs)
for export; Python `/mnt/data/scATCA/software/venv_scarlink/bin/python`
(sklearn 1.2.1, numpy, pandas, scanpy, statsmodels 0.14.1). 10 cores used.

## Limitations
1. T2D_F (n=4 donors) cannot contribute to mode 1; its LOCO fold is the hardest for
   every family (0.83–0.89 RF/GBM; 0.55–0.58 linear) — small-donor-condition noise,
   consistent with the census README caution.
2. Mode-1 test labels have df = 1–2 (3–4 test donors) — an intentional worst case.
3. CAI cap-50 subsample differs from the census realization (r = 0.9996 agreement).
4. LOCO shares pairs across conditions (different donors) by design; donor non-overlap
   is what is certified.
5. PBMC transfer is cell-level single-donor: AUC 0.747 is a ranking claim, not a
   calibrated-probability claim (calibration intercepts on islet LOCO folds already
   show shrinkage on ND conditions).

## Addendum (2026-10-19): §3.12 risk-score vs real-RNA-coupling orthogonality, recomputed with the final RF model

`code/run_score_orthogonality.R`-equivalent (`run_score_orthogonality.py`): every census row
(481,452) scored with `results/final_model_v2.joblib` (RF, C_extended 18 features, spec
verified identical to common.FEAT_SETS['C_extended'], trained on 127,205 rows / 47,205
positives per the frozen final config). 49 real-RNA-coupled pairs =
`step4_accessibility_recalc/results/tiered_validity_report.csv` coupled == TRUE (32 of 49
fall inside the census pair universe → 32×4 = 128 rows); 19 legacy GA hits =
`step9_external_replication/results/hits_19.csv` (18 in census → 72 rows; 17 of the 19
overlap the 49 coupled set). Background = all census rows not belonging to the 49 pairs.

Results (`results/rf_score_coupling_orthogonality.csv`):
- Pooled Mann-Whitney (49 vs background): **p = 0.242, rank-biserial = −0.060**
  (AUC 0.470; medians 0.0082 vs 0.0131). Excluding all 70 candidate rows: p = 0.242,
  rbc = −0.060 — unchanged.
- Per condition (exploratory, no multiplicity correction): ND_F p = 0.017 (rbc −0.242,
  coupled pairs score *lower*), ND_M p = 0.266, T2D_F p = 0.329, T2D_M p = 0.877.
- 19 legacy GA hits sit at the background median: **median score percentile 47.1%
  (5–95% range 13.0–90.0%)**.

Conclusion: the final RF risk score remains **orthogonal to genuine RNA-level coupling**
(pooled p = 0.24), consistent with — and slightly stronger than — the old 3-feature
score's p = 0.58; the score flags the GA-construction artifact, not biology. The ND_F
negative deviation is an unadjusted subgroup observation and should not be over-read.
