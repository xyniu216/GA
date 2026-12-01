# Stage 2 Step 3: 27-donor real-RNA rerun (FINAL plan B: stratified donor set)

Date: 2026-09-06

## Analysis structure (plan B)

The expression axis is redone with **real RNA** on the **27 donors that have
real RNA**, while the accessibility model (phase 2) is **reused from the
original 41-donor analysis**:

| Layer | Donor set | Data | Source |
|---|---|---|---|
| phase2 accessibility (disease/sex/interaction) | 41 donors (NOT rerun) | snATAC metacells | `step1_model_comparison/results/model3_phase2.csv` |
| phase1 acc→expr | 27 donors | real RNA pseudobulk + snATAC donor means | this directory |
| Model 1 Bayesian | 27 donors | pooled real RNA | this directory |
| Model 2 meta-regression | 27 donors | pooled real RNA betas | this directory |

Rationale: accessibility was genuinely measured in all 41 donors; discarding
14 donors would only lose accessibility information. Only the expression axis
suffered from the GeneActivity proxy, so only the expression axis is
restricted to the 27 donors with real RNA. The two layers are combined at
the population level (per pair), consistent with the cross-cohort design
statement used throughout (Dayeh cohort has no donor overlap either).

The previously attempted "plan C" (re-filter peaks on the 27-donor subset,
donor-level ≥20%-of-donors rule) is **abandoned**: it collapses to 6 peaks /
7 pairs because the GSE169453 ND and T2D donors measure largely complementary
accessible landscapes. Its outputs were deleted.

## 27-donor composition (verified against metacell metadata)

| Donor | Condition | Sex | RNA source |
|---|---|---|---|
| HP2022801, HP2024001, HP2105501, HP2106201, HP2108601, HP2108901, HP2121601, HP2132801, HP2202101 | ND_F | F | GSE266291 scRNA (`beta_rna_qc.qs`) |
| HP2031401, HP2107001, HP2107901, HP2110001, HP2123201, SAMN15877725 | ND_M | M | GSE266291 scRNA |
| MM89 | ND_F | F | GSE200044 multiome RNA |
| MM110, MM123, MM59, MM95, MM98 | ND_M | M | GSE200044 multiome RNA |
| MM122, MM51 | T2D_F | F | GSE200044 multiome RNA |
| MM109, MM60, MM88, MM97 | T2D_M | M | GSE200044 multiome RNA |

Condition counts: **ND_F=10, ND_M=11, T2D_F=2, T2D_M=4**.

> ⚠️ **T2D_F n=2 limitation**: T2D_F has only 2 donors (MM122, MM51).
> T2D_F-stratified estimates are near-descriptive; with n=2 the per-condition
> lm is saturated (df=0, SE/p = NA). SEs for any contrast involving T2D_F are
> large and p-values anti-conservative. Conclusions involving the female T2D
> stratum do **not** stand; ND-stratum, pooled (27-donor), T2D_M (n=4,
> still small) and accessibility-layer (41-donor) results are the ones that
> carry weight.

RNA quantification: per donor, sum counts → CPM → log1p over beta cells
(GSE266291: `beta_rna_qc.qs`; GSE200044: `beta_RNA.mtx`, beta-cell-only
matrix, barcodes carry the short-ID prefix, donor mapping via
`GSE169453_donor_metadata.csv` Short.ID, all 12 verified Multiome=Yes).
Matrix: `donor_realrna_expr_27donor.csv`, 27 × 1941 genes (63 pair genes +
7 core + top-2000 HVG universe), no NA (gene absent in a data set = 0).

## Key results

### phase1 (real RNA acc→expr, donor-level lm)
- All **70/70** original candidate pairs retained (all genes present in the
  RNA matrix); 56 unique peaks; 0 peaks flagged low_variability
  (donor-level acc variance < 1e-4). 286 rows = 70 pairs × (4 conditions +
  pooled); 70/70 pooled fits.
- **GeneActivity vs real RNA**: old GA pooled beta (41 donors, IV-weighted
  4-condition mean) vs new real-RNA pooled beta (27 donors), 64 comparable
  pairs: **Pearson r = 0.099** — the GeneActivity proxy betas do **not**
  reproduce with real RNA. The GA-based phase1 conclusions should be
  considered proxy-specific.

### Model 1 (brms + cmdstanr, pooled 27-donor data)
Old phase2 interaction-FDR top pairs: CELF2, SNRPD3, GABRB3, RIN3, ARHGEF3
(C9orf3, the raw #5, was passed over per plan: partial HP coverage).
All 5 fitted: median max-Rhat = 1.003, min bulk ESS = 142 (ARHGEF3;
diagnostics acceptable, ARHGEF3 the weakest).

### Model 2 (1/se²-weighted meta-regression pooled_beta ~ has_dmp)
69 pairs (1 pair had non-finite pooled SE), 13 with DMP within 50 kb.
**beta(DMP − noDMP) = 0.027 ± 0.032, p = 0.399** — no evidence that DMP
carrying peaks have stronger real-RNA acc→expr coupling.

### FRMD5 / RIN3 and validation genes (real RNA, 27 donors)
Expression distribution (log1p CPM pseudobulk; `key_gene_expr_distribution_27donor.csv`):

| gene | expressing donors | min | median | max |
|---|---|---|---|---|
| FRMD5 | 26/27 | 0.00 | 0.33 | 4.02 |
| RIN3 | 25/27 | 0.00 | 0.35 | 2.21 |
| CELF2 | 27/27 | 1.68 | 2.63 | 5.24 |
| SNRPD3 | 27/27 | 2.54 | 3.78 | 4.36 |
| GABRB3 | 27/27 | 3.36 | 4.12 | 6.17 |
| SLC44A1 | 27/27 | 2.61 | 3.29 | 5.03 |

- **FRMD5**: pooled acc→expr beta = −0.39 (p = 0.14, ns); per-condition
  ND_M −2.87 (p = 0.015). With real RNA there is **no significant
  accessibility–expression coupling** for FRMD5; its old strong
  GA-based disease signal is not confirmed on the expression axis. The old
  conclusion "FRMD5 sex-independent disease effect" was a phase2
  (accessibility) statement and is unaffected (41-donor phase2 reused:
  disease FDR ~ 0, interaction ns).
- **RIN3**: pooled beta = −0.99 (**p = 0.0068**); ND_M −1.26 (p = 0.041).
  The negative acc→expr coupling is supported by real RNA, but T2D_M stratum
  did not fit (n=4, low variability), so the male-T2D-specific aspect of the
  old interaction hit remains only accessibility-level evidence.

## Differences vs the old (41-donor, GeneActivity) analysis

1. Expression axis: GeneActivity proxy (all metacells) → real RNA pseudobulk
   restricted to 27 donors with matched RNA.
2. phase1 model: per-condition LMM/pseudobulk hybrid on metacells →
   donor-level lm (4 conditions + pooled with condition covariate).
3. phase2 (accessibility) and candidate pair definition: unchanged (reused).
4. T2D_F expression-side n=2 (old analysis had 4 T2D_F donors on the
   accessibility side; unchanged there).

## Files

| file | content |
|---|---|
| `donor_realrna_expr_27donor.csv` | 27 donors × 1941 genes real-RNA log1p CPM |
| `phase1_realrna_27donor.csv` | donor-level lm per pair × 4 conditions + pooled |
| `phase1_pooled_beta_geneactivity_vs_realrna.csv` | old GA vs new RNA pooled betas |
| `model1_realrna_sample.csv` | brms fits, 5 pairs, Rhat/ESS |
| `model2_realrna_27donor.csv` | DMP moderation meta-regression |
| `key_gene_expr_distribution_27donor.csv` | key-gene expression table |
| `../figures/phase1_geneactivity_vs_realrna_scatter.{pdf,png}` | GA vs RNA betas |
| `../figures/tophits_realrna_scatter.{pdf,png}` | 41-donor accessibility vs 27-donor RNA |
| `../figures/phase2_volcano_41donor.{pdf,png}` | copied 41-donor volcano (phase2 unchanged) |

Code: `../code/step1_expr_matrix_27donor.R`,
`../code/step3_phase1_models_27donor.R`, `../code/step4_figures_27donor.R`.
GSE200044 raw data + `download.log` + `parallel_dl.sh` in
`01_data/external_datasets/GSE200044/` (1.2 GB processed_matrix tarball,
integrity-verified; the beta-only RNA matrix was used directly).
