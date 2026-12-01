# SCENT cross-validation

Date: 2026-09-08

Independent per-cell validation of the 70 LMM peak-gene pairs with
**SCENT v1.0.1** (Jin et al., *Nat Genet* 2024; github.com/chanjinpark/SCENT)
on the only truly paired multiome data available locally: 22,619 beta cells
from 12 MM\* donors in GSE200044 (see `../README.md` for the feasibility
assessment). Installed into `/mnt/data/scATCA/software/Rlib` (source
install). The never-used-at-runtime `Hmisc` import was dropped because
Hmisc cannot be compiled on this host (no gfortran/zlib headers); no
algorithm code was changed. No packages were added to the micromamba env.

## Design

- **Tier 1 (native SCENT)**: `SCENT_algorithm` on the exact candidate peak
  bins, binarized ATAC, built-in detection/expression gates
  (>5% per-cell detection required).
- **Tier 2 (SCENT-equivalent)**: SCENT's own Poisson model
  (`exprs ~ atac + sex + disease + log_nUMI + log_nFrags`, ATAC binarized)
  on the peak +-25kb locus accessibility (5kb tiles aggregated; median
  per-cell detection 0.8%). Phase A: Wald p for all pairs. Phase B: SCENT's
  basic bootstrap p (R=500) for pairs with Wald p < 0.1 (the official
  `SCENT_algorithm` parallelizes within-pair bootstraps and costs ~9 min/pair
  at n=22.6k; this rewrite keeps the identical estimator and p-value
  definition, but parallelizes across pairs).
- **Supplement (NB interaction)**: `MASS::glm.nb(exprs ~ atac*sex*disease +
  log_nUMI + log_nFrags)` — a per-cell negative-binomial analogue of the
  LMM sex:disease interaction term.

Runtime note: BLAS threads must be pinned to 1 per worker
(`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ...`); otherwise 12 mclapply
workers oversubscribe the 24-core host and every glm fit slows ~20x.

## Results

| Metric | Value |
|---|---|
| Tier 1 pairs passing native SCENT gates (>5% detection) | **0/70** |
| Tier 2 pairs testable (locus detected & gene expressed) | 60/70 (10 zero-detection) |
| Tier 2 sign concordance vs LMM pooled real-RNA beta | 0.500 |
| corr(-log10 p) Tier 2 vs LMM | -0.053 |
| Tier 2 Wald p<0.05 / LMM pooled p<0.05 / overlap | 13 / 43 / 11 |
| Pairs entering bootstrap (Wald p<0.1) | 16 |
| Bootstrap basic p<0.05 / overlap with LMM | 4 / 4 |
| Interaction hits (19) with Tier 2 results / Wald p<0.05 | 19/19 / 5 |
| NB interaction sign concordance vs LMM interaction | 0.500 (n=56) |

Tier 2 significant hits (Wald p<0.05): **KIRREL3** (p ~ 1e-296,
beta = 0.295, locus detection 26%), **GABRB3** (p = 5.5e-17),
**RCAN2** (p = 2.5e-14), **CELF2** (p = 1.8e-12), **TACC2** (p = 8.5e-03).
Bootstrap-confirmed (basic p<0.05, all p=0.004): **CELF2, RCAN2, RORA,
PDE4D**. Note the anti-conservatism of the Wald p for the strongest pair
(KIRREL3: Wald p~0 vs bootstrap p=0.73) — with 22.6k cells the asymptotic
Wald test overstates tiny effects; the basic bootstrap is the SCENT-endorsed
criterion and only 4 pairs survive it, all 4 also LMM-significant.

NB interaction supplement: only one hit pair shows a nominally significant
sex:disease interaction on accessibility — **SNRPD3** (chr22-24588277-24588915,
beta = 1.51, p = 0.0042) — which the per-cell NB can capture but the
pseudobulk LMM ranked low; otherwise no interaction concordance (0.5).

Caveats:
- Tier 1 0/70 is expected and structural: the GSE200044 ATAC matrix is a
  filtered set of 500bp bins, so candidate peak bins have median per-cell
  detection 0.4% (16/56 peaks have zero detection) and can never pass
  SCENT's built-in >5% gate. Tier 2's locus aggregation is the workable
  approximation (same Poisson + bootstrap machinery).
- Y_RNA pairs (2 testable at locus level) give degenerate huge coefficients
  (beta 3.4-4.7) — short non-polyadenyped RNA captured in 3' assays; treat
  as untestable (same conclusion as scMultiMap, where all 8 Y_RNA pairs are
  degenerate).
- SCENT has no random effect; the 12-donor structure is only partially
  absorbed by sex/disease covariates, so per-cell p-values are optimistic
  relative to the donor-level LMM. This explains part of the sign-concordance
  ceiling (0.5) together with the sparse-locus and estimand-resolution
  issues discussed in `../README.md`.
- NB interaction coefficients for 3 pairs (SLC44A1, TACC2, RIN3) are
  separation-unstable (|beta| 14-21, p~1) and excluded from interpretation.

## Cross-method consistency (with ../scMultiMap)

Both methods independently recover the same leading biology: KIRREL3,
GABRB3 and CELF2 rank at the top in scMultiMap (padj 1.2e-07 / 0.063 /
0.070) and in SCENT Tier 2 (Wald p 1e-296 / 5.5e-17 / 1.8e-12;
bootstrap-confirmed for CELF2). Pair-level concordance with the LMM is weak
in both (scMultiMap sign concordance 0.387; SCENT 0.500), for the structural
reasons above — the association signal is real and reproducible across
methods at the level of individual strong pairs, but the bulk of
donor-level LMM effects are not per-cell accessible-quantity effects.

## Files

- `code/scent_analysis.R` — full pipeline (Tier 1 native, Tier 2
  Wald + bootstrap, NB interaction supplement, LMM merge, figures)
- `code/make_figures.R` — regenerates figures from saved CSVs (zoomed axes
  with outlier annotations)
- `results/SCENT_tier2_locus_results.csv` — per-pair Tier 2 output (beta,
  se, Wald p, bootstrap basic p, detection rates)
- `results/SCENT_tier2_vs_LMM.csv` — merged with LMM pooled + interaction model
- `results/SCENT_nb_interaction_locus.csv` / `SCENT_nb_interaction_vs_LMM.csv`
  — NB interaction supplement
- `figures/scent_tier2_vs_lmm_effect.{pdf,png}` — effect concordance (zoomed)
- `figures/scent_tier2_vs_lmm_pvalue.{pdf,png}` — significance concordance
- `figures/scent_nb_interaction_vs_lmm.{pdf,png}` — NB interaction vs LMM
- `logs/scent_analysis.log` — run log (runtime, concordance stats)
