# scMultiMap cross-validation

Date: 2026-09-07

Independent per-cell validation of the 70 LMM peak-gene pairs with
**scMultiMap v1.0.1** (Su et al., *Nat Commun* 2025;
github.com/ChangSuBiostats/scMultiMap) on the only truly paired multiome data
available locally: 22,619 beta cells from 12 MM\* donors in GSE200044
(see `../README.md` for the feasibility assessment).

Correction vs the task brief: scMultiMap is an **R package**, not Python.
Installed into `/mnt/data/scATCA/software/Rlib` (source install; deps
Matrix/Signac/data.table were already in the scatca env). No packages were
added to the micromamba env.

## Design

- **Primary (locus level)**: one accessibility feature per candidate peak =
  the peak +-25kb locus aggregated from 5kb tiles (median per-cell detection
  0.8%; exact peak bins are mostly undetectable in the GSE200044 filtered
  500bp-bin matrix). `bsample = donor` accounts for the 12-donor structure.
  All 70 pairs tested.
- **Secondary (tile level)**: scMultiMap's native resolution — 139 (gene, 5kb
  tile) pairs for tiles within each peak locus; aggregated per candidate pair
  (n tiles, n significant at padj<0.2, best p, correlation).

## Results

| Metric | Value |
|---|---|
| Pairs tested (locus) | 70/70 |
| Sign concordance (scMultiMap cor vs LMM pooled real-RNA beta) | 0.387 |
| padj < 0.2 (paper's default cutoff) | 5 pairs |
| padj < 0.05 | 3 pairs |
| Overlap with LMM pooled p<0.05 (n=49) | 3 |
| Interaction hits (19) nominally recovered (padj<0.2) | 3/19 |
| Tile-level: candidate pairs with >=1 significant tile | 2/42 (with tiles) |

Top locus-level pairs: KIRREL3 (chr11-126756448-126757383; interaction hit),
padj = 1.2e-07, cor = 0.117; GABRB3 padj = 0.063; CELF2 padj = 0.070.
Top tile-level: RCN1 (chr11-31902447-31903639) p = 1.2e-05, cor = 0.42.

Caveats:
- Y_RNA pairs (8) have essentially zero locus accessibility in these cells;
  scMultiMap returns degenerate cor = 0 statistics for them — treated as
  untestable rather than validated.
- Overall concordance with the LMM is weak at the pair level. This is
  consistent with (a) 12-donor/2-condition-corner multiome subset
  (T2D_F n=2), (b) 0.3-1% per-cell accessibility detection at candidate
  loci in the GSE200044 bin matrix, and (c) the LMM pooled beta being a
  donor-level (pseudobulk) quantity — the two estimands differ in resolution
  and units (see `../README.md`).

## Files

- `code/scmultimap_analysis.R` — pipeline (locus + tile level, LMM merge, figures)
- `results/scMultiMap_locus_results.csv` — per-pair scMultiMap output (gene, peak, pval, test_stat, covar, cor, padj)
- `results/scMultiMap_tile_results.csv` / `scMultiMap_tile_aggregated.csv` — tile level
- `results/scMultiMap_vs_LMM.csv` — merged comparison table
- `figures/scmultimap_vs_lmm_effect.{pdf,png}` — effect concordance
- `figures/scmultimap_vs_lmm_pvalue.{pdf,png}` — significance concordance
- `figures/scmultimap_tile_support.{pdf,png}` — per-pair fraction of significant tiles
- `logs/scmultimap_analysis.log`
