# Data sources

All datasets used in this study are publicly available. Download them from
their original repositories; this repository does not redistribute raw or
processed data.

| Dataset | Repository / accession | Used for |
|---|---|---|
| Human islet snMultiome (T2D cohort) | GEO: GSE266405 (snATAC-seq), GSE266291 (snRNA-seq) | Main analysis cohort (41 donors, four conditions) |
| Human islet scRNA-seq | GEO: GSE169453 | Real-RNA reference / integration |
| Human islet snATAC-seq (replication) | GEO: GSE200044 | External replication |
| Human islet ATAC-seq | GEO: GSE194401 | QC / bigwig tracks |
| nPOD pancreas snATAC-seq | GEO: GSE273594 (nPOD program) | External validation (risk-score calibration) |
| 10x PBMC 10k multiome | 10x Genomics website | Cross-tissue replication |
| DIAMANTE T2D GWAS summary statistics | DIAGRAM consortium / EBI GWAS Catalog | MAGMA cell-type enrichment |
| ChIP-Atlas ERα (ESR1) peaks | ChIP-Atlas (chip-atlas.org) | TF binding validation |

Place downloaded files under this directory (`01_data/`) and adjust the
paths at the top of each script if your layout differs.
