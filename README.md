# scATCA — Diagnosing proxy-induced near-saturation in GeneActivity-based peak–gene coupling

Code repository for the manuscript:

> **Diagnosing proxy-induced near-saturation in GeneActivity-based peak–gene
> coupling: a reproducible protocol and transferable risk score**
> (submitted to *Briefings in Bioinformatics*)

GeneActivity (GA) scores are widely used as a gene-expression proxy in
single-cell ATAC-seq analysis. This repository contains the full analysis
code behind a chain of checks showing that GA-based peak–gene coupling can
be dominated by a proxy-induced near-saturation artefact, together with a
reusable near-saturation risk score that was searched over 339 model
configurations and validated at five external levels.

## Key findings and where the code lives

| Finding in the manuscript | Module |
|---|---|
| Genome-wide census: only 9.80% of GA-based peak–gene pairs survive real-RNA re-computation | `02_scripts/v2_ga_rescue_census/` |
| All 19 reported hits collapse to zero when axes are swapped (real accessibility + real RNA) | `02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/` |
| Near-saturation risk score: 339-configuration search + five-level external validation | `02_scripts/v2_risk_model_search/` (incl. `L3_external/`, `L5_external/`) |
| Simulation benchmark of false-positive rates under near-saturation | `02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/run_simulation_fpr_v2.R` |
| Pre-condition census and composition-confound calibration | `02_scripts/stage2_lmm_peak2gene/step4b_genome_wide_calibration/` |
| Cross-cohort replication in PBMC multiome | `02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc/` |
| SCENT / scMultiMap cross-method comparison | `02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation/`, `.../step6_scmultimap/` |
| External replication cohort (GSE200044) | `02_scripts/stage2_lmm_peak2gene/step9_external_replication/` |
| Sex-stratified expression analysis (limma) | `02_scripts/stage2_lmm_peak2gene/step7_sex_stratified_deg/` |
| MAGMA cell-type enrichment (DIAMANTE GWAS) | `02_scripts/stage4_gwas_causal/step7_magma_celltyping/` |
| ERα ChIP-Atlas validation | `02_scripts/stage4_gwas_causal/step9_chipatlas_validation/` |
| Data preparation (QC, integration, metacells) | `02_scripts/stage1_data_prep/`, `02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/` |

Small result tables cited in the Supplementary Information are kept at
their original relative paths under each module's `results/` directory, so
every file path referenced in the manuscript resolves inside this
repository. `Supplementary_Table_S4_339_combinations.csv` at the repository
root is the full record of the 339 searched configurations (identical to
`02_scripts/v2_risk_model_search/results/table_full_attempts.csv`).

## Environment

Analyses were run in a micromamba environment (`environment.yml`):
R 4.4.3 (Seurat 5.5.1, Signac 1.16.0, limma 3.62.1, harmony, lme4) and
Python 3.14 (NumPy 2.5.2, scikit-learn). MAGMA was run as the standalone
binary. For a fully locked package list, generate one from the environment
with `micromamba env export -n scatca`.

## Data

All data are public. See `01_data/README.md` for accession numbers and
download instructions (GSE266405, GSE266291, GSE169453, GSE200044,
GSE194401, GSE273594/nPOD, 10x PBMC 10k multiome, DIAMANTE GWAS summary
statistics). Raw and processed data are not redistributed here.

## Reproduction order

1. Download datasets following `01_data/README.md`.
2. `02_scripts/stage1_data_prep/` — QC, integration, metacell construction.
3. `02_scripts/stage2_lmm_peak2gene/` — peak–gene coupling, accessibility
   re-computation, calibration, cross-validation steps.
4. `02_scripts/v2_ga_rescue_census/code/` — run in numeric order
   (`01_` → `06_`) for the genome-wide census and sensitivity scans.
5. `02_scripts/v2_risk_model_search/code/` — risk-score search
   (`run_mode*.py`, `run_final.py`, `freeze_final_model.py`), then
   `L3_external/` and `L5_external/` for external validation.

## License

MIT (see `LICENSE`). Please cite the manuscript (see `CITATION.cff`)
when using this code.
