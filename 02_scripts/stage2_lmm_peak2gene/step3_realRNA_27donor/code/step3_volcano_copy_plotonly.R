#!/usr/bin/env Rscript
# Step 3 Fig 3 (plot-only): phase2_volcano_41donor is, by design (see
# step4_figures_27donor.R Fig 3), a verbatim copy of the step1_model_comparison
# model3_volcano figure. The full step4 script cannot be rerun here because
# upstream inputs (step1_model_comparison/results/model3_phase1.csv,
# step2_tophits_validation/results/per_donor_values.csv) are absent on the
# host, but they are not needed for this figure. No recomputation.

base_dir <- "/mnt/data/scATCA"
src_pdf <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/figures/model3_volcano.pdf")
src_png <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/figures/model3_volcano.png")
fig_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ok_pdf <- file.copy(src_pdf, file.path(fig_dir, "phase2_volcano_41donor.pdf"), overwrite = TRUE)
ok_png <- file.copy(src_png, file.path(fig_dir, "phase2_volcano_41donor.png"), overwrite = TRUE)
cat("Copied model3_volcano -> phase2_volcano_41donor.{pdf,png}:", ok_pdf, ok_png, "\n")
cat("Done:", format(Sys.time()), "\n")
