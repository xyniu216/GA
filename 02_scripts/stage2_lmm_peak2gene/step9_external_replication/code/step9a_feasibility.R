# Step 9a: Cohort feasibility survey for external replication of 19 disease x sex interaction hits
# Independent (non-GSE266291/405) human islet ATAC cohorts were surveyed on GEO (2026-09-08).
# Output: results/cohort_feasibility.csv
feas <- data.frame(
  cohort = c("GSE266291/GSE266405", "GSE160472 (Chiou2021_NatGenet)",
             "GSE194401 (Weng2023_NatCommun)", "GSE195460 (Wilson2022_NatCommun)",
             "GSE142465", "GSE150687", "AMP-T2D"),
  assay = c("scRNA + snATAC (own cohort)", "snATAC (combinatorial barcoding)",
            "scATAC (plate-based)", "snATAC (kidney cortex)", "scRNA (drug treatment)",
            "bulk/scRNA + ATAC (hypothalamus)", "bulk ATAC (controlled access)"),
  n_donors = c("41", "4 (all non-diabetic)", "11 (7 ND + 4 T2D)",
               "kidney, not islet", "3 + mouse", "mouse/hypothalamus", "dbGaP controlled"),
  t2d_donors = c("own data (excluded)", "No", "Yes (4)",
                 "n/a", "No", "No", "Yes but controlled-access"),
  usable_for_direction_replication = c("no (own cohort)", "no (no T2D)",
                                       "YES (selected)", "no (wrong tissue)",
                                       "no (wrong assay)", "no (wrong tissue)", "no (controlled access)"),
  download_via = c("local", "GEO ftp (BED/small)", "GEO ftp (bigWig) + SRA fastq (blocked by bandwidth)",
                   "GEO ftp", "n/a", "n/a", "dbGaP"),
  notes = c("GSE266291/GSE266405 = discovery cohort of this project (Tulane FMJ lab)",
            "Only ND donors; used as independent islet cCRE reference for overlap support",
            "Selected external cohort. Per-donor sex not published -> sex inferred from chrY coverage (planned); donor-level ND-vs-T2D test blocked by network bandwidth (19 GB fastq)",
            "Human kidney cortex DKD cohort, not islet",
            "Human islet scRNA drug-treatment, no ATAC, no T2D",
            "Hypothalamic neurons, not islet",
            "Requires dbGaP authorization"),
  stringsAsFactors = FALSE
)
out <- "results/cohort_feasibility.csv"
write.csv(feas, out, row.names = FALSE)
cat("written:", out, "\n")
