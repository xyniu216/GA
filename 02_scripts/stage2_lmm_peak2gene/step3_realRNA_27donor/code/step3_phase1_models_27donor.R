# Stage 2 Step 3 (27-donor real-RNA rerun, FINAL plan B: stratified donor set)
#
# Structure (see results/README.md):
#   - phase2 (accessibility disease/sex/interaction): NOT rerun. Reuses the
#     41-donor result step1_model_comparison/results/model3_phase2.csv
#     (accessibility was genuinely measured in all 41 donors).
#   - phase1 (acc -> expr with REAL RNA): 27-donor subset, donor-level lm.
#     Candidates = the original 70 pairs whose gene is present in the
#     27-donor real-RNA matrix. Per pair, donor-level acc = mean log1p CPM
#     over the donor's metacells; pairs with donor-level acc variance < 1e-4
#     are flagged low_variability = TRUE but kept.
#   - Model 1: Bayesian sampling (brms + cmdstanr) for the old phase2
#     interaction-FDR top pairs (CELF2/SNRPD3/GABRB3/RIN3/ARHGEF3, skipping
#     genes missing from the RNA matrix and continuing down the ranking)
#     on pooled real-RNA data.
#   - Model 2: 1/se^2-weighted meta-regression pooled_beta ~ has_dmp
#     (has_dmp reused from step1_model_comparison/results/model2_dmp_annotation.csv).
#
# NOTE: T2D_F has only 2 donors (MM122, MM51). T2D_F-stratified estimates are
# near-descriptive; SEs are large. Reported as-is, see README.

set.seed(42)

suppressPackageStartupMessages({
  library(qs)
  library(dplyr)
})

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor")
res_dir  <- file.path(step_dir, "results")
log_dir  <- file.path(step_dir, "logs")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "step3_phase1_models_27donor.log")
con <- file(log_file, open = "wt")
sink(con, type = "output")
sink(con, type = "message")

cat("================================================\n")
cat("  Step 3 (27-donor rerun, plan B): phase1 + Model 1 + Model 2\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

donor_27 <- c(
  "HP2022801", "HP2024001", "HP2031401", "HP2105501", "HP2106201",
  "HP2107001", "HP2107901", "HP2108601", "HP2108901", "HP2110001",
  "HP2121601", "HP2123201", "HP2132801", "HP2202101", "SAMN15877725",
  "MM122", "MM51", "MM109", "MM60", "MM88", "MM97", "MM89",
  "MM110", "MM123", "MM59", "MM95", "MM98"
)

pairs <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
cat("Original candidate pairs:", nrow(pairs), "\n")

expr_rna <- read.csv(file.path(res_dir, "donor_realrna_expr_27donor.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
expr_genes <- setdiff(colnames(expr_rna), "donor")
cat("Real-RNA matrix:", nrow(expr_rna), "donors x", length(expr_genes), "genes; NA:", sum(is.na(expr_rna[, -1])), "\n")
stopifnot(all(donor_27 %in% expr_rna$donor))

# donor covariates
meta_mc <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr_metadata.csv"),
  stringsAsFactors = FALSE)
donor_cov <- unique(meta_mc[meta_mc$donor %in% donor_27,
  c("donor", "condition", "sex", "diabetes_status", "age", "bmi")])
rownames(donor_cov) <- donor_cov$donor
cat("\nCondition table (27 donors):\n"); print(table(donor_cov$condition))
cat("T2D_F donors:", paste(donor_cov$donor[donor_cov$condition == "T2D_F"], collapse = ","),
    "-- n=2, T2D_F-stratified estimates are near-descriptive.\n")

# keep pairs whose gene is in the RNA matrix
pairs$gene_present <- pairs$gene %in% expr_genes
cat("\nPairs with gene present in real-RNA matrix:", sum(pairs$gene_present), "/ 70\n")
cat("  Genes missing:", paste(unique(pairs$gene[!pairs$gene_present]), collapse = ", "), "\n")
pairs <- pairs[pairs$gene_present, ]

# ---- donor-level accessibility means for the 70-pair peaks (27 donors) ----
cat("\n[INFO] Donor-level accessibility (27 donors x candidate peaks)\n")
mc <- qread(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = TRUE, nthreads = 2)
atac_mat <- mc$atac_mat
meta <- mc$meta[rownames(atac_mat), ]
meta <- meta[meta$donor %in% donor_27 & meta$condition %in% c("ND_F", "ND_M", "T2D_F", "T2D_M"), ]
atac_mat <- atac_mat[rownames(meta), ]
peaks <- unique(pairs$peak)
acc_donor <- vapply(peaks, function(pk) {
  v <- tapply(atac_mat[rownames(meta), pk], meta$donor, mean)
  v[donor_27]
}, numeric(length(donor_27)))
colnames(acc_donor) <- peaks
rownames(acc_donor) <- donor_27
stopifnot(!any(is.na(acc_donor)))
cat("  Peaks:", length(peaks), "\n")

expr_mat_donor <- as.matrix(expr_rna[, -1]); rownames(expr_mat_donor) <- expr_rna$donor
cond_levels <- c("ND_F", "ND_M", "T2D_F", "T2D_M")

# low-variability flag (donor-level acc variance)
acc_var <- apply(acc_donor, 2, var)
low_var_peaks <- names(acc_var)[acc_var < 1e-4]
cat("  Peaks with donor-level acc variance < 1e-4:", length(low_var_peaks),
    paste(low_var_peaks, collapse = ", "), "\n")

fit_lm_safe <- function(f, d) {
  fit <- tryCatch(lm(f, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)$coefficients
  nm <- rownames(s)[grepl("^acc$", rownames(s))]
  if (length(nm) == 0) return(NULL)
  data.frame(beta = s[nm, "Estimate"], se = s[nm, "Std. Error"],
             df = fit$df.residual, pvalue = s[nm, "Pr(>|t|)"],
             stringsAsFactors = FALSE)
}

cat("\n[INFO] Phase 1: donor-level real-RNA lm(expr ~ acc), 4 conditions + pooled\n")
phase1_list <- lapply(seq_len(nrow(pairs)), function(i) {
  pid <- pairs$pair_id[i]; gn <- pairs$gene[i]; pk <- pairs$peak[i]
  res_l <- list()
  for (cl in cond_levels) {
    ds <- donor_cov$donor[donor_cov$condition == cl]
    d <- data.frame(expr = expr_mat_donor[ds, gn], acc = acc_donor[ds, pk])
    r <- fit_lm_safe(expr ~ acc, d)
    if (!is.null(r)) { r$condition <- cl; r$n_donor <- length(ds); res_l[[cl]] <- r }
  }
  d <- data.frame(expr = expr_mat_donor[donor_27, gn], acc = acc_donor[donor_27, pk],
                  condition = factor(donor_cov[donor_27, "condition"], levels = cond_levels))
  r <- fit_lm_safe(expr ~ acc + condition, d)
  if (!is.null(r)) { r$condition <- "pooled"; r$n_donor <- length(donor_27); res_l[["pooled"]] <- r }
  if (length(res_l) == 0) return(NULL)
  out <- do.call(rbind, res_l)
  out$pair_id <- pid; out$gene <- gn; out$peak <- pk
  out$low_variability <- pk %in% low_var_peaks
  out
})
phase1 <- do.call(rbind, phase1_list)
cat("  Phase 1 rows:", nrow(phase1), "\n")
write.csv(phase1, file.path(res_dir, "phase1_realrna_27donor.csv"), row.names = FALSE)

phase1_pooled <- phase1[phase1$condition == "pooled", c("pair_id", "gene", "peak", "beta", "se", "pvalue", "n_donor", "low_variability")]
colnames(phase1_pooled)[4:6] <- c("pooled_beta", "pooled_se", "pooled_p")
cat("  Pooled fits:", nrow(phase1_pooled), "/", nrow(pairs), "pairs\n")
cat("  Pooled beta summary:\n"); print(summary(phase1_pooled$pooled_beta))

# =====================================================================
# Model 1: Bayesian sampling on old phase2 interaction-FDR top pairs
# =====================================================================
cat("\n[INFO] Model 1: Bayesian hierarchical model (brms + cmdstanr)\n")
library(cmdstanr)
set_cmdstan_path(file.path(base_dir, "micromamba/envs/scatca/bin/cmdstan"))
options(brms.backend = "cmdstanr")
library(brms)

old_phase2 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
old_phase2$gene <- sub(".*:", "", old_phase2$pair_id)
ranked <- old_phase2[order(old_phase2$interaction_fdr), ]
# desired list per plan; fall back to the FDR ranking, skipping genes missing
# from the RNA matrix or with all-zero expression across the 27 donors
wanted <- c("CELF2", "SNRPD3", "GABRB3", "RIN3", "ARHGEF3")
gene_ok <- function(gn) {
  gn %in% expr_genes && sum(expr_mat_donor[donor_27, gn] > 0) >= 5
}
top5 <- c()
for (gn in wanted) {
  if (gene_ok(gn)) top5 <- c(top5, gn)
}
for (i in seq_len(nrow(ranked))) {   # continue down the ranking if any wanted gene was dropped
  if (length(top5) >= 5) break
  gn <- ranked$gene[i]
  if (gn %in% top5) next
  if (gene_ok(gn)) top5 <- c(top5, gn)
}
cat("  Model 1 genes:", paste(top5, collapse = ", "), "\n")

model1_data_for <- function(pk, gn) {
  d <- data.frame(expr = expr_mat_donor[donor_27, gn], acc = acc_donor[donor_27, pk],
                  donor = donor_27, sex = factor(donor_cov[donor_27, "sex"], levels = c("F", "M")),
                  diabetes_status = factor(donor_cov[donor_27, "diabetes_status"], levels = c("ND", "T2D")))
  acc_sd <- sd(d$acc)
  d$acc <- as.numeric(scale(d$acc))
  list(d = d, acc_sd = acc_sd)
}

extract_model1 <- function(fit, pid, acc_sd) {
  if (is.null(fit)) return(NULL)
  s <- summary(fit)$fixed
  safe <- function(rn, cn = "Estimate") if (rn %in% rownames(s)) s[rn, cn] else NA_real_
  data.frame(pair_id = pid, peak = sub(":.*", "", pid), gene = sub(".*:", "", pid),
             beta_acc = safe("acc") / acc_sd,
             beta_acc_sex = safe("acc:sexM") / acc_sd,
             beta_acc_disease = safe("acc:diabetes_statusT2D") / acc_sd,
             beta_acc_sex_disease = safe("acc:sexM:diabetes_statusT2D") / acc_sd,
             rhat_max = max(s[, "Rhat"], na.rm = TRUE),
             ess_bulk = min(s[, "Bulk_ESS"], na.rm = TRUE),
             stringsAsFactors = FALSE)
}

model1_fit0 <- NULL
model1_results <- list()
for (i in seq_along(top5)) {
  gn <- top5[i]
  pid <- ranked$pair_id[ranked$gene == gn][1]
  prep <- model1_data_for(sub(":.*", "", pid), gn)
  fit <- tryCatch({
    if (is.null(model1_fit0)) {
      model1_fit0 <- brm(expr ~ acc * sex * diabetes_status + (1 | donor),
        data = prep$d, family = gaussian(),
        prior = c(prior(normal(0, 2), class = Intercept),
                  prior(normal(0, 1), class = b),
                  prior(normal(0, 1), class = sd)),
        chains = 2, iter = 4000, warmup = 2000, cores = 1, silent = 2, refresh = 0,
        control = list(adapt_delta = 0.95, max_treedepth = 12))
      model1_fit0
    } else {
      update(model1_fit0, newdata = prep$d, refresh = 0)
    }
  }, error = function(e) { cat("  [WARN] Model 1 failed for", pid, ":", conditionMessage(e), "\n"); NULL })
  r <- extract_model1(fit, pid, prep$acc_sd)
  if (!is.null(r)) model1_results[[pid]] <- r
  cat(sprintf("  Model 1 progress: %d / %d\n", i, length(top5)))
}
model1_df <- do.call(rbind, model1_results)
cat("  Model 1 done:", nrow(model1_df), "pairs; median max-Rhat:",
    round(median(model1_df$rhat_max, na.rm = TRUE), 4),
    "| min bulk ESS:", min(model1_df$ess_bulk, na.rm = TRUE), "\n")
print(model1_df)
write.csv(model1_df, file.path(res_dir, "model1_realrna_sample.csv"), row.names = FALSE)

# =====================================================================
# Model 2: 1/se^2-weighted meta-regression pooled_beta ~ has_dmp
# =====================================================================
cat("\n[INFO] Model 2: DMP moderation meta-regression\n")
dmp_annot <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model2_dmp_annotation.csv"),
  stringsAsFactors = FALSE)
cat("  has_dmp annotation reused:", sum(dmp_annot$has_dmp), "/", nrow(dmp_annot), "pairs with DMP\n")
m2 <- merge(phase1_pooled, dmp_annot[, c("pair_id", "has_dmp", "n_dmp")], by = "pair_id")
m2 <- m2[is.finite(m2$pooled_se) & m2$pooled_se > 0, ]
cat("  Pairs in meta-regression:", nrow(m2), "\n")
w <- 1 / m2$pooled_se^2
fit_m2 <- lm(pooled_beta ~ has_dmp, data = m2, weights = w)
s2 <- summary(fit_m2)$coefficients
model2_results <- data.frame(
  n_pairs = nrow(m2), n_with_dmp = sum(m2$has_dmp),
  beta_noDMP = s2["(Intercept)", "Estimate"],
  beta_DMP_minus_noDMP = s2["has_dmpTRUE", "Estimate"],
  se_DMP_minus_noDMP = s2["has_dmpTRUE", "Std. Error"],
  p_value = s2["has_dmpTRUE", "Pr(>|t|)"],
  stringsAsFactors = FALSE)
cat("  Model 2 (pooled real-RNA acc->expr beta ~ has_dmp):\n"); print(model2_results)
write.csv(model2_results, file.path(res_dir, "model2_realrna_27donor.csv"), row.names = FALSE)

# =====================================================================
# Key-gene expression distribution table (for the README)
# =====================================================================
key_genes <- c("FRMD5", "RIN3", "CELF2", "SNRPD3", "GABRB3", "SLC44A1")
expr_dist <- do.call(rbind, lapply(key_genes, function(gn) {
  if (gn %in% expr_genes) {
    v <- expr_mat_donor[donor_27, gn]
    data.frame(gene = gn, n_expressing_donors = sum(v > 0),
               min = min(v), median = median(v), max = max(v),
               stringsAsFactors = FALSE)
  } else {
    data.frame(gene = gn, n_expressing_donors = 0, min = NA, median = NA, max = NA,
               stringsAsFactors = FALSE)
  }
}))
cat("\n  Key-gene real-RNA expression distribution (27 donors, log1p CPM):\n")
print(expr_dist, row.names = FALSE)
write.csv(expr_dist, file.path(res_dir, "key_gene_expr_distribution_27donor.csv"), row.names = FALSE)

cat("\n================================================\n")
cat("  Step 3 finished:", format(Sys.time()), "\n")
cat("================================================\n")
sink(type = "output")
sink(type = "message")
close(con)
