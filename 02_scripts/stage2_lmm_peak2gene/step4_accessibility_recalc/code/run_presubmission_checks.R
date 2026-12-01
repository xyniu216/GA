#!/usr/bin/env Rscript
# Pre-submission checks: quantitative items
#  (3A) risk scores of the 49 real-RNA-coupled pairs vs others
#  (3B) cross-condition slope consistency (coupled vs non-coupled)
#  (3C) LOO donor stability of real-RNA coupling (coupled vs non)
#  (6)  overlap of former 19 GA hits with the 49 coupled; SLC44A1 journey numbers
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")

feat <- read.csv(file.path(base, "results", "risk_features_main.csv"), stringsAsFactors = FALSE)
diag <- read.csv(file.path(base, "results", "ga_saturation_diagnostics_70pairs.csv"), stringsAsFactors = FALSE)
rna <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv"), stringsAsFactors = FALSE)
rna_p <- rna[rna$condition == "pooled" & rna$pvalue != "NA", c("pair_id", "beta", "pvalue")]
old <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"), stringsAsFactors = FALSE)

coupled <- rna_p$pair_id[as.numeric(rna_p$pvalue) < 0.05]
cat("coupled pairs:", length(coupled), "\n")

# ---- risk model scores (train coefs from 3-feature logistic) ----
feats <- c("acc_sparsity", "ga_sd", "focal_share")
lg <- glm(saturated ~ ., data = feat[, c("saturated", feats)], family = binomial)
feat$risk <- predict(lg, feat, type = "response")
pair_risk <- aggregate(risk ~ pair_id, feat, mean)
pair_risk$coupled <- pair_risk$pair_id %in% coupled
cat("\n(3A) mean risk score, coupled vs non-coupled:\n")
print(aggregate(risk ~ coupled, pair_risk, function(x) c(mean = mean(x), sd = sd(x))))
cat("coupled pairs with mean risk > 0.202 (high):",
    sum(pair_risk$risk[pair_risk$coupled] > 0.202), "/", sum(pair_risk$coupled), "\n")
cat("non-coupled pairs with mean risk > 0.202:",
    sum(pair_risk$risk[!pair_risk$coupled] > 0.202), "/", sum(!pair_risk$coupled), "\n")
w <- wilcox.test(risk ~ coupled, pair_risk)
cat("Wilcoxon p:", format.pval(w$p.value), "\n")

# ---- (3B) cross-condition slope consistency ----
sl <- reshape(diag[, c("pair_id", "condition", "slope")], idvar = "pair_id", timevar = "condition", direction = "wide")
sl$sd_slope <- apply(sl[, -1], 1, sd, na.rm = TRUE)
sl$coupled <- sl$pair_id %in% coupled
cat("\n(3B) cross-condition slope SD, coupled vs non:\n")
print(aggregate(sd_slope ~ coupled, sl, function(x) c(mean = mean(x), sd = sd(x))))
cat("Wilcoxon p:", format.pval(wilcox.test(sd_slope ~ coupled, sl)$p.value), "\n")

# ---- (3C) LOO donor stability of real-RNA coupling ----
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
rna_donor <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/donor_realrna_expr_27donor.csv"), stringsAsFactors = FALSE, check.names = FALSE)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
donors <- unique(mc$meta$donor[mc$meta$condition %in% c("ND_F","ND_M","T2D_F","T2D_M")])
acc_donor <- sapply(donors, function(dd) {
  m <- mc$meta$donor == dd
  colMeans(mc$atac_mat[m, , drop = FALSE])
})
colnames(acc_donor) <- donors
rna_mat <- as.matrix(rna_donor[, -1]); rownames(rna_mat) <- rna_donor[[1]]
common <- intersect(colnames(acc_donor), rownames(rna_mat))
cat("\n(3C) LOO stability on", length(common), "donors\n")
one_pair <- function(pid) {
  gn <- sub(".*:", "", pid); pk <- sub(":.*", "", pid)
  if (!(gn %in% colnames(rna_mat)) || !(pk %in% rownames(acc_donor))) return(NULL)
  x <- acc_donor[pk, common]; y <- rna_mat[common, gn]
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]
  if (length(x) < 10 || sd(x) < 1e-8) return(NULL)
  full <- summary(lm(y ~ x))$coefficients
  b_full <- full["x", "Estimate"]
  p_full <- full["x", "Pr(>|t|)"]
  keep <- sapply(seq_along(x), function(i) {
    xi <- x[-i]; yi <- y[-i]
    if (length(unique(xi)) < 2) return(FALSE)
    s <- summary(lm(yi ~ xi))$coefficients
    if (!("xi" %in% rownames(s))) return(FALSE)
    s["xi", "Pr(>|t|)"] < 0.05 && sign(s["xi", "Estimate"]) == sign(b_full)
  })
  data.frame(pair_id = pid, stability = mean(keep), p_full = p_full, beta = b_full)
}
stab <- do.call(rbind, lapply(cp$pair_id, one_pair))
stab$coupled <- stab$pair_id %in% coupled
write.csv(stab, file.path(base, "results", "loo_stability_realrna.csv"), row.names = FALSE)
cat("LOO stability rows:", nrow(stab), "\n")
print(aggregate(stability ~ coupled, stab, function(x) c(mean = mean(x), sd = sd(x))))
cat("Wilcoxon p:", format.pval(wilcox.test(stability ~ coupled, stab)$p.value), "\n")

# ---- (6) overlap former hits vs coupled; SLC44A1 journey ----
hit_pairs <- cp$pair_id[cp$gene %in% old$gene]
cat("\n(6) former-19 pairs also real-RNA coupled:", length(intersect(hit_pairs, coupled)), "/ 19\n")
s <- stab[stab$pair_id == "chr9-105329340-105331003:SLC44A1", ]
cat("SLC44A1: LOO stability =", round(s$stability, 3), " pooled p =", format.pval(s$p_full), "\n")
g44 <- read.csv(file.path(base, "results", "gse200044_ga_vs_rna_diagnostics.csv"), stringsAsFactors = FALSE)
print(g44[g44$gene == "SLC44A1", c("condition","ga_resid_sd","rna_resid_sd","rna_slope")])
acc <- read.csv(file.path(base, "results", "accessibility_donor_pseudobulk_results.csv"), stringsAsFactors = FALSE)
print(acc[acc$genes == "SLC44A1", c("interact_p","disease_p")])

