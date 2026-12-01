#!/usr/bin/env Rscript
# ③ donor-subsampling survival curves (real-RNA panel, 27 donors)
# ④ donor-level accessibility Gini + influence on GA interaction contrast
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"), stringsAsFactors = FALSE)
rna_donor <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/donor_realrna_expr_27donor.csv"), stringsAsFactors = FALSE, check.names = FALSE)
old <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"), stringsAsFactors = FALSE)

donors <- unique(mc$meta$donor[mc$meta$condition %in% c("ND_F","ND_M","T2D_F","T2D_M")])
acc_donor <- sapply(donors, function(dd) {
  m <- mc$meta$donor == dd
  colMeans(mc$atac_mat[m, , drop = FALSE])
})
colnames(acc_donor) <- donors
rna_mat <- as.matrix(rna_donor[, -1]); rownames(rna_mat) <- rna_donor[[1]]
common <- intersect(colnames(acc_donor), rownames(rna_mat))

# ---------- ③ survival under donor subsampling ----------
rates <- c(1.0, 0.9, 0.8, 0.7, 0.6, 0.5)
set.seed(2026)
one <- function(pid) {
  gn <- sub(".*:", "", pid); pk <- sub(":.*", "", pid)
  if (!(gn %in% colnames(rna_mat)) || !(pk %in% rownames(acc_donor))) return(NULL)
  x <- acc_donor[pk, common]; y <- rna_mat[common, gn]
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]
  if (length(x) < 10 || sd(x) < 1e-8) return(NULL)
  f0 <- summary(lm(y ~ x))$coefficients
  if (!("x" %in% rownames(f0))) return(NULL)
  sig0 <- f0["x", "Pr(>|t|)"] < 0.05; b0 <- sign(f0["x", "Estimate"])
  surv <- sapply(rates, function(rt) {
    keep_frac <- mean(sapply(1:200, function(r) {
      idx <- sample(seq_along(x), max(6, floor(length(x) * rt)))
      if (length(unique(x[idx])) < 2) return(FALSE)
      s <- summary(lm(y[idx] ~ x[idx]))$coefficients
      ("x[idx]" %in% rownames(s)) && s["x[idx]", "Pr(>|t|)"] < 0.05 && sign(s["x[idx]", "Estimate"]) == b0 && sig0
    }))
    keep_frac
  })
  data.frame(pair_id = pid, t(surv))
}
surv <- do.call(rbind, lapply(cp$pair_id, one))
colnames(surv)[-1] <- paste0("r", rates)
rna_p <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv"), stringsAsFactors = FALSE)
rna_p <- rna_p[rna_p$condition == "pooled" & rna_p$pvalue != "NA", ]
surv$rna_sig <- surv$pair_id %in% rna_p$pair_id[as.numeric(rna_p$pvalue) < 0.05]
surv$group <- ifelse(surv$pair_id %in% cp$pair_id[cp$gene %in% old$gene], "former GA hit (19)",
              ifelse(surv$rna_sig, "real-RNA coupled", "not coupled"))
write.csv(surv, file.path(base, "results", "donor_subsampling_survival.csv"), row.names = FALSE)
cat("survival by group (rows=rates 1.0->0.5):\n")
g <- aggregate(. ~ group, surv[, c("group", paste0("r", rates))], mean)
print(round(g[, -1], 3))

# ---------- ④ donor Gini + influence ----------
counts <- mc$pb_atac[unique(cp$peak), ]
donor_counts <- sapply(donors, function(dd) {
  m <- mc$meta$donor == dd
  Matrix::rowSums(counts[, m, drop = FALSE])
})
colnames(donor_counts) <- donors
gini <- apply(donor_counts, 2, function(v) {
  if (sum(v) <= 0) return(NA_real_)
  v <- sort(v); n <- length(v)
  sum((2 * seq_len(n) - n - 1) * v) / (n * sum(v))
})
dm <- data.frame(donor = donors, gini = as.numeric(gini),
                 condition = sapply(donors, function(dd) unique(mc$meta$condition[mc$meta$donor == dd])))
write.csv(dm, file.path(base, "results", "donor_gini.csv"), row.names = FALSE)
cat("\ndonor Gini summary by condition:\n")
print(aggregate(gini ~ condition, dm, mean))

# influence of each donor on the GA interaction contrast (19 hits)
atac <- mc$atac_mat; expr <- mc$expr_mat; meta <- mc$meta
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
hit_pairs <- cp$pair_id[cp$gene %in% old$gene]
infl <- do.call(rbind, lapply(hit_pairs, function(pid) {
  gn <- sub(".*:", "", pid); pk <- sub(":.*", "", pid)
  d <- data.frame(donor = meta$donor, cond = meta$condition,
                  acc = atac[, pk], expr = expr[, gn])
  contrast_all <- sapply(conds, function(cd) {
    dc <- d[d$cond == cd, ]; if (sd(dc$acc) < 1e-8) return(NA)
    cov(dc$acc, dc$expr) / var(dc$acc)
  })
  ct0 <- (contrast_all["T2D_M"] - contrast_all["ND_M"]) - (contrast_all["T2D_F"] - contrast_all["ND_F"])
  dels <- sapply(donors, function(dd) {
    c_d <- sapply(conds, function(cd) {
      dc <- d[d$cond == cd & d$donor != dd, ]
      if (nrow(dc) < 5 || sd(dc$acc) < 1e-8) return(NA)
      cov(dc$acc, dc$expr) / var(dc$acc)
    })
    ct <- (c_d["T2D_M"] - c_d["ND_M"]) - (c_d["T2D_F"] - c_d["ND_F"])
    abs(ct - ct0)
  })
  data.frame(pair_id = pid, donor = donors, delta = as.numeric(dels))
}))
infl$gini <- dm$gini[match(infl$donor, dm$donor)]
write.csv(infl, file.path(base, "results", "donor_influence_on_ga_contrast.csv"), row.names = FALSE)
dm2 <- aggregate(delta ~ donor, infl, mean)
dm2$gini <- dm$gini[match(dm2$donor, dm$donor)]
cat("\ncor(donor Gini, mean |delta contrast| over 19 hits):",
    round(cor(dm2$gini, dm2$delta), 3), "\n")
print(dm2[order(-dm2$delta), ][1:6, ])
