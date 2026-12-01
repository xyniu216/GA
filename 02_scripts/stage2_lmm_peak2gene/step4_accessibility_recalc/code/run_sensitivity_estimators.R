#!/usr/bin/env Rscript
# =====================================================================
# Step 4 sensitivity: metacell-level OLS with donor-clustered SE
# ---------------------------------------------------------------------
# Estimator 1 (primary sensitivity): per-metacell normalized accessibility
#   acc_norm ~ diabetes * sex + dataset + age + bmi
#   OLS with standard errors clustered by donor (hand-coded sandwich;
#   no lme4 dependency). Donor is the independent experimental unit.
#
# Estimator 2 (count-robust): per-donor presence rate = fraction of the
#   donor's metacells with the peak accessible (>0), lm on logit scale.
#
# Same 56-peak universe, same 41 donors / 4 conditions as run_accessibility_recalc.R.
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
con <- file(file.path(base, "logs", "sensitivity.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")
cat("Sensitivity started:", format(Sys.time()), "\n")

mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
peaks <- sort(unique(cp$peak))
counts <- mc$pb_atac[peaks, , drop = FALSE]   # raw counts, peaks x metacells
norm_a <- mc$norm_atac[peaks, , drop = FALSE] # normalized, peaks x metacells
meta <- mc$meta

keep <- meta$condition %in% c("ND_F", "ND_M", "T2D_F", "T2D_M")
m <- meta[keep, ]
cells <- rownames(m)

# donor-level covariates
dm <- unique(m[, c("donor", "sex", "diabetes_status", "dataset", "age", "bmi")])
rownames(dm) <- dm$donor

# ---------- estimator 1: OLS + donor-clustered sandwich SE ----------
cluster_fit <- function(y, X, cl) {
  # y: response; X: model matrix (with intercept); cl: cluster id factor
  N <- nrow(X); K <- ncol(X)
  XtX_inv <- solve(crossprod(X))
  b <- as.numeric(XtX_inv %*% crossprod(X, y))
  u <- as.numeric(y - X %*% b)
  meat <- matrix(0, K, K)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]; ug <- u[idx]
    s <- as.numeric(crossprod(Xg, ug))
    meat <- meat + outer(s, s)
  }
  G <- nlevels(cl)
  V <- XtX_inv %*% meat %*% XtX_inv
  V <- V * (G / (G - 1)) * ((N - 1) / (N - K))
  se <- sqrt(diag(V))
  tstat <- b / se
  pval <- 2 * pt(-abs(tstat), df = G - 1)   # inference on G-1 (donor) df
  list(b = b, se = se, p = pval)
}

mkX <- function(dat) {
  model.matrix(~ diabetes * sex + dataset + age + bmi,
               data = data.frame(diabetes = factor(dat$diabetes_status, levels = c("ND","T2D")),
                                 sex = factor(dat$sex, levels = c("F","M")),
                                 dataset = factor(dat$dataset),
                                 age = dat$age, bmi = dat$bmi))
}

res1 <- do.call(rbind, lapply(peaks, function(pk) {
  y <- as.numeric(norm_a[pk, cells])
  dat <- cbind(m[, c("donor","sex","diabetes_status","dataset","age","bmi")])
  X <- mkX(dat)
  cl <- factor(dat$donor)
  f <- cluster_fit(y, X, cl)
  nm <- c("diabetesT2D", "sexM", "diabetesT2D:sexM")
  getp <- function(nm) { i <- match(nm, colnames(X)); c(f$b[i], f$se[i], f$p[i]) }
  g_d <- getp("diabetesT2D"); g_s <- getp("sexM"); g_i <- getp("diabetesT2D:sexM")
  data.frame(peak = pk, disease_beta = g_d[1], disease_p = g_d[3],
             sex_beta = g_s[1], sex_p = g_s[3],
             interact_beta = g_i[1], interact_p = g_i[3])
}))
res1$disease_fdr <- p.adjust(res1$disease_p, "BH")
res1$sex_fdr <- p.adjust(res1$sex_p, "BH")
res1$interact_fdr <- p.adjust(res1$interact_p, "BH")
res1$estimator <- "metacell_OLS_clusterSE"
cat("\n[Estimator 1] metacell OLS + donor cluster SE\n")
cat("interaction FDR<0.05:", sum(res1$interact_fdr < 0.05),
    "| min interact p:", min(res1$interact_p), "\n")
cat("disease FDR<0.05:", sum(res1$disease_fdr < 0.05),
    "| min disease p:", min(res1$disease_p), "\n")

# ---------- estimator 2: per-donor presence rate, logit lm ----------
res2 <- do.call(rbind, lapply(peaks, function(pk) {
  cnt <- as.numeric(counts[pk, cells])
  acc <- cnt > 0
  dprop <- data.frame(donor = m$donor, acc = acc)
  pr <- aggregate(acc ~ donor, dprop, mean)
  dmk <- dm[pr$donor, ]
  y <- log((pr$acc + 0.01) / (1 - pr$acc + 0.01))
  X <- mkX(dmk)
  fit <- lm(y ~ X - 1)
  s <- summary(fit)$coefficients
  getp <- function(nm) { i <- match(paste0("X", nm), rownames(s)); c(s[i, "Estimate"], s[i, "Pr(>|t|)"]) }
  g_d <- getp("diabetesT2D"); g_s <- getp("sexM"); g_i <- getp("diabetesT2D:sexM")
  data.frame(peak = pk, disease_beta = g_d[1], disease_p = g_d[2],
             sex_beta = g_s[1], sex_p = g_s[2],
             interact_beta = g_i[1], interact_p = g_i[2])
}))
res2$disease_fdr <- p.adjust(res2$disease_p, "BH")
res2$sex_fdr <- p.adjust(res2$sex_p, "BH")
res2$interact_fdr <- p.adjust(res2$interact_p, "BH")
res2$estimator <- "donor_presence_rate_logit"
cat("\n[Estimator 2] donor presence rate (logit)\n")
cat("interaction FDR<0.05:", sum(res2$interact_fdr < 0.05),
    "| min interact p:", min(res2$interact_p), "\n")
cat("disease FDR<0.05:", sum(res2$disease_fdr < 0.05),
    "| min disease p:", min(res2$disease_p), "\n")

out <- rbind(res1, res2)
gene_map <- sapply(peaks, function(p) paste(unique(cp$gene[cp$peak == p]), collapse = ";"))
out$genes <- gene_map[out$peak]
write.csv(out, file.path(base, "results", "accessibility_sensitivity_estimators.csv"), row.names = FALSE)

# old hits comparison
old <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"),
  stringsAsFactors = FALSE)
old_peaks <- unique(cp$peak[cp$gene %in% old$gene])
cat("\nold-hit peaks: n =", length(old_peaks), "\n")
for (est in c("metacell_OLS_clusterSE", "donor_presence_rate_logit")) {
  sub <- out[out$estimator == est & out$peak %in% old_peaks, ]
  cat(sprintf("[%s] old-hit peaks: interact p<0.05: %d/%d | disease p<0.05: %d/%d\n",
      est, sum(sub$interact_p < 0.05), nrow(sub), sum(sub$disease_p < 0.05), nrow(sub)))
}
cat("\nDONE:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
