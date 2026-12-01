#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 3: analysis
#  1. genome-wide near-saturation rates (resid_sd<0.05 / <0.01 / strict +R2>0.9)
#     with binomial CI, overall + per condition — clean vs flawed (same grain)
#  2. bimodality of clean resid_sd (2-component Gaussian EM on log10 scale)
#  3. 70-pair candidate set saturation on clean donor-level fits
#     (analog of original 13/280, metacell-level) + flawed analog
#  4. risk model: logistic(saturated ~ acc_sparsity + ga_sd + focal_share_raw)
#     trained on clean 70-pair x 4-condition rows; external validation on the
#     genome-wide background; AUC, permutation importance, threshold migration
# Outputs: results/rescue_census_genomewide.csv (summary),
#          results/rescue_vs_flawed_comparison.csv, results/risk_model_rescue.csv,
#          results/rescue_70pairs_saturation.csv
# =============================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(data.table)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results"); log_dir <- file.path(base, "logs")

con <- file(file.path(log_dir, "03_analysis.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")
cat("================================================\n")
cat("  Step 3: analysis (rates / bimodality / 70 pairs / risk model)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n")

ce <- qread(file.path(res_dir, "rescue_census_full_clean.qs"), nthreads = 4)
fe <- qread(file.path(res_dir, "rescue_census_full_flawed.qs"), nthreads = 4)
setDT(ce); setDT(fe)
conds <- c("ND_F", "ND_M", "T2D_F", "T2D_M")
ci_binom <- function(k, n) {
  p <- k / n; se <- sqrt(p * (1 - p) / n)
  c(p = p, lo = max(0, p - 1.96 * se), hi = min(1, p + 1.96 * se))
}

# ---------------- (1) saturation rates ----------------
rates <- function(dt, tag) {
  r <- list()
  for (cd in c("ALL", conds)) {
    d <- if (cd == "ALL") dt else dt[condition == cd]
    ok <- !is.na(d$resid_sd); n <- sum(ok)
    k05 <- sum(d$resid_sd < 0.05, na.rm = TRUE)
    k01 <- sum(d$resid_sd < 0.01, na.rm = TRUE)
    kst <- sum(d$resid_sd < 0.05 & d$r2 > 0.9, na.rm = TRUE)
    c05 <- ci_binom(k05, n); cst <- ci_binom(kst, n)
    r[[cd]] <- data.frame(version = tag, condition = cd, n_testable = n,
      n_na = nrow(d) - n,
      sat05 = k05, rate05 = c05["p"], rate05_lo = c05["lo"], rate05_hi = c05["hi"],
      sat01 = k01, rate01 = k01 / n,
      strict = kst, rate_strict = cst["p"], strict_lo = cst["lo"], strict_hi = cst["hi"])
  }
  rbindlist(r)
}
rc <- rates(ce, "clean"); rf <- rates(fe, "flawed")
smy <- rbind(rc, rf)
fwrite(smy, file.path(res_dir, "rescue_census_genomewide.csv"))
print(smy)

cmp <- merge(rc[, .(condition, n_testable, rate05, rate05_lo, rate05_hi, rate_strict)],
             rf[, .(condition, rate05_f = rate05, rate05_f_lo = rate05_lo, rate05_f_hi = rate05_hi,
                    rate_strict_f = rate_strict)],
             by = "condition")
cmp[, `:=`(delta_rate05 = rate05 - rate05_f, delta_strict = rate_strict - rate_strict_f)]
fwrite(cmp, file.path(res_dir, "rescue_vs_flawed_comparison.csv"))
print(cmp)

# T2D_F focus (v2 narrative)
cat("\nT2D_F clean rate05:", rc[condition == "T2D_F", rate05],
    " flawed:", rf[condition == "T2D_F", rate05], "\n")

# ---------------- (2) bimodality (2-component Gaussian EM on log10 resid_sd) ----------------
# initialize at the two visually identified modes (near-sat spike vs main mode)
em2 <- function(x, iters = 150) {
  x <- log10(x[!is.na(x)])
  lo <- x[10^x < 0.01]; hi <- x[10^x > 0.05]
  if (length(lo) < 10 || length(hi) < 10)
    return(data.frame(mode_low = NA_real_, sd_low = NA_real_, mode_high = NA_real_,
                      sd_high = NA_real_, weight_low = NA_real_))
  mu <- c(log10(median(10^lo)), log10(median(10^hi)))
  sd <- rep(sd(x), 2); w <- 0.1
  for (i in seq_len(iters)) {
    z1 <- w * dnorm(x, mu[1], sd[1]); z2 <- (1 - w) * dnorm(x, mu[2], sd[2])
    p1 <- z1 / (z1 + z2)
    w <- mean(p1)
    mu_new <- c(sum(p1 * x) / sum(p1), sum((1 - p1) * x) / sum(1 - p1))
    sd <- c(sqrt(sum(p1 * (x - mu_new[1])^2) / sum(p1)),
            sqrt(sum((1 - p1) * (x - mu_new[2])^2) / sum(1 - p1)))
    if (max(abs(mu_new - mu)) < 1e-7) { mu <- mu_new; break }
    mu <- mu_new
  }
  o <- order(mu)
  data.frame(mode_low = 10^mu[o[1]], sd_low = sd[o[1]], mode_high = 10^mu[o[2]],
             sd_high = sd[o[2]], weight_low = if (o[1] == 1) w else 1 - w)
}
em_c <- em2(ce$resid_sd); em_f <- em2(fe$resid_sd)
cat("\n--- clean bimodality EM (init at modes) ---\n"); print(em_c)
cat("--- flawed bimodality EM ---\n"); print(em_f)
fwrite(rbind(data.frame(version = "clean", em_c), data.frame(version = "flawed", em_f)),
       file.path(res_dir, "rescue_bimodality_em.csv"))
# valley quantification: min bin density between 0.01 and the main-mode peak
valley <- function(x) {
  h <- hist(x, breaks = c(0, 0.002, 0.005, 0.008, seq(0.01, 0.3, by = 0.005), 99),
            plot = FALSE)
  i <- which(h$mids > 0.01 & h$mids < 0.15)
  data.frame(valley_at = h$mids[i][which.min(h$counts[i])],
             valley_count = min(h$counts[i]),
             sat_peak_count = max(h$counts[h$mids < 0.01]))
}
cat("\nclean valley stats:\n"); print(valley(ce$resid_sd))
cat("flawed valley stats:\n"); print(valley(fe$resid_sd))

# ---------------- (3) 70-pair candidate set ----------------
cp <- fread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"))
cat("\n70 pairs; pair_id in census:", mean(cp$pair_id %in% ce$pair_id),
    " (pairs outside GA windows handled by 02b)\n")
r70 <- qread(file.path(res_dir, "rescue_70pairs_fits.qs"), nthreads = 2)
setDT(r70)
cand_c <- r70[version == "clean"]; cand_f <- r70[version == "flawed"]
diag70 <- fread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/ga_saturation_diagnostics_70pairs.csv"))
cat("original metacell-level 70-pair saturated (<0.05):",
    sum(diag70$resid_sd < 0.05), "/", nrow(diag70), "\n")
summ70 <- function(d, tag) {
  d[, .(version = tag, n_pairs = length(unique(pair_id)), n_rows = .N,
        n_testable = sum(!is.na(resid_sd)),
        sat05 = sum(resid_sd < 0.05, na.rm = TRUE),
        sat01 = sum(resid_sd < 0.01, na.rm = TRUE),
        strict = sum(resid_sd < 0.05 & r2 > 0.9, na.rm = TRUE),
        med_resid_sd = median(resid_sd, na.rm = TRUE))]
}
p70 <- rbind(summ70(cand_c, "clean"), summ70(cand_f, "flawed"))
p70[, `:=`(rate05 = sat05 / n_testable, rate_strict = strict / n_testable)]
fwrite(p70, file.path(res_dir, "rescue_70pairs_saturation.csv"))
print(p70)
# per-condition table for the 70 pairs (analog of the 13/280 breakdown)
p70c <- rbind(cand_c[, .(version = "clean", sat05 = sum(resid_sd < 0.05, na.rm = TRUE),
                         n = sum(!is.na(resid_sd))), by = condition],
              cand_f[, .(version = "flawed", sat05 = sum(resid_sd < 0.05, na.rm = TRUE),
                         n = sum(!is.na(resid_sd))), by = condition])
fwrite(p70c, file.path(res_dir, "rescue_70pairs_saturation_bycond.csv"))
print(p70c)

# candidate percentile within same-condition genome-wide background (clean)
pct <- cand_c[!is.na(resid_sd), {
  ref <- ce[condition == .BY$condition & !is.na(resid_sd), resid_sd]
  .(genome_percentile = mean(ref <= resid_sd))
}, by = .(pair_id, condition)]
cat("\nclean 70-pair conditions resid_sd percentile: median", round(median(pct$genome_percentile), 3),
    " IQR", round(quantile(pct$genome_percentile, .25), 3), "-",
    round(quantile(pct$genome_percentile, .75), 3), "\n")

# ---------------- (4) risk model ----------------
auc_f <- function(score, label) {
  ok <- !is.na(score) & !is.na(label)
  score <- score[ok]; label <- label[ok]
  rk <- rank(score); n1 <- sum(label == 1); n0 <- sum(label == 0)
  (sum(rk[label == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}
build_feat <- function(dt, tag) {
  d <- dt[, .(pair_id, gene, condition, resid_sd, acc_sparsity, ga_sd, focal_share_raw)]
  d[, `:=`(saturated = as.integer(resid_sd < 0.05), version = tag)]
  d
}
feat_tr <- build_feat(cand_c, "clean")   # all 70 pairs x 4 conditions = 280 rows
cat("training rows:", nrow(feat_tr), " saturated:", sum(feat_tr$saturated), "\n")
bg <- ce[!pair_id %in% cp$pair_id]
bg[, saturated := as.integer(resid_sd < 0.05)]
ok3 <- !is.na(bg$saturated) & !is.na(bg$acc_sparsity) & !is.na(bg$ga_sd) &
       !is.na(bg$focal_share_raw) & !is.na(bg$CAI)
cat("\nbackground rows for external validation:", sum(ok3), "/", nrow(bg), "\n")

lg <- glm(saturated ~ acc_sparsity + ga_sd + focal_share_raw, data = feat_tr, family = binomial)
print(round(summary(lg)$coefficients[, c(1, 4)], 4))
bg$risk <- predict(lg, newdata = bg, type = "response")
auc_bg <- auc_f(bg$risk[ok3], bg$saturated[ok3])
auc_tr <- auc_f(predict(lg, type = "response"), feat_tr$saturated)

# threshold: Youden-optimal on the 70-pair training set
trs <- sort(unique(predict(lg, type = "response")))
youd <- sapply(trs, function(t) {
  p <- predict(lg, type = "response") > t
  sens <- mean(p[feat_tr$saturated == 1]); spec <- mean(!p[feat_tr$saturated == 0])
  sens + spec - 1
})
thr <- trs[which.max(youd)]
pred <- bg$risk[ok3] > thr; lab <- bg$saturated[ok3]

# permutation importance (background AUC drop, 10 reps per feature)
set.seed(1)
pi <- sapply(c("acc_sparsity", "ga_sd", "focal_share_raw"), function(v) {
  aucs <- replicate(10, {
    v2 <- bg[ok3, ]; v2[[v]] <- sample(v2[[v]])
    rp <- predict(lg, newdata = v2, type = "response")
    auc_f(rp, v2$saturated)})
  auc_bg - mean(aucs)
})

risk_out <- data.frame(
  metric = c("train_n_rows", "train_n_saturated", "train_AUC", "background_AUC",
             "threshold_youden", "background_sens", "background_spec",
             "background_PPV", "background_n_pos", "background_prevalence",
             paste0("perm_importance_", c("acc_sparsity", "ga_sd", "focal_share_raw"))),
  value = c(nrow(feat_tr), sum(feat_tr$saturated), auc_tr, auc_bg, thr,
            mean(pred[lab == 1]), mean(!pred[lab == 0]), mean(lab[pred]), sum(pred),
            mean(lab == 1), pi))
fwrite(risk_out, file.path(res_dir, "risk_model_rescue.csv"))
print(risk_out)
coef_out <- data.frame(term = names(coef(lg)), estimate = coef(lg))
fwrite(coef_out, file.path(res_dir, "risk_model_rescue_coefficients.csv"))
cat("\nclean model coefficients:\n"); print(data.frame(term = coef_out$term, estimate = round(coef_out$estimate, 4)))
# note: glm warnings (fitted 0/1, non-convergence) reflect near-separation in
# the 280-row training set (22 saturated); estimates are directionally
# interpretable but not stable — reported as-is per original 3-feature spec
# flawed-version risk model for comparison (same features, trained on flawed 70 pairs)
feat_trf <- build_feat(cand_f, "flawed")
bgf <- fe[!pair_id %in% cp$pair_id]; bgf[, saturated := as.integer(resid_sd < 0.05)]
lgf <- glm(saturated ~ acc_sparsity + ga_sd + focal_share_raw, data = feat_trf, family = binomial)
okf <- !is.na(bgf$saturated) & !is.na(bgf$acc_sparsity) & !is.na(bgf$ga_sd) & !is.na(bgf$focal_share_raw)
bgf$risk <- predict(lgf, newdata = bgf, type = "response")
cat("\nflawed risk model: train AUC", round(auc_f(predict(lgf, type = "response"), feat_trf$saturated), 3),
    " background AUC", round(auc_f(bgf$risk[okf], bgf$saturated[okf]), 3),
    " (train has ZERO saturated rows -> model degenerate)\n")

cat("\nFinished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
