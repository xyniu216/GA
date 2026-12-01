#!/usr/bin/env Rscript
# Calibration assessment + L3 recalibration demo for the frozen v2 RF risk model.
# Inputs: per-row scored external validations (L3 GSE194401 donor grain; L5 nPOD T1D).
# Outputs: calibration_external.csv, calibration_bins.csv, l3_recalibration_demo.csv
suppressPackageStartupMessages(library(data.table))
BASE <- "/mnt/f/云服务器/scATCA/02_scripts/v2_risk_model_search"
OUT <- file.path(BASE, "results")

logit <- function(p) { p <- pmin(pmax(p, 1e-9), 1 - 1e-9); log(p / (1 - p)) }
cal_intercept <- function(y, lp) {   # slope fixed at 1: sum(y) = sum(plogis(lp + a))
  uniroot(function(a) sum(plogis(lp + a)) - sum(y), c(-30, 30))$root
}
cal_slope_intercept <- function(y, lp) {  # free 2-param logistic on lp
  fit <- glm(y ~ lp, family = binomial())
  c(int_free = unname(coef(fit)[1]), slope = unname(coef(fit)[2]))
}
brier <- function(y, p) mean((y - p)^2)
bins_table <- function(y, p, name, nbins = 10) {
  q <- cut(p, quantile(p, seq(0, 1, length.out = nbins + 1)), include.lowest = TRUE)
  dt <- data.table(bin = q, pred = p, obs = y)
  dt[, .(n = .N, mean_pred = mean(pred), obs_rate = mean(obs)), by = bin][, dataset := name][]
}

rows <- list(); bins <- list()
specs <- list(
  L3_GSE194401_donor = list(path = file.path(BASE, "L3_external/results/gse194401_donor_census_scored.csv"),
                            pcol = "pred", ycol = "saturated"),
  L5_nPOD_T1D        = list(path = file.path(BASE, "L5_external/results/l5_scored.csv"),
                            pcol = "score", ycol = "saturated"))
for (name in names(specs)) {
  s <- specs[[name]]
  df <- fread(s$path, select = c(s$pcol, s$ycol))
  df <- df[complete.cases(df)]
  p <- df[[s$pcol]]; y <- as.numeric(df[[s$ycol]])
  lp <- logit(p)
  ci <- cal_intercept(y, lp)
  cs <- cal_slope_intercept(y, lp)
  rows[[name]] <- data.frame(dataset = name, n = length(y), n_pos = sum(y),
                             prevalence = mean(y), mean_score = mean(p),
                             brier = brier(y, p), cal_intercept = ci,
                             cal_slope = cs["slope"], cal_int_free = cs["int_free"])
  bins[[name]] <- bins_table(y, p, name)
  cat(name, "n=", length(y), "prev=", round(mean(y), 4), "brier=", round(brier(y, p), 4),
      "cal_int=", round(ci, 3), "cal_slope=", round(cs["slope"], 3), "\n")
}
write.csv(do.call(rbind, rows), file.path(OUT, "calibration_external.csv"), row.names = FALSE)
write.csv(do.call(rbind, bins), file.path(OUT, "calibration_bins.csv"), row.names = FALSE)

# ---- L3 recalibration demo: intercept correction to observed prevalence ----
df <- fread(specs$L3_GSE194401_donor$path, select = c("pred", "saturated"))
df <- df[complete.cases(df)]
p <- df$pred; y <- as.numeric(df$saturated); lp <- logit(p)
delta <- cal_intercept(y, lp)
p_rec <- plogis(lp + delta)
demo <- data.frame(
  stage = c("before_recalibration", "after_intercept_only"),
  brier = c(brier(y, p), brier(y, p_rec)),
  mean_pred = c(mean(p), mean(p_rec)),
  prevalence = c(mean(y), mean(y)),
  cal_intercept = c(delta, 0),
  note = c("raw frozen-model scores", "logit(p)+delta; delta solved to match L3 prevalence"))
write.csv(demo, file.path(OUT, "l3_recalibration_demo.csv"), row.names = FALSE)
cat("L3 recalibration: brier", round(brier(y, p), 4), "->", round(brier(y, p_rec), 4),
    "; delta =", round(delta, 4), "; mean_pred", round(mean(p), 4), "->",
    round(mean(p_rec), 4), "vs prevalence", round(mean(y), 4), "\nDONE\n")
