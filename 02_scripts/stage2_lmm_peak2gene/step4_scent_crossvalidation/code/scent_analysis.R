# SCENT cross-validation of 70 LMM peak-gene pairs
#
# Data: 12 MM* donors from GSE200044 (true paired multiome beta cells, 22,619
#       cells). ATAC available as a FILTERED 500bp-bin matrix -> candidate peak
#       counts are approximated (see common/README): Tier-1 uses bins
#       overlapping the peak (+/-500bp, nearest-bin fallback <=2.5kb);
#       Tier-2 (SCENT-equivalent) uses the aggregated peak locus (peak +-25kb,
#       5kb tiles), same Poisson + bootstrap machinery as SCENT.
#
# Tier 1: native SCENT_algorithm (SCENT v1.0.1), binarized ATAC, built-in gates.
# Tier 2: SCENT-equivalent Poisson model. Phase A: full-model Wald p for all
#         pairs. Phase B: SCENT basic bootstrap p (R=500) only for pairs with
#         Wald p < 0.1 (the per-fit bootstrap at 22.6k cells is too costly for
#         all 70 pairs; estimator and p-value definition are unchanged).
# Supplement: NB glm with atac*sex*disease interaction (mirrors LMM interaction).
#
# NOTE: SCENT has no random effect; donor structure is only partially absorbed
# by sex/disease covariates (12 donors, 6 conditions). Interpret accordingly.

set.seed(42)
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({
  library(SCENT)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "/mnt/data/scATCA"
A_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene")
common_res <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation/_shared_inputs/results")
step_dir <- file.path(base_dir, "02_scripts/stage2_lmm_peak2gene/step4_scent_crossvalidation")
res_dir <- file.path(step_dir, "results")
fig_dir <- file.path(step_dir, "figures")
log_dir <- file.path(step_dir, "logs")
for (d in c(res_dir, fig_dir, log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(log_dir, "scent_analysis.log")
con <- file(log_file, open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  SCENT cross-validation (12-donor GSE200044 multiome)\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

meta <- read.csv(file.path(common_res, "cell_meta_12donor.csv"), stringsAsFactors = FALSE)
rna <- readRDS(file.path(common_res, "rna_counts_12donor.rds"))
pk <- readRDS(file.path(common_res, "peak_counts_candidate.rds"))
L25 <- readRDS(file.path(common_res, "locus25kb_counts.rds"))
cat("cells:", nrow(meta), " genes:", nrow(rna), " peaks:", nrow(pk), " loci:", nrow(L25), "\n")

pairs <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)[, c("gene", "peak", "pair_id")]
pairs <- pairs[pairs$gene %in% rownames(rna) & pairs$peak %in% rownames(pk), ]
cat("pairs to test:", nrow(pairs), "\n")

cell_meta <- data.frame(
  cell = meta$cell, celltype = "beta", donor = meta$donor,
  sex = factor(meta$sex, levels = c("F", "M")),
  disease = factor(meta$disease, levels = c("ND", "T2D")),
  age = meta$age, bmi = meta$bmi,
  log_nUMI = log(meta$nUMI), log_nFrags = log(meta$nFrags),
  stringsAsFactors = FALSE)

m3 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/model3_phase2.csv"),
  stringsAsFactors = FALSE)
p1 <- read.csv(file.path(base_dir,
  "02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv"),
  stringsAsFactors = FALSE)
p1_pool <- p1[p1$condition == "pooled", c("pair_id", "beta", "se", "pvalue")]
hits <- m3$pair_id[m3$interaction_p < 0.01]

# =====================================================================
# Tier 1: native SCENT on exact peak bins
# =====================================================================
cat("\n[INFO] Tier 1: native SCENT_algorithm on peak bins\n")
rna_sub <- as(rna[unique(pairs$gene), cell_meta$cell], "dgCMatrix")
pk_sub <- as(pk[unique(pairs$peak), cell_meta$cell], "dgCMatrix")

scent_obj <- CreateSCENTObj(
  rna = rna_sub, atac = pk_sub, meta.data = cell_meta,
  peak.info = pairs[, c("gene", "peak")],
  covariates = c("log_nUMI", "log_nFrags", "sex", "disease"),
  celltypes = "celltype")

t0 <- Sys.time()
scent_obj <- SCENT_algorithm(scent_obj, celltype = "beta", ncores = 12,
                             regr = "poisson", bin = TRUE)
cat("Tier 1 runtime:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
res1 <- scent_obj@SCENT.result
cat("Tier 1 pairs passing native gates:", nrow(res1), "\n")
if (nrow(res1) > 0) {
  res1$pair_id <- paste0(res1$peak, ":", res1$gene)
  write.csv(res1, file.path(res_dir, "SCENT_tier1_native_results.csv"), row.names = FALSE)
  print(res1)
}

# =====================================================================
# Tier 2: SCENT-equivalent (SCENT machinery) on peak loci +-25kb
# Fast implementation: SCENT's Poisson model + SCENT basic bootstrap p, but
# glm.fit on a precomputed model matrix and parallelism ACROSS pairs
# (the official SCENT_algorithm parallelizes within-pair bootstraps, which
# costs ~9 min/pair at n=22.6k cells; this rewrite keeps the identical
# estimator and p-value definition).
# Phase A: Wald p for every pair. Phase B: bootstrap (R=500) only where
# Wald p < 0.1.
# =====================================================================
cat("\n[INFO] Tier 2: SCENT-equivalent Poisson (Wald all; bootstrap Wald p<0.1)\n")
L_sub <- as(L25[unique(pairs$peak), cell_meta$cell], "dgCMatrix")

X_base <- model.matrix(~ sex + disease + log_nUMI + log_nFrags,
                       data = cell_meta)[, -1]

wald_atac <- function(y, a_bin) {
  df <- data.frame(y = y, X_base, atac = a_bin)
  f <- suppressWarnings(glm(y ~ ., data = df, family = poisson(),
                            control = list(maxit = 25)))
  s <- summary(f)$coefficients
  r <- if ("atac" %in% rownames(s)) s["atac", ] else rep(NA_real_, 4)
  c(beta = unname(r[1]), se = unname(r[2]))
}

boot_atac <- function(y, a_bin, R_boot = 500, seed = 1) {
  X <- cbind(X_base, atac = a_bin)
  n <- length(y)
  set.seed(seed)
  vapply(seq_len(R_boot), function(r) {
    idx <- sample.int(n, replace = TRUE)
    tryCatch(glm.fit(X[idx, , drop = FALSE], y[idx], family = poisson(),
                     control = list(maxit = 25))$coefficients["atac"],
             error = function(e) NA_real_)
  }, numeric(1))
}

t0 <- Sys.time()
res2_list <- parallel::mclapply(seq_len(nrow(pairs)), function(i) {
  y_all <- as.numeric(rna_sub[pairs$gene[i], ])
  a_all <- as.numeric(L_sub[pairs$peak[i], ])
  det_a <- mean(a_all > 0); det_m <- mean(y_all > 0)
  out <- data.frame(beta = NA, se = NA, p = NA, boot_basic_p = NA,
                    det_atac = det_a, det_expr = det_m, note = "ok")
  if (det_a > 0 && det_m > 0) {
    a_bin <- as.integer(a_all > 0)  # SCENT binarizes ATAC
    tryCatch({
      cf <- wald_atac(y_all, a_bin)
      out$beta <- cf["beta"]; out$se <- cf["se"]
      if (is.na(cf["se"]) || is.na(cf["beta"])) out$note <- "aliased fit"
      else {
        out$p <- 2 * pnorm(-abs(cf["beta"] / cf["se"]))
        if (out$p < 0.1) {
          boots <- boot_atac(y_all, a_bin, R_boot = 500, seed = 1000 + i)
          out$boot_basic_p <- basic_p(cf["beta"], boots)
        }
      }
    }, error = function(e) out$note <<- conditionMessage(e))
  } else {
    out$note <- "zero detection"
  }
  out$pair_id <- pairs$pair_id[i]
  out$gene <- pairs$gene[i]; out$locus <- pairs$peak[i]
  if (i %% 10 == 0) cat(sprintf("  Tier 2 progress: %d / %d (%.1f min)\n",
                                i, nrow(pairs), difftime(Sys.time(), t0, units = "mins")))
  out
}, mc.cores = 12)
res2 <- do.call(rbind, res2_list)
cat("Tier 2 runtime:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
cat("Tier 2 ok:", sum(res2$note == "ok"), " zero-detection:", sum(res2$note == "zero detection"), "\n")
write.csv(res2, file.path(res_dir, "SCENT_tier2_locus_results.csv"), row.names = FALSE)

# =====================================================================
# Supplement: NB glm with full interaction (mirrors LMM interaction term)
# =====================================================================
cat("\n[INFO] Supplement: NB interaction models on locus accessibility\n")
ext_list <- parallel::mclapply(seq_len(nrow(pairs)), function(i) {
  df <- data.frame(
    exprs = as.numeric(rna_sub[pairs$gene[i], ]),
    atac = as.numeric(L_sub[pairs$peak[i], ]) > 0,
    sex = cell_meta$sex, disease = cell_meta$disease,
    log_nUMI = cell_meta$log_nUMI, log_nFrags = cell_meta$log_nFrags)
  tryCatch({
    suppressWarnings(
      fit <- MASS::glm.nb(exprs ~ atac * sex * disease + log_nUMI + log_nFrags, data = df))
    s <- summary(fit)$coefficients
    getc <- function(nm) if (nm %in% rownames(s)) s[nm, ] else rep(NA_real_, 4)
    c1 <- getc("atacTRUE"); c2 <- getc("atacTRUE:sexM:diseaseT2D")
    data.frame(pair_id = pairs$pair_id[i], nb_beta = c1[1], nb_p = c1[4],
               nb_ixn_beta = c2[1], nb_ixn_p = c2[4])
  }, error = function(e) data.frame(pair_id = pairs$pair_id[i], nb_beta = NA,
             nb_p = NA, nb_ixn_beta = NA, nb_ixn_p = NA))
}, mc.cores = 12)
ext <- do.call(rbind, ext_list)
write.csv(ext, file.path(res_dir, "SCENT_nb_interaction_locus.csv"), row.names = FALSE)

# =====================================================================
# Comparison with LMM
# =====================================================================
cmp <- res2 %>%
  rename(scent_beta = beta, scent_se = se, scent_p = p) %>%
  left_join(m3, by = "pair_id") %>%
  left_join(p1_pool %>% rename(beta_lmm = beta, se_lmm = se),
            by = "pair_id")
write.csv(cmp, file.path(res_dir, "SCENT_tier2_vs_LMM.csv"), row.names = FALSE)

ext_cmp <- ext %>% left_join(m3[, c("pair_id", "interaction", "interaction_p")], by = "pair_id")

cat("\n---- Tier 2 SCENT-equivalent vs LMM (pooled real-RNA acc->expr) ----\n")
valid <- cmp[cmp$note == "ok" & !is.na(cmp$beta_lmm), ]
if (nrow(valid) > 0) {
cat("n with both Tier-2 and LMM pooled results:", nrow(valid), "\n")
sign_conc <- mean(sign(valid$scent_beta) == sign(valid$beta_lmm))
cat("sign concordance:", round(sign_conc, 3), "\n")
cat("corr(-log10 p):", round(suppressWarnings(
  cor(-log10(valid$scent_p + 1e-300), -log10(valid$pvalue + 1e-300))), 3), "\n")
cat("Tier-2 p<0.05:", sum(valid$scent_p < 0.05), " LMM pooled p<0.05:", sum(valid$pvalue < 0.05),
    " overlap:", sum(valid$scent_p < 0.05 & valid$pvalue < 0.05), "\n")
cat("pairs entering bootstrap (Wald p<0.1):", sum(!is.na(valid$boot_basic_p)), "\n")
cat("Tier-2 boot p<0.05:", sum(valid$boot_basic_p < 0.05, na.rm = TRUE),
    " overlap with LMM:", sum(valid$boot_basic_p < 0.05 & valid$pvalue < 0.05, na.rm = TRUE), "\n")
cmp$is_hit <- cmp$pair_id %in% hits
cat("interaction hits with Tier-2 results:", sum(cmp$is_hit & cmp$note == "ok"), "/",
    sum(cmp$is_hit), "\n")
cat("hits significant in Tier-2 (p<0.05):",
    sum(cmp$is_hit & cmp$note == "ok" & cmp$scent_p < 0.05, na.rm = TRUE), "\n")
} else {
  cat("WARNING: no valid Tier-2 results to compare\n")
}

cat("\n---- NB interaction supplement vs LMM interaction ----\n")
ixn <- ext_cmp[!is.na(ext_cmp$nb_ixn_beta) & !is.na(ext_cmp$interaction), ]
cat("n:", nrow(ixn), " sign concordance:",
    round(mean(sign(ixn$nb_ixn_beta) == sign(ixn$interaction)), 3), "\n")
write.csv(ext_cmp, file.path(res_dir, "SCENT_nb_interaction_vs_LMM.csv"), row.names = FALSE)

# =====================================================================
# Figures
# =====================================================================
macaron <- c("#60A5FA", "#F472B6", "#A78BFA", "#FACC15")
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
          axis.text = element_text(color = "black"), axis.ticks = element_line(color = "black"))
}

p1 <- ggplot(cmp[cmp$note == "ok", ], aes(x = beta_lmm, y = scent_beta, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  scale_color_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "SCENT-equivalent (locus) vs LMM peak-to-gene effect",
       subtitle = "12-donor GSE200044 multiome, 22,619 beta cells; color: interaction hit (LMM)",
       x = "LMM pooled real-RNA beta (27 donors)",
       y = "SCENT Poisson locus coefficient (per-cell)") +
  theme_pub() + theme(legend.position = "none")

cmp$neglog_scent <- -log10(cmp$scent_p + 1e-300)
cmp$neglog_lmm <- -log10(cmp$pvalue + 1e-300)
p2 <- ggplot(cmp[cmp$note == "ok", ], aes(x = neglog_lmm, y = neglog_scent, color = is_hit)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = c("FALSE" = macaron[3], "TRUE" = macaron[4])) +
  labs(title = "Significance concordance (SCENT-equivalent vs LMM)",
       x = "-log10(LMM pooled p)", y = "-log10(SCENT locus p)") +
  theme_pub() + theme(legend.position = "none")

p3 <- ggplot(ext_cmp[!is.na(ext_cmp$nb_ixn_beta), ],
             aes(x = interaction, y = nb_ixn_beta, color = pair_id %in% hits)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  scale_color_manual(values = c("FALSE" = macaron[1], "TRUE" = macaron[2])) +
  labs(title = "Sex x disease interaction: NB (locus) vs LMM",
       x = "LMM interaction effect", y = "NB atac:sex:disease coefficient") +
  theme_pub() + theme(legend.position = "none")

ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_effect.pdf"), p1, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_effect.png"), p1, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_pvalue.pdf"), p2, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_tier2_vs_lmm_pvalue.png"), p2, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "scent_nb_interaction_vs_lmm.pdf"), p3, width = 7.5, height = 6.5)
ggsave(file.path(fig_dir, "scent_nb_interaction_vs_lmm.png"), p3, width = 7.5, height = 6.5, dpi = 300)

cat("\nFinished:", format(Sys.time()), "\n")
sink(type = "output"); sink(type = "message"); close(con)
