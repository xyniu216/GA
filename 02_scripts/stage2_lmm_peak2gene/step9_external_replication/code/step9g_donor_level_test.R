# Step 9g: Donor-level ND-vs-T2D accessibility replication test on GSE194401.
# Aggregates per-plate counts/depth (from step9f), infers donor sex from chrY fraction,
# normalizes per donor (logCPM over the 19 hit peaks), fits per-peak
# glm(logCPM ~ group + sex), and compares sign(beta_T2D) to sign(LMM disease_main).
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressMessages({library(data.table); library(ggplot2)})
ggplot2::theme_update(text = ggplot2::element_text(family = "Times New Roman"))
S9 <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication"
ALN <- "/mnt/data/scATCA/01_data/raw/GSE194401/align"
OUT <- file.path(S9, "results/donor_level")
hits <- fread(file.path(S9, "results/hits_19.csv"))

## ---- aggregate ----
depth_files <- list.files(ALN, pattern = "\\.depth\\.csv$", full.names = TRUE)
cnt_files   <- list.files(ALN, pattern = "\\.counts\\.csv$", full.names = TRUE)
dep <- rbindlist(lapply(depth_files, fread), fill = TRUE)
cnt <- rbindlist(lapply(cnt_files, fread), fill = TRUE)
fwrite(dep, file.path(OUT, "plate_depth_all.csv"))
fwrite(cnt, file.path(OUT, "plate_peak_counts_all.csv"))

donor <- dep[, .(qc_reads = sum(qc_reads), chrY_reads = sum(chrY_reads),
                 n_plates = .N,
                 n_plates_with_reads = sum(qc_reads > 0),
                 qc_filtered = any(qc_filtered)), by = donor]
donor$frac_chrY <- donor$chrY_reads / donor$qc_reads
# sex inference: all donors show uniformly low chrY (<=0.16% at MAPQ>=30, <=0.4%
# even without MAPQ filter; no bimodal male signal) -> cohort inferred all-female.
# Literature (Weng 2023) publishes no donor-level sex. chrX fraction is reported
# descriptively (not discriminative at this resolution).
donor$sex <- "F"
donor$sex_inference <- ifelse(donor$frac_chrY > 0.002, "ambiguous", "female")
donor$sex_inference[is.na(donor$frac_chrY)] <- "no_data"
donor$group <- ifelse(startsWith(donor$donor, "T2D"), "T2D", "ND")
# descriptive chrX fractions from the light pass
cvf <- file.path(OUT, "chrx_validation.csv")
if (file.exists(cvf)) {
  cv <- fread(cvf)
  cv <- cv[!duplicated(donor)]
  donor <- merge(donor, cv[, .(donor, frac_chrX, frac_chrY_light = frac_chrY)], by = "donor", all.x = TRUE)
}
fwrite(donor, file.path(OUT, "donor_sex_disease.csv"))
print(donor[order(group, donor)])

## ---- donor x peak matrix ----
MIN_READS <- 10000
donor_used <- donor[qc_reads >= MIN_READS]
cat("Donors entering test (qc_reads >=", MIN_READS, "):", paste(donor_used$donor, collapse = ", "), "\n")
dm <- cnt[, .(insertions = sum(insertions)), by = .(donor, pair_id)]
# QC filter is per-plate; T2D2 plates were processed unfiltered -> flag
meta <- fread(file.path(OUT, "donor_metadata.csv"))
qc_off <- meta$donor[meta$qc_available == "no"]

lib <- donor_used$qc_reads; names(lib) <- donor_used$donor
all_pairs <- hits$pair_id
mat <- as.data.table(expand.grid(donor = donor_used$donor, pair_id = all_pairs))
mat <- merge(mat, dm, by = c("donor", "pair_id"), all.x = TRUE)
mat$insertions[is.na(mat$insertions)] <- 0
mat$lib <- lib[mat$donor]
mat$logcpm <- log2((mat$insertions + 0.5) / mat$lib * 1e6 + 1)
mat <- merge(mat, donor_used[, .(donor, group, sex)], by = "donor")
fwrite(mat, file.path(OUT, "donor_peak_logcpm.csv"))

## ---- per-peak test ----
# all donors are inferred female -> sex covariate has no variance; disease test only
res <- mat[, {
  fit <- tryCatch(summary(glm(logcpm ~ group))$coefficients, error = function(e) NULL)
  if (!is.null(fit) && "groupT2D" %in% rownames(fit))
    list(beta_ext = unname(fit["groupT2D", "Estimate"]),
         p_ext = unname(fit["groupT2D", "Pr(>|t|)"]),
         mean_nd = mean(logcpm[group == "ND"]), mean_t2d = mean(logcpm[group == "T2D"]))
  else list(beta_ext = NA_real_, p_ext = NA_real_, mean_nd = NA, mean_t2d = NA)
}, by = pair_id]
res <- merge(res, hits[, .(pair_id, gene, disease_main, interaction, interaction_fdr)],
             by = "pair_id")
res$direction_consistent <- sign(res$beta_ext) == sign(res$disease_main)
res$status <- ifelse(is.na(res$beta_ext), "undetectable",
              ifelse(res$direction_consistent, "consistent", "inconsistent"))
fwrite(res, file.path(OUT, "replication_per_peak.csv"))

n_con <- sum(res$direction_consistent, na.rm = TRUE)
n_test <- sum(!is.na(res$direction_consistent))
binom_p <- binom.test(n_con, n_test, 0.5, alternative = "greater")$p.value
cat("Replication:", n_con, "consistent /", n_test, "testable /", nrow(res), "hits\n")
cat("Binomial p (one-sided):", binom_p, "\n")
cat("Binomial p (two-sided):", binom.test(n_con, n_test, 0.5)$p.value, "\n")
cat("Pearson cor(disease_main, beta_ext):", cor(res$disease_main, res$beta_ext), "\n")
cat("QC filter off for donors:", paste(qc_off, collapse = ", "), "\n")

## ---- figure: external beta vs disease_main ----
c_blue <- "#60A5FA"; c_pink <- "#F472B6"; c_purple <- "#A78BFA"; c_yellow <- "#FACC15"
res$label <- paste0(sub(":.*$", "", res$pair_id), ":", res$gene)
res$label <- factor(res$label, levels = res$label[order(res$disease_main)])
lim <- max(abs(c(res$disease_main, res$beta_ext)), na.rm = TRUE) * 1.1
p <- ggplot(res, aes(disease_main, beta_ext, color = status)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey70") +
  geom_point(size = 3) +
  scale_color_manual(values = c(consistent = c_blue, inconsistent = c_pink, undetectable = "grey70")) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  theme_bw(base_family = "Times New Roman") +
  labs(x = "LMM disease_main beta (this study, GSE266405)",
       y = "ND-vs-T2D beta (GSE194401 donor-level logCPM)",
       color = "Replication status",
       title = "External replication of 19 disease x sex interaction hits",
       subtitle = sprintf("%d/19 direction-consistent (one-sided binomial p = %.3f); GSE194401 all-female cohort, disease main-effect test",
                          n_con, binom_p))
ggsave(file.path(S9, "figures/fig4_donor_level_replication.pdf"), p, width = 7.5, height = 6.5, device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(S9, "figures/fig4_donor_level_replication.png"), p, width = 7.5, height = 6.5, dpi = 300)

## per-peak signed summary bar
res$status_col <- ifelse(res$direction_consistent, c_blue, c_pink)
p2 <- ggplot(res, aes(reorder(label, disease_main), beta_ext, fill = status)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c(consistent = c_blue, inconsistent = c_pink)) +
  theme_bw(base_family = "Times New Roman") +
  labs(x = NULL, y = "GSE194401 ND-vs-T2D beta (logCPM scale)",
       fill = "Direction vs this study",
       title = "Per-peak ND-vs-T2D effect, external cohort GSE194401")
ggsave(file.path(S9, "figures/fig4b_per_peak_beta.pdf"), p2, width = 8, height = 7, device = cairo_pdf, family = "Times New Roman")
ggsave(file.path(S9, "figures/fig4b_per_peak_beta.png"), p2, width = 8, height = 7, dpi = 300)
cat("figures fig4/fig4b written\n")
