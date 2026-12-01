#!/usr/bin/env Rscript
# =====================================================================
# Step 4 (recomputed discovery layer): accessibility-as-outcome model
# ---------------------------------------------------------------------
# Replaces the GeneActivity-slope interaction (Model 3 phase 2) with a
# direct donor-level pseudobulk test on MEASURED accessibility:
#
#   logCPM(peak) ~ diabetes * sex + dataset + age + bmi   (per peak, 41 donors)
#
# Universe: the 56 unique peaks of the pre-registered 70 peak-gene pairs
# (step1 candidate_pairs.csv). Donors: the same 41 donors / 4 conditions
# (ND_F/ND_M/T2D_F/T2D_M) as the original analysis; pre-diabetic donors
# excluded, matching the original design.
#
# No GeneActivity, no expression proxy anywhere in this analysis.
# =====================================================================
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix)})

proj <- "/mnt/data/scATCA"
base <- file.path(proj, "02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc")
dir.create(file.path(base, "results"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(base, "logs"), showWarnings = FALSE, recursive = TRUE)
con <- file(file.path(base, "logs", "run.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("================================================\n")
cat("  Accessibility-as-outcome recomputation\n")
cat("  Started:", format(Sys.time()), "\n")
cat("================================================\n\n")

# ---- load ----
mc <- qread(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step0_integrated_metacell/results/metacell_beta_integrated_with_expr.qs"),
  use_alt_rep = FALSE, nthreads = 1)
counts <- mc$pb_atac            # peaks x metacells, raw counts
meta   <- mc$meta

cp <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv"),
  stringsAsFactors = FALSE)
peaks <- sort(unique(cp$peak))
stopifnot(all(peaks %in% rownames(counts)))
cat("peaks in universe:", length(peaks), "\n")

# ---- restrict to 4-condition donors ----
keep <- meta$condition %in% c("ND_F", "ND_M", "T2D_F", "T2D_M")
m <- meta[keep, ]
c_sub <- counts[peaks, rownames(m), drop = FALSE]
cat("metacells kept:", nrow(m), " donors:", length(unique(m$donor)), "\n")
print(table(m$condition, m$dataset))

# ---- donor-level pseudobulk: sum counts -> logCPM ----
donors <- unique(m$donor)
d_index <- match(m$donor, donors)          # metacell -> donor column
donor_counts <- vapply(seq_along(donors), function(j) {
  Matrix::rowSums(c_sub[, d_index == j, drop = FALSE])
}, numeric(length(peaks)))
dimnames(donor_counts) <- list(peaks, donors)
lib <- colSums(donor_counts)                # per-donor library size over universe peaks
cat("donor library sizes (min/median/max):",
    min(lib), median(lib), max(lib), "\n")

prior <- 0.5  # edgeR-style prior count on CPM scale, avoiding log(0)
logcpm <- log2(sweep(donor_counts + prior, 2, (lib + 2 * prior) / 1e6, FUN = "/"))

# donor-level design table
dm <- unique(m[, c("donor", "condition", "sex", "diabetes_status", "dataset", "age", "bmi")])
rownames(dm) <- dm$donor
dm <- dm[donors, ]
stopifnot(nrow(dm) == length(donors), all(complete.cases(dm[, c("age", "bmi")])))
dm$diabetes <- factor(dm$diabetes_status, levels = c("ND", "T2D"))
dm$sex      <- factor(dm$sex, levels = c("F", "M"))
dm$dataset  <- factor(dm$dataset)
cat("\ndonor design:\n"); print(table(dm$diabetes, dm$sex))
print(table(dm$diabetes, dm$dataset))

# ---- per-peak lm ----
fit_peak <- function(pk) {
  y <- as.numeric(logcpm[pk, ])
  fit <- lm(y ~ diabetes * sex + dataset + age + bmi, data = dm)
  s <- summary(fit)$coefficients
  get <- function(nm) if (nm %in% rownames(s)) as.numeric(s[nm, c("Estimate", "Std. Error", "Pr(>|t|)")]) else c(NA, NA, NA)
  g_d <- get("diabetesT2D"); g_s <- get("sexM"); g_i <- get("diabetesT2D:sexM")
  data.frame(peak = pk,
             disease_beta = g_d[1], disease_se = g_d[2], disease_p = g_d[3],
             sex_beta = g_s[1], sex_se = g_s[2], sex_p = g_s[3],
             interact_beta = g_i[1], interact_se = g_i[2], interact_p = g_i[3])
}

res <- do.call(rbind, lapply(peaks, fit_peak))
res$disease_fdr <- p.adjust(res$disease_p, "BH")
res$sex_fdr     <- p.adjust(res$sex_p, "BH")
res$interact_fdr <- p.adjust(res$interact_p, "BH")

# attach gene annotation (pairs whose peak this is)
gene_map <- sapply(peaks, function(p) paste(unique(cp$gene[cp$peak == p]), collapse = ";"))
res$genes <- gene_map[res$peak]

res <- res[order(res$interact_p), ]
write.csv(res, file.path(base, "results", "accessibility_donor_pseudobulk_results.csv"), row.names = FALSE)

hits <- res[res$interact_fdr < 0.05, ]
write.csv(hits, file.path(base, "results", "interaction_hits_new.csv"), row.names = FALSE)

cat("\n=== RESULTS ===\n")
cat("interaction FDR<0.05:", nrow(hits), "peaks\n")
print(hits[, c("peak", "genes", "interact_beta", "interact_p", "interact_fdr")])
cat("\ndisease main FDR<0.05:", sum(res$disease_fdr < 0.05), "\n")
cat("sex main FDR<0.05:", sum(res$sex_fdr < 0.05), "\n")

# ---- comparison with the old GeneActivity-based 19 hits ----
old <- read.csv(file.path(proj,
  "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"),
  stringsAsFactors = FALSE)
cat("\nold GA-based hits:", nrow(old), "\n")
new_genes <- unique(unlist(strsplit(hits$genes, ";")))
old_genes <- unique(old$gene)
cat("overlap genes:", length(intersect(new_genes, old_genes)), "/ old", length(old_genes), "/ new", length(new_genes), "\n")
cmp <- data.frame(
  gene = sort(union(old_genes, new_genes)),
  in_old = sort(union(old_genes, new_genes)) %in% old_genes,
  in_new = sort(union(old_genes, new_genes)) %in% new_genes)
write.csv(cmp, file.path(base, "results", "old_vs_new_hit_comparison.csv"), row.names = FALSE)
print(cmp)

cat("\nDONE:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(con)
