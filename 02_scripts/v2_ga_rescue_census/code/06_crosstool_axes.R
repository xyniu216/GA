#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 6: cross-tool expression-axis conventions
#
# Replicates, on the SAME donor-level clean counts and the SAME 120,363
# peak-gene pairs x 4 conditions census, the expression-axis construction of
# mainstream peak-gene toolchains:
#   D1. Signac GeneActivity convention: gene body + 2 kb upstream of TSS
#       (strand-aware, extend.upstream = 2000, extend.downstream = 0),
#       uniform counts, logCPM prior 0.5 (same normalization as pipeline).
#   (ArchR-style exp-decay weighting is covered by step 5 part C.)
# Output: sensitivity_census_signacGA.qs + appended rows in
# sensitivity_rates.csv / sensitivity_hits_survival.csv (variant "signacGA").
# =============================================================================
.libPaths(c(file.path(Sys.getenv("HOME"), "Rlib_local"), .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges); library(data.table)})

proj <- "/mnt/f/云服务器/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results")
log_con <- file(file.path(base, "logs", "06_crosstool_axes.log"), open = "wt")
sink(log_con, type = "output"); sink(log_con, type = "message")
cat("Step 6 cross-tool axes started:", format(Sys.time()), "\n")

idx <- qread(file.path(res_dir, "pair_donor_index.qs"), nthreads = 2)
pairs <- idx$pairs; dm <- idx$dm; tss <- idx$tss; conds <- idx$main_conds
hits <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"),
                 stringsAsFactors = FALSE)
hit_pairs <- intersect(hits$pair_id, pairs$pair_id)
cand70 <- read.delim(file.path(proj, "02_scripts/v2_risk_model_search/results/data/candidate_pairs70.tsv"),
                     stringsAsFactors = FALSE)$pair_id

rate_ci <- function(k, n) {
  pt <- suppressWarnings(prop.test(k, n))
  c(rate = k / n, lo = unname(pt$conf.int[1]), hi = unname(pt$conf.int[2]))
}
summarise_census <- function(ce, variant, thresholds = c(0.02, 0.05, 0.10)) {
  rows <- list()
  for (t in thresholds) {
    sat <- !is.na(ce$resid_sd) & ce$resid_sd < t
    r <- rate_ci(sum(sat), nrow(ce))
    strict <- sat & !is.na(ce$r2) & ce$r2 > 0.9
    rs <- rate_ci(sum(strict), nrow(ce))
    rows[[length(rows) + 1]] <- data.frame(
      variant = variant, threshold = t, scope = "genomewide", condition = "ALL",
      n = nrow(ce), n_sat = sum(sat), rate = r["rate"], ci_lo = r["lo"], ci_hi = r["hi"],
      n_strict = sum(strict), rate_strict = rs["rate"])
    for (cd in conds) {
      s2 <- sat & ce$condition == cd; n2 <- sum(ce$condition == cd)
      r2 <- rate_ci(sum(s2), n2)
      rows[[length(rows) + 1]] <- data.frame(
        variant = variant, threshold = t, scope = "genomewide", condition = cd,
        n = n2, n_sat = sum(s2), rate = r2["rate"], ci_lo = r2["lo"], ci_hi = r2["hi"],
        n_strict = NA, rate_strict = NA)
    }
  }
  do.call(rbind, rows)
}
survival <- function(ce, variant, thresholds = c(0.02, 0.05, 0.10)) {
  rows <- list()
  for (set_name in c("hits19", "cand70")) {
    plist <- if (set_name == "hits19") hit_pairs else cand70
    sub <- ce[ce$pair_id %in% plist, ]
    for (t in thresholds) {
      sat <- !is.na(sub$resid_sd) & sub$resid_sd < t
      rows[[length(rows) + 1]] <- data.frame(
        variant = variant, set = set_name, threshold = t,
        n_pairs = length(plist), n_rows = nrow(sub),
        n_sat_rows = sum(sat), share_sat_rows = mean(sat),
        n_pairs_any_sat = length(unique(sub$pair_id[sat])))
    }
  }
  do.call(rbind, rows)
}
census_slim <- function(acc, ga, tag) {
  gidx <- match(pairs$gene, rownames(ga))
  out <- vector("list", length(conds))
  for (ci in seq_along(conds)) {
    ii <- which(dm$condition == conds[ci]); n <- length(ii)
    X <- acc[, ii, drop = FALSE]
    Y <- ga[gidx, ii, drop = FALSE]
    mx <- rowMeans(X); my <- rowMeans(Y)
    dx <- X - mx; dy <- Y - my
    sxx <- rowSums(dx * dx); sst <- rowSums(dy * dy); sxy <- rowSums(dx * dy)
    ok <- sxx > 1e-12
    slope <- ifelse(ok, sxy / sxx, NA_real_)
    sse <- ifelse(ok, pmax(sst - slope * sxy, 0), NA_real_)
    out[[ci]] <- data.frame(
      pair_id = pairs$pair_id, condition = conds[ci],
      r2 = ifelse(ok & sst > 0, 1 - sse / sst, NA_real_),
      resid_sd = sqrt(sse / (n - 2)))
    cat("  ", tag, conds[ci], "done\n")
  }
  do.call(rbind, out)
}
gr_to_df <- function(grl) {
  out <- vector("list", length(grl))
  for (i in seq_along(grl)) {
    r <- grl[[i]]
    out[[i]] <- data.frame(gene = names(grl)[i],
                           chr = as.character(seqnames(r)),
                           s = start(r), e = end(r),
                           strand = as.character(strand(r))[1])
  }
  rbindlist(out)
}
reduce_dt <- function(dt) {
  setDT(dt); setorder(dt, gene, chr, s, e)
  dt[, emax := cummax(e), by = .(gene, chr)]
  dt[, prev := shift(emax, fill = -1L), by = .(gene, chr)]
  dt[, grp := cumsum(s > prev), by = .(gene, chr)]
  dt[, .(s = min(s), e = max(e)), by = .(gene, chr, grp)][, grp := NULL]
}
build_A_dt <- function(pk, gr_df, genes) {
  setDT(pk); if (!".pidx" %in% names(pk)) pk[, .pidx := .I]
  setDT(gr_df); setkey(gr_df, chr, s, e)
  ii <- vector("list", 0); jj <- vector("list", 0)
  for (chrom in intersect(unique(pk$chr), unique(gr_df$chr))) {
    ol <- foverlaps(pk[chr == chrom], gr_df[chr == chrom],
                    by.x = c("chr", "s", "e"), by.y = c("chr", "s", "e"),
                    type = "any", nomatch = NULL)
    if (nrow(ol) == 0) next
    ii[[length(ii) + 1]] <- match(ol$gene, genes)
    jj[[length(jj) + 1]] <- ol$.pidx
    cat("    chr", chrom, "overlaps:", nrow(ol), "\n")
  }
  sparseMatrix(i = unlist(ii), j = unlist(jj), x = 1,
               dims = c(length(genes), nrow(pk)),
               dimnames = list(genes, NULL))
}
logcpm_ga <- function(counts) {
  lib <- Matrix::colSums(counts)
  x <- as.matrix(counts)
  log2(sweep(x + 0.5, 2, (lib + 1) / 1e6, `/`))
}

# ---- data ----
dc <- qread(file.path(res_dir, "donor_matrices_clean.qs"), nthreads = 4)
acc <- dc$acc
pg <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/peaks_gr_gene_regions.qs"), nthreads = 2)
gr <- pg$gene_regions
gr_c <- gr                      # ALL genes: logCPM lib = colSums over full GA matrix
mc <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts.qs"), nthreads = 4)
cc <- mc$counts; cons <- mc$consensus
cc <- cc[, colnames(cc) %in% dm$donor]
dm <- dm[match(colnames(cc), dm$donor), ]
stopifnot(identical(dm$donor, colnames(cc)))
pk_df <- data.frame(chr = as.character(seqnames(cons)), s = start(cons), e = end(cons))
cgenes <- names(gr_c)

# ---- D1: Signac window = body + 2kb upstream of TSS (strand-aware) ----
cat("\n[D1] Signac GeneActivity window convention\n")
body_df <- gr_to_df(gr_c)            # gr is body +/- 2kb reduced; recover body
body_df[, s := s + 2000L]; body_df[, e := e - 2000L]
body_df <- body_df[e > s]
# biological TSS: + strand -> body start of 5' range; - strand -> body end of 5' range
tss_bio <- body_df[, .(tss = ifelse(strand[1] == "+", min(s), max(e))), by = gene]
tss_v <- tss_bio$tss; names(tss_v) <- tss_bio$gene
up <- body_df[, .(chr = chr[1], strand = strand[1],
                  s = as.integer(ifelse(strand[1] == "+", tss_v[gene[1]] - 2000, tss_v[gene[1]] + 1)),
                  e = as.integer(ifelse(strand[1] == "+", tss_v[gene[1]] - 1,    tss_v[gene[1]] + 2000))),
              by = gene]
up <- up[s >= 1 & e > s]
signac_df <- reduce_dt(rbind(body_df[, .(gene, chr, s, e)], up[, .(gene, chr, s, e)], fill = TRUE))
A_s <- build_A_dt(pk_df, signac_df, cgenes)
ga_counts <- A_s %*% cc
ga <- logcpm_ga(ga_counts); rownames(ga) <- rownames(ga_counts)
ce <- census_slim(acc, ga, "signacGA")
qsave(ce, file.path(res_dir, "sensitivity_census_signacGA.qs"), nthreads = 4)

tab <- summarise_census(ce, "signacGA")
surv <- survival(ce, "signacGA")

# append to step-5 outputs if present
f1 <- file.path(res_dir, "sensitivity_rates.csv")
f2 <- file.path(res_dir, "sensitivity_hits_survival.csv")
if (file.exists(f1)) tab <- rbind(read.csv(f1, stringsAsFactors = FALSE), tab)
if (file.exists(f2)) surv <- rbind(read.csv(f2, stringsAsFactors = FALSE), surv)
write.csv(tab, f1, row.names = FALSE)
write.csv(surv, f2, row.names = FALSE)
cat("wrote signacGA rows. Finished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(log_con)
