#!/usr/bin/env Rscript
# =============================================================================
# v2 GA rescue census — Step 5: sensitivity scan (BIB submission supplement)
#
# Three parameter dimensions, all on the CLEAN donor-level quantification:
#   A. resid_sd threshold: 0.02 / 0.05 / 0.10 (re-threshold stored census)
#   B. GA window size: gene body +/- 2k / 50k / 100k / 200k (rebuild GA, re-run census)
#   C. GA peak weighting: uniform (baseline) vs exp(-d/5kb) distance-to-TSS decay
#      (ArchR-style), window fixed at baseline +/-2kb
#
# Reports per variant: genome-wide near-saturation rate (Wilson 95% CI),
# per-condition rates, and near-saturation survival of the 19 legacy GA hits
# and the 70-pair candidate set.
# Baseline validation: window=2kb uniform must reproduce rescue_census_full_clean.
# =============================================================================
.libPaths(c(file.path(Sys.getenv("HOME"), "Rlib_local"), .libPaths()))
suppressPackageStartupMessages({library(qs); library(Matrix); library(GenomicRanges); library(data.table)})

proj <- "/mnt/f/云服务器/scATCA"
base <- file.path(proj, "02_scripts/v2_ga_rescue_census")
res_dir <- file.path(base, "results")
log_con <- file(file.path(base, "logs", "05_sensitivity_scan.log"), open = "wt")
sink(log_con, type = "output"); sink(log_con, type = "message")
cat("Step 5 sensitivity scan started:", format(Sys.time()), "\n")

set.seed(42)

# ---- shared inputs ----
idx <- qread(file.path(res_dir, "pair_donor_index.qs"), nthreads = 2)
pairs <- idx$pairs; dm <- idx$dm; tss <- idx$tss; conds <- idx$main_conds
P <- nrow(pairs)
hits <- read.csv(file.path(proj, "02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"),
                 stringsAsFactors = FALSE)
hit_pairs <- intersect(hits$pair_id, pairs$pair_id)
cand70 <- read.delim(file.path(proj, "02_scripts/v2_risk_model_search/results/data/candidate_pairs70.tsv"),
                     stringsAsFactors = FALSE)$pair_id
cat("hit pairs in census universe:", length(hit_pairs), "/", nrow(hits), "\n")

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
      s2 <- sat & ce$condition == cd
      n2 <- sum(ce$condition == cd)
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

# ---- slim vectorized census (resid_sd/r2 only; features not needed) ----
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

# =========================================================================
# Part A: threshold scan on stored baseline census
# =========================================================================
cat("\n[A] threshold scan on stored clean census\n")
ce0 <- qread(file.path(res_dir, "rescue_census_full_clean.qs"), nthreads = 4)
ce0 <- ce0[, c("pair_id", "condition", "r2", "resid_sd")]
tabA <- summarise_census(ce0, "baseline_window2kb_uniform")
survA <- survival(ce0, "baseline_window2kb_uniform")

# =========================================================================
# Part B/C: rebuild GA variants
# =========================================================================
cat("\n[BC] loading matrices for GA rebuilds\n")
dc <- qread(file.path(res_dir, "donor_matrices_clean.qs"), nthreads = 4)
acc <- dc$acc                      # 120,363 x 41 logCPM (window-independent)
pg <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/peaks_gr_gene_regions.qs"), nthreads = 2)
gr <- pg$gene_regions
gr_c <- gr                      # ALL 55,685 genes: logCPM lib = colSums over full GA matrix
cat("all genes:", length(gr_c), "\n")
mc <- qread(file.path(proj, "02_scripts/v1_accessibility_layer/results/donor_peak_pseudobulk_counts.qs"), nthreads = 4)
cc <- mc$counts; cons <- mc$consensus
cc <- cc[, colnames(cc) %in% dm$donor]
dm <- dm[match(colnames(cc), dm$donor), ]
stopifnot(identical(dm$donor, colnames(cc)))
cat("clean counts:", nrow(cc), "peaks x", ncol(cc), "donors\n")

logcpm_ga <- function(counts) {   # EXACT 01 convention: lib = colSums of the GA count matrix
  lib <- Matrix::colSums(counts)
  x <- as.matrix(counts)
  log2(sweep(x + 0.5, 2, (lib + 1) / 1e6, `/`))
}

build_A_val <- function(peaks_gr, grl, values = NULL) {
  # values: optional numeric per overlap (weights); NULL -> uniform 1
  # S4-free: extract plain coordinates (accessors verified working; unlist/
  # resize/findOverlaps on synced GRanges require unavailable Seqinfo pkg)
  unl <- unlist(grl)
  gene_of <- rep(names(grl), lengths(grl))
  ol <- findOverlaps(peaks_gr, unl)
  x <- if (is.null(values)) rep(1, length(ol)) else values
  sparseMatrix(i = match(gene_of[subjectHits(ol)], names(grl)),
               j = queryHits(ol), x = x,
               dims = c(length(grl), length(peaks_gr)),
               dimnames = list(names(grl), NULL))
}

# S4-free overlap: data.table non-equi join on plain coordinates, chunked by chr
build_A_dt <- function(pk, gr_df, genes, values_fun = NULL) {
  # pk: data.frame(chr, s, e); gr_df: data.frame(gene, chr, s, e) (reduced ranges)
  setDT(pk); if (!".pidx" %in% names(pk)) pk[, .pidx := .I]
  setDT(gr_df); setkey(gr_df, chr, s, e)
  ii <- vector("list", 0); jj <- vector("list", 0); xx <- vector("list", 0)
  for (chrom in intersect(unique(pk$chr), unique(gr_df$chr))) {
    ol <- foverlaps(pk[chr == chrom], gr_df[chr == chrom],
                    by.x = c("chr", "s", "e"), by.y = c("chr", "s", "e"),
                    type = "any", nomatch = NULL)
    if (nrow(ol) == 0) next
    ii[[length(ii) + 1]] <- match(ol$gene, genes)
    jj[[length(jj) + 1]] <- ol$.pidx
    xx[[length(xx) + 1]] <- if (is.null(values_fun)) rep(1, nrow(ol)) else values_fun(ol)
    cat("    chr", chrom, "overlaps:", nrow(ol), "\n")
  }
  sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx),
               dims = c(length(genes), nrow(pk)),
               dimnames = list(genes, NULL))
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

extend_ranges <- function(gr_df, delta) {
  gr_df$s <- pmax(gr_df$s - delta, 1L)
  gr_df$e <- gr_df$e + delta
  gr_df
}

# per-gene interval merge (IRanges::reduce semantics, overlapping/touching)
reduce_dt <- function(dt) {
  setDT(dt); setorder(dt, gene, chr, s, e)
  dt[, emax := cummax(e), by = .(gene, chr)]
  dt[, prev := shift(emax, fill = -1L), by = .(gene, chr)]
  dt[, grp := cumsum(s > prev), by = .(gene, chr)]
  dt[, .(s = min(s), e = max(e)), by = .(gene, chr, grp)][, grp := NULL]
}

# plain coordinate frames (S4-free; functions defined above)
pk_df <- data.frame(chr = as.character(seqnames(cons)), s = start(cons), e = end(cons))
gr_df <- gr_to_df(gr_c)
cgenes <- names(gr_c)
cat("gr_df ranges:", nrow(gr_df), "\n")

run_variant <- function(A, tag) {
  ga_counts <- A %*% cc
  ga <- logcpm_ga(ga_counts)
  rownames(ga) <- rownames(ga_counts)
  ce <- census_slim(acc, ga, tag)
  qsave(ce, file.path(res_dir, paste0("sensitivity_census_", tag, ".qs")), nthreads = 4)
  list(ce = ce, tab = summarise_census(ce, tag), surv = survival(ce, tag))
}

tabs <- list(tabA); survs <- list(survA)

# ---- B: window scan ----
for (w in c(2000L, 50000L, 100000L, 200000L)) {
  tag <- paste0("window", w / 1000, "kb_uniform")
  cat("\n[B] window variant:", tag, "\n")
  gr_w <- reduce_dt(extend_ranges(copy(gr_df), as.integer(w - 2000L)))
  A <- build_A_dt(pk_df, gr_w, cgenes)
  r <- run_variant(A, tag)
  if (w == 2000L) {   # baseline validation against stored census
    m2 <- match(paste(ce0$pair_id, ce0$condition), paste(r$ce$pair_id, r$ce$condition))
    d <- abs(ce0$resid_sd - r$ce$resid_sd[m2])
    cat("baseline validation max|d resid_sd| =", max(d, na.rm = TRUE), "\n")
  }
  tabs[[length(tabs) + 1]] <- r$tab; survs[[length(survs) + 1]] <- r$surv
  rm(gr_w, A, r); gc()
}

# ---- C: weight scan (window +/-2kb, exp decay from TSS) ----
cat("\n[C] weight variant: window2kb_expdecay5kb\n")
# TSS for ALL genes, pipeline convention: strand-aware, first reduced range,
# undo the +/-2kb extension (tss_of in 01_build_ga_donor_matrices.R)
setorder(gr_df, gene, s, e)
tss_df <- gr_df[, .SD[1], by = gene]
tss_all <- ifelse(tss_df$strand == "+", tss_df$s + 2000, tss_df$e - 2000)
names(tss_all) <- tss_df$gene
pk_mid <- (pk_df$s + pk_df$e) / 2
wfun <- function(ol) exp(-abs(pk_mid[ol$.pidx] - tss_all[ol$gene]) / 5000)
A_w <- build_A_dt(pk_df, gr_df, cgenes, values_fun = wfun)
r <- run_variant(A_w, "window2kb_expdecay5kb")
tabs[[length(tabs) + 1]] <- r$tab; survs[[length(survs) + 1]] <- r$surv

# ---- write out ----
tab_all <- do.call(rbind, tabs)
surv_all <- do.call(rbind, survs)
write.csv(tab_all, file.path(res_dir, "sensitivity_rates.csv"), row.names = FALSE)
write.csv(surv_all, file.path(res_dir, "sensitivity_hits_survival.csv"), row.names = FALSE)
cat("\nwrote sensitivity_rates.csv (", nrow(tab_all), "rows ) and sensitivity_hits_survival.csv (",
    nrow(surv_all), "rows )\n")
cat("Finished:", format(Sys.time()), "\n")
sink(type = "message"); sink(type = "output"); close(log_con)
