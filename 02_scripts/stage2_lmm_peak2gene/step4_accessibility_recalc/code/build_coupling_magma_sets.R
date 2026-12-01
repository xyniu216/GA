#!/usr/bin/env Rscript
# Coupling-specific T2D heritability enrichment (MAGMA competitive GSA)
# Key question: do genes of the real-RNA accessibility-expression COUPLED
# pairs carry T2D heritability beyond background, and is the enrichment
# independent of canonical beta/delta cell marker identity?
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
suppressPackageStartupMessages(library(data.table))

base <- "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step7_magma_celltyping"
res  <- file.path(base, "results")
out  <- "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/magma_coupling_sets"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

gloc <- fread("/mnt/data/scATCA/software/magma_pkg/build37/NCBI37.3.gene.loc", header = FALSE)
setnames(gloc, c("gid","chr","s","e","st","symbol"))
sym2gid <- gloc$gid; names(sym2gid) <- gloc$symbol

rna <- fread("/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step3_realRNA_27donor/results/phase1_realrna_27donor.csv")
pooled <- rna[condition == "pooled" & pvalue != "NA"]
coupled <- sort(unique(pooled[pvalue < 0.05]$gene))
strong  <- sort(unique(pooled[pvalue < 1e-5]$gene))
cp <- fread("/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step1_model_comparison/results/candidate_pairs.csv")
universe <- sort(unique(cp$gene))

beta_cur <- c("INS","IAPP","PDX1","MAFA","SLC30A8","DLK1","PPP1R1A","G6PC2","IGF2","ADCYAP1","SLC38A5","SYT13","RIMS2")
delta_cur <- c("SST","LEPR","HHEX","BCHE","LPL")

sets <- list(
  coupled49        = coupled,
  coupled_strong10 = strong,
  universe_pairs   = universe,
  coupled_minus_betaMarker  = setdiff(coupled, beta_cur),
  coupled_minus_betaDelta   = setdiff(coupled, union(beta_cur, delta_cur))
)
cat("set sizes:\n"); print(sapply(sets, length))
cat("coupled genes that ARE beta curated markers:", intersect(coupled, beta_cur), "\n")
cat("coupled genes that ARE delta curated markers:", intersect(coupled, delta_cur), "\n")

rec <- data.table()
for (nm in names(sets)) {
  gid <- sym2gid[sets[[nm]]]; gid <- gid[!is.na(gid)]
  rec <- rbind(rec, data.table(set = nm, gid = gid))
}
fwrite(rec, file.path(out, "coupling_sets.txt"), sep = "\t", col.names = FALSE)

# empirical null: 1000 random matched-size draws from the 1941-gene panel
panel <- pooled$gene  # the analyzed expression panel
emp <- data.table()
set.seed(42)
for (nm in c("coupled49", "coupled_strong10")) {
  k <- length(sets[[nm]])
  p_rand <- sapply(1:1000, function(i) {
    g <- sample(panel, k)
    gid <- sym2gid[g]; gid <- gid[!is.na(gid)]
    f <- file.path(out, sprintf("rand_%s_%d.txt", nm, i))
    fwrite(data.table(set = "R", gid = gid), f, sep = "\t", col.names = FALSE)
    f
  })
  # run MAGMA once per random set is too slow; instead accumulate sets in one file per batch of 100
  emp <- rbind(emp, data.table(set = nm, k = k, files = list(p_rand)))
}
# write batch files (100 sets each, unique set names)
batch_files <- c()
b_id <- 0
for (nm in c("coupled49", "coupled_strong10")) {
  fs <- emp[set == nm]$files[[1]]
  for (chunk in split(seq_along(fs), ceiling(seq_along(fs)/100))) {
    b_id <- b_id + 1
    recs <- data.table()
    for (j in chunk) {
      gid <- fread(fs[j], header = FALSE)$V2
      recs <- rbind(recs, data.table(set = paste0("R", j), gid = gid))
    }
    bf <- file.path(out, sprintf("batch_%d.txt", b_id))
    fwrite(recs, bf, sep = "\t", col.names = FALSE)
    batch_files <- c(batch_files, bf)
  }
}
fwrite(data.table(files = c(file.path(out, "coupling_sets.txt"), batch_files)),
       file.path(out, "set_files_manifest.csv"))
cat("wrote sets +", length(batch_files), "random batches\n")
