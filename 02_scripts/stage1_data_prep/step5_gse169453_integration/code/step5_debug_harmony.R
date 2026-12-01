# Test different RunHarmony calls on the debug object
set.seed(42)
library(Seurat)
library(Signac)
library(qs)
library(harmony)

base_dir <- "/mnt/data/scATCA"
step_dir <- file.path(base_dir, "02_scripts/stage1_data_prep/step5_gse169453_integration")
res_dir  <- file.path(step_dir, "results")
log_dir  <- file.path(step_dir, "logs")

con <- file(file.path(log_dir, "step5_debug_harmony.log"), open = "wt")
sink(con, type = "output"); sink(con, type = "message")

beta_merged <- qread(file.path(res_dir, "debug_beta_merged_preharmony.qs"), nthreads = 1)
cat("Loaded debug object, cells:", ncol(beta_merged), "\n")

# Test 1: default with project.dim=FALSE
cat("\n--- Test 1: RunHarmony with project.dim=FALSE ---\n")
tryCatch({
  obj1 <- RunHarmony(
    object = beta_merged,
    group.by.vars = "dataset",
    reduction.use = "lsi",
    reduction.save = "harmony1",
    dims.use = 2:30,
    project.dim = FALSE,
    verbose = FALSE
  )
  cat("Test 1 SUCCESS, harmony dims:", paste(dim(obj1[["harmony1"]]@cell.embeddings), collapse = " x "), "\n")
}, error = function(e) cat("Test 1 ERROR:", conditionMessage(e), "\n"))

# Test 2: default with project.dim=TRUE (default)
cat("\n--- Test 2: RunHarmony default ---\n")
tryCatch({
  obj2 <- RunHarmony(
    object = beta_merged,
    group.by.vars = "dataset",
    reduction.use = "lsi",
    reduction.save = "harmony2",
    dims.use = 2:30,
    verbose = FALSE
  )
  cat("Test 2 SUCCESS, harmony dims:", paste(dim(obj2[["harmony2"]]@cell.embeddings), collapse = " x "), "\n")
}, error = function(e) cat("Test 2 ERROR:", conditionMessage(e), "\n"))

# Test 3: RunHarmony.default directly on embeddings
cat("\n--- Test 3: RunHarmony.default on cell embeddings ---\n")
tryCatch({
  lsi_emb <- Embeddings(beta_merged, reduction = "lsi")[, 2:30]
  meta <- beta_merged@meta.data
  harmony_out <- HarmonyMatrix(
    data_mat = lsi_emb,
    meta_data = meta,
    vars_use = "dataset",
    do_pca = FALSE,
    verbose = FALSE
  )
  cat("Test 3 SUCCESS, harmony matrix dims:", paste(dim(harmony_out), collapse = " x "), "\n")
}, error = function(e) cat("Test 3 ERROR:", conditionMessage(e), "\n"))

sink(type = "output"); sink(type = "message")
close(con)
