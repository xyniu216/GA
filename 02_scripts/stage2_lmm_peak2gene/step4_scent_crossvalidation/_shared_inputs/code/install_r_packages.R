# Install SCENT + scMultiMap (+ missing deps) into /mnt/data/scATCA/software/Rlib
# using the scatca-env R binary WITHOUT touching the micromamba env itself.
.libPaths(c("/mnt/data/scATCA/software/Rlib", .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))

log_file <- "/mnt/data/scATCA/02_scripts/stage7_extensions/A_association/common/logs/install_r_packages.log"
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt")
sink(con, type = "output"); sink(con, type = "message")

cat("Started:", format(Sys.time()), "\n")
cat("lib path:", .libPaths()[1], "\n")

needed <- c("R.utils", "Hmisc")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
cat("Missing CRAN deps:", paste(missing, collapse = ", "), "\n")
if (length(missing)) {
  install.packages(missing, lib = "/mnt/data/scATCA/software/Rlib", Ncpus = 4)
}

# SCENT from local tarball
if (!requireNamespace("SCENT", quietly = TRUE)) {
  install.packages("/tmp/pkgcheck/scent.tar.gz",
                   repos = NULL, type = "source",
                   lib = "/mnt/data/scATCA/software/Rlib")
}
cat("SCENT installed:", requireNamespace("SCENT", quietly = TRUE), "\n")

# scMultiMap from local tarball
if (!requireNamespace("scMultiMap", quietly = TRUE)) {
  install.packages("/tmp/pkgcheck/scmm.tar.gz",
                   repos = NULL, type = "source",
                   lib = "/mnt/data/scATCA/software/Rlib")
}
cat("scMultiMap installed:", requireNamespace("scMultiMap", quietly = TRUE), "\n")

cat("Finished:", format(Sys.time()), "\n")
sink(type = "output"); sink(type = "message"); close(con)
