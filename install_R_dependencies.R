args_full <- commandArgs(trailingOnly = FALSE)
script_arg <- args_full[grep("^--file=", args_full)][1]
project_root <- normalizePath(dirname(sub("^--file=", "", script_arg)), winslash = "/")
project_lib <- file.path(project_root, ".Rlib")
dir.create(project_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(project_lib, .libPaths()))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org", lib = project_lib)
}
BiocManager::install(
  c("edgeR", "scDblFinder", "SingleCellExperiment", "BiocParallel"),
  lib = project_lib,
  ask = FALSE,
  update = FALSE
)
