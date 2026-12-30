args_full <- commandArgs(trailingOnly = FALSE)
script_arg <- args_full[grep("^--file=", args_full)][1]
project_root <- normalizePath(dirname(sub("^--file=", "", script_arg)), winslash = "/")
project_lib <- file.path(project_root, ".Rlib")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))
base <- file.path(project_root, "analysis_results")
dir.create(base, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(S4Vectors)
  library(scDblFinder)
})

set.seed(20261229)
counts_path <- file.path(base, "scDblFinder_counts_genes_by_cells.mtx.gz")
genes_path <- file.path(base, "scDblFinder_gene_names.txt")
meta_path <- file.path(base, "scDblFinder_cell_metadata.csv")
counts <- readMM(gzfile(counts_path))
genes <- readLines(genes_path, warn = FALSE)
meta <- read.csv(meta_path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(counts) == length(genes), ncol(counts) == nrow(meta))
rownames(counts) <- genes
colnames(counts) <- rownames(meta)
meta$sample_id <- factor(meta$sample_id, levels = c("HI1", "HI2", "KD1", "KD2"))
sce <- SingleCellExperiment(
  assays = list(counts = counts),
  colData = DataFrame(meta, row.names = rownames(meta))
)

message("Running scDblFinder by sample on ", ncol(sce), " QC-passed cells")
message("scDblFinder version ", as.character(getNamespaceVersion("scDblFinder")))
sce <- scDblFinder(
  sce, samples = sce$sample_id, dbr = NULL,
  multiSampleMode = "split", BPPARAM = BiocParallel::SerialParam(), verbose = TRUE
)
cd <- as.data.frame(colData(sce))
calls <- data.frame(
  cell_index = rownames(cd), sample_tag = cd$sample_tag, sample_id = as.character(cd$sample_id),
  condition = cd$condition, tag_status = cd$tag_status,
  scDblFinder_score = cd$scDblFinder.score,
  scDblFinder_class = as.character(cd$scDblFinder.class),
  stringsAsFactors = FALSE
)
write.csv(calls, file.path(base, "scDblFinder_calls.csv"), row.names = FALSE)
summary <- do.call(rbind, lapply(split(calls, calls$sample_id), function(d) {
  data.frame(
    sample_id = d$sample_id[1], condition = d$condition[1], n_cells = nrow(d),
    predicted_doublets = sum(d$scDblFinder_class == "doublet", na.rm = TRUE),
    predicted_doublet_pct = mean(d$scDblFinder_class == "doublet", na.rm = TRUE) * 100,
    median_score = median(d$scDblFinder_score, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
write.csv(summary, file.path(base, "scDblFinder_summary_by_sample.csv"), row.names = FALSE)
message("Summary by sample")
print(summary, row.names = FALSE)
