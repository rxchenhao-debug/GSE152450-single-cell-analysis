# Sample-level pseudobulk differential expression for GSE152450.
# Each of HI1, HI2, KD1 and KD2 is one biological sample. Do not treat cells as replicates.
args_full <- commandArgs(trailingOnly = FALSE)
script_arg <- args_full[grep("^--file=", args_full)][1]
project_root <- normalizePath(dirname(sub("^--file=", "", script_arg)), winslash = "/")
project_lib <- file.path(project_root, ".Rlib")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))
base <- file.path(project_root, "analysis_results")
dir.create(base, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(edgeR))
counts_file <- file.path(base, "pseudobulk_counts_by_state.csv.gz")
meta_file <- file.path(base, "pseudobulk_profile_metadata.csv")
out_file <- file.path(base, "edgeR_pseudobulk_DE_by_state.csv")
status_file <- file.path(base, "edgeR_status_by_state.csv")

dat <- read.csv(gzfile(counts_file), check.names = FALSE, stringsAsFactors = FALSE)
meta_all <- read.csv(meta_file, stringsAsFactors = FALSE)
sample_ids <- c("HI1", "HI2", "KD1", "KD2")

results <- list()
statuses <- list()
diagnostics <- list()
correlations <- list()
states <- unique(dat$state)
for (state in states) {
  state_meta <- meta_all[meta_all$state == state, , drop = FALSE]
  state_meta <- state_meta[match(sample_ids, state_meta$sample_id), , drop = FALSE]
  if (nrow(state_meta) != length(sample_ids) || anyNA(state_meta$sample_id) || any(state_meta$cells < 20, na.rm = TRUE)) {
    statuses[[state]] <- data.frame(state = state, status = "skipped", reason = "Fewer than 20 cells in at least one sample-state profile", profiles = sum(!is.na(state_meta$sample_id)))
    next
  }
  state_meta$condition <- factor(state_meta$condition, levels = c("Healthy", "KD"))
  d <- dat[dat$state == state, , drop = FALSE]
  count_matrix <- as.matrix(d[, sample_ids, drop = FALSE])
  storage.mode(count_matrix) <- "integer"
  rownames(count_matrix) <- d$gene
  y <- DGEList(counts = count_matrix, group = state_meta$condition)
  design <- model.matrix(~ condition, data = state_meta)
  keep <- filterByExpr(y, design = design)
  if (sum(keep) < 20) {
    statuses[[state]] <- data.frame(state = state, status = "skipped", reason = "Fewer than 20 genes passed filterByExpr", profiles = nrow(state_meta))
    next
  }
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  raw_lib_sizes <- y$samples$lib.size
  norm_lib_sizes <- y$samples$lib.size * y$samples$norm.factors
  diagnostics[[state]] <- data.frame(state = state, sample_id = state_meta$sample_id,
      condition = state_meta$condition, cells = state_meta$cells,
      raw_pseudobulk_umi = raw_lib_sizes, tmm_effective_library_size = norm_lib_sizes)
  logcpm <- cpm(y, log = TRUE, prior.count = 2)
  cm <- cor(logcpm, method = "pearson")
  correlations[[state]] <- data.frame(state = state,
      HI1_HI2 = cm["HI1", "HI2"], KD1_KD2 = cm["KD1", "KD2"],
      mean_within_condition = mean(c(cm["HI1", "HI2"], cm["KD1", "KD2"])),
      mean_between_condition = mean(c(cm["HI1", "KD1"], cm["HI1", "KD2"], cm["HI2", "KD1"], cm["HI2", "KD2"])))
  slug <- gsub("[^A-Za-z0-9]+", "_", state)
  png(file.path(base, paste0("edgeR_MDS_", slug, ".png")), width = 1200, height = 950, res = 150)
  mds <- plotMDS(y, plot = FALSE)
  sample_cols <- ifelse(state_meta$condition == "KD", "#C75B12", "#176394")
  xpad <- max(diff(range(mds$x)) * 0.18, 0.12)
  ypad <- max(diff(range(mds$y)) * 0.18, 0.12)
  plot(mds$x, mds$y, type = "n",
       xlim = range(mds$x) + c(-xpad, xpad), ylim = range(mds$y) + c(-ypad, ypad),
       xlab = "Leading logFC dimension 1", ylab = "Leading logFC dimension 2",
       main = paste("Pseudobulk MDS -", state))
  points(mds$x, mds$y, pch = 21, cex = 1.8, bg = sample_cols, col = "white", lwd = 1.2)
  text(mds$x, mds$y, labels = state_meta$sample_id,
       pos = c(2, 4, 3, 1), offset = 0.65, cex = 0.9, col = sample_cols, font = 2)
  legend("topright", legend = levels(state_meta$condition), col = c("#176394", "#C75B12"),
         pch = 21, pt.bg = c("#176394", "#C75B12"), bty = "n")
  dev.off()
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = "conditionKD")
  tab <- topTags(test, n = Inf, sort.by = "PValue")$table
  tab$gene <- rownames(tab)
  tab$state <- state
  tab$n_HI <- sum(state_meta$condition == "Healthy")
  tab$n_KD <- sum(state_meta$condition == "KD")
  tab$min_cells_per_profile <- min(state_meta$cells)
  results[[state]] <- tab[, c("state", "gene", "logFC", "logCPM", "F", "PValue", "FDR", "n_HI", "n_KD", "min_cells_per_profile")]
  statuses[[state]] <- data.frame(state = state, status = "tested", reason = "edgeR robust quasi-likelihood; FDR adjusted within state", profiles = nrow(state_meta), genes_tested = nrow(tab))
}
if (length(results)) {
  write.csv(do.call(rbind, results), out_file, row.names = FALSE, na = "")
} else {
  write.csv(data.frame(), out_file, row.names = FALSE)
}
write.csv(do.call(rbind, statuses), status_file, row.names = FALSE)
write.csv(do.call(rbind, diagnostics), file.path(base, "edgeR_sample_diagnostics.csv"), row.names = FALSE)
write.csv(do.call(rbind, correlations), file.path(base, "edgeR_sample_correlations.csv"), row.names = FALSE)
cat("edgeR finished. States tested:", sum(vapply(statuses, function(x) x$status == "tested", logical(1))), "of", length(states), "\n")
