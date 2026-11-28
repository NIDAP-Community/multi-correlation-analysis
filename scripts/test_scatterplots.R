# Regression checks for the public two-gene workflow and its output artifacts.
args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
project_dir <- dirname(dirname(normalizePath(script_file)))
source(file.path(project_dir, "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("correlation-scatter-tests-")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
ids <- sprintf("S%02d", 1:12)
x <- c(1:6, 1:6)
y <- c((1:6)^2, -(1:6)^2)
y[3] <- NA_real_
x[11] <- Inf
counts <- data.frame(Gene = c("FLT4", "STC1", "OTHER"),
                     rbind(x, y, seq_len(12)), check.names = FALSE)
names(counts)[-1] <- ids
metadata <- data.frame(SampleID = ids, Group = rep(c("Primary", "Normal"), each = 6))
run <- function(name, input = counts, genes = c("FLT4", "STC1"),
                method = "spearman", categories = c("Primary", "Normal")) {
  output <- file.path(root, name)
  summary <- run_multi_correlation(input, metadata, "Gene", "SampleID", genes,
    "Group", categories, update_genes = FALSE, correlation_method = method, output_dir = output)
  list(output = output, summary = summary)
}
for (method in c("spearman", "pearson")) {
  result <- run(method, method = method)
  stopifnot(all(result$summary$status == "complete"))
  for (category in c("Primary", "Normal")) {
    prefix <- file.path(result$output, category)
    points <- read_table_auto(paste0(prefix, "_scatter_data.tsv"))
    report <- read_table_auto(paste0(prefix, "_scatter_statistics.tsv"))
    selected <- which(metadata$Group == category & is.finite(x) & is.finite(y))
    expected <- stats::cor.test(x[selected], y[selected], method = method, exact = FALSE)
    stopifnot(identical(points$sample_id, ids[selected]),
              identical(points$expression_x, as.integer(x[selected])),
              identical(points$expression_y, as.integer(y[selected])),
              report$n_paired_samples == 5, report$n_excluded_nonfinite == 1,
              abs(report$correlation - unname(expected$estimate)) < 1e-12,
              abs(report$p_value - expected$p.value) < 1e-12,
              abs(report$fdr - expected$p.value) < 1e-12,
              report$status == "complete")
    for (name in c("correlation", "p_value", "fdr")) {
      mat <- read_table_auto(paste0(prefix, "_", name, "_matrix.tsv"))
      stopifnot(abs(mat[mat$gene == "FLT4", "STC1"] - report[[name]]) < 1e-12)
    }
    png <- paste0(prefix, "_correlation_scatter.png")
    stopifnot(file.info(png)$size > 1000,
              identical(readBin(png, "raw", n = 8), as.raw(c(137,80,78,71,13,10,26,10))),
              file.exists(paste0(prefix, "_correlation_heatmap.png")))
  }
  stopifnot(!file.exists(file.path(result$output, "all_correlation_scatter.png")))
}
# Small multi-gene panels now add one bounded scatterplot matrix per category.
panel <- run("panel", genes = c("FLT4", "STC1", "OTHER"))
stopifnot(length(list.files(panel$output, pattern = "scatter_matrix.png")) == 2)
# Missing genes must be recorded when only two eligible genes remain.
missing <- run("missing", genes = c("FLT4", "STC1", "MISSING"))
missing_status <- read_table_auto(file.path(missing$output, "Primary_gene_status.tsv"))
stopifnot(missing_status$status[missing_status$gene == "MISSING"] == "missing_gene",
          all(missing$summary$n_missing_genes == 1))
# Each gene has >=3 finite values, but only two paired values: explain omission.
sparse <- counts
sparse[1, ids[1:6]] <- c(1, 2, 3, NA, NA, NA)
sparse[2, ids[1:6]] <- c(NA, 4, 9, 16, NA, NA)
few <- run("few_pairs", input = sparse, categories = "Primary")
report <- read_table_auto(file.path(few$output, "Primary_scatter_statistics.tsv"))
stopifnot(report$status == "insufficient_paired_samples", report$n_paired_samples == 2,
          !file.exists(file.path(few$output, "Primary_correlation_scatter.png")))
# Constant expression retains the explicit existing skip status, without a misleading plot.
constant <- counts
constant[1, ids] <- 7
skipped <- run("constant", input = constant)
stopifnot(all(skipped$summary$status == "fewer_than_two_variable_genes"),
          length(list.files(skipped$output, pattern = "scatter.*png")) == 0)
message("Scatterplot tests passed. Artifacts: ", normalizePath(root))
