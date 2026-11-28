args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
source(file.path(dirname(dirname(normalizePath(script))), "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("axis-view-tests-")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
set.seed(237)
ids <- paste0("S", 1:80); genes <- paste0("G", 1:9)
x <- matrix(rnorm(9 * 80), nrow = 9)
x[, 41:80] <- x[, 41:80] + 10
x[2, 80] <- 100
counts <- data.frame(Gene = genes, x, check.names = FALSE); names(counts)[-1] <- ids
meta <- data.frame(SampleID = ids, Group = rep(c("A", "B"), each = 40), stage = rep(c("I", "II"), 40))
run <- function(name, n, axis = "shared", zoom = FALSE, method = "linear", metadata = meta) {
  out <- file.path(root, name)
  run_multi_correlation(counts, metadata, "Gene", "SampleID", genes[1:n], "Group", unique(metadata$Group),
    update_genes = FALSE, output_dir = out, max_scatter_pairs = 4, color_by = "stage",
    fit_method = method, confidence_band = method != "none", axis_range = axis, zoom_view = zoom)
  out
}
read <- function(dir, file) read.delim(file.path(dir, file), check.names = FALSE)
for (n in c(2, 3, 9)) {
  plain <- run(paste0(n, "-shared"), n)
  zoom <- run(paste0(n, "-zoom"), n, zoom = TRUE)
  local <- run(paste0(n, "-category"), n, "category")
  for (group in c("A", "B")) {
    for (suffix in c("pair_statistics", "correlation_matrix", "p_value_matrix", "fdr_matrix", "scatter_fit_curves", "scatter_expression")) {
      name <- paste0(group, "_", suffix, ".tsv")
      stopifnot(identical(readLines(file.path(plain, name)), readLines(file.path(zoom, name))),
                identical(readLines(file.path(plain, name)), readLines(file.path(local, name))))
    }
    full <- read(zoom, paste0(group, "_scatter_viewports.tsv"))
    close <- read(zoom, paste0(group, "_zoom_scatter_viewports.tsv"))
    stopifnot(all(full$n_outside_view == 0), all(close$n_analyzed == 40),
              all(file.exists(file.path(zoom, close$figure))), all(file.exists(file.path(zoom, full$figure))))
    values <- read(zoom, paste0(group, "_scatter_expression.tsv"))
    for (i in seq_len(nrow(close))) {
      row <- close[i, ]; xx <- values[[row$gene_x]]; yy <- values[[row$gene_y]]
      stopifnot(isTRUE(all.equal(c(row$x_min, row$x_max), as.numeric(quantile(xx, c(.01, .99))), tolerance = 1e-12)),
                row$n_outside_view == sum(xx < row$x_min | xx > row$x_max | yy < row$y_min | yy > row$y_max))
    }
  }
  a <- read(plain, "A_scatter_viewports.tsv"); bb <- read(plain, "B_scatter_viewports.tsv")
  stopifnot(identical(a[, c("x_min", "x_max", "y_min", "y_max")], bb[, c("x_min", "x_max", "y_min", "y_max")]))
  a <- read(local, "A_scatter_viewports.tsv"); bb <- read(local, "B_scatter_viewports.tsv")
  stopifnot(all(a$x_max < bb$x_min))
}
invisible(run("loess", 2, zoom = TRUE, method = "loess"))
invisible(run("no-fit", 2, zoom = TRUE, method = "none"))
for (bad in list(list(axis = "auto"), list(zoom = NA), list(zoom = "true"))) {
  stopifnot(inherits(try(do.call(run, c(list(name = "invalid", n = 2), bad)), silent = TRUE), "try-error"))
}
collision <- meta; collision$Group <- rep(c("A", "A_zoom"), each = 40)
stopifnot(inherits(try(run("collision", 2, zoom = TRUE, metadata = collision), silent = TRUE), "try-error"))
cat("Axis views: unchanged statistics/fits, independent bounds and clipping counts, three layouts passed.\n")
