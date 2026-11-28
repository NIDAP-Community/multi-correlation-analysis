args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
project_dir <- dirname(dirname(normalizePath(script_file)))
source(file.path(project_dir, "R", "multi_correlation.R"))
output <- if (length(args)) args[1] else tempfile("heatmap-scale-")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
# Check scale endpoints, the neutral midpoint and independence from other values.
stopifnot(identical(correlation_colors(c(-1, 0, 1, NA)), c("#2166AC", "#FFFFFF", "#B2182B", "#E5E5E5")),
          identical(correlation_colors(0.042), correlation_colors(c(-1, 0.042, 1))[2]),
          identical(correlation_colors(0.042), correlation_colors(c(0.042, 0.161))[1]))
weak <- grDevices::col2rgb(correlation_colors(0.042))
stopifnot(all(weak > 230), weak[1] > weak[3])
for (bad in c(-1.1, 1.1, Inf)) stopifnot(inherits(tryCatch(correlation_colors(bad), error = identity), "error"))
values <- matrix(c(1, -1, 0, 0.042, -1, 1, 0.5, NA, 0, 0.5, 1, -0.5, 0.042, NA, -0.5, 1), 4)
dimnames(values) <- list(c("A", "B", "C", "D"), c("A", "B", "C", "D"))
for (style in c("circle", "square")) {
  plot_heatmap(values, paste("Scale validation -", style), file.path(output, paste0(style, ".png")),
    style = style, correlation_label = "Spearman rho")
  stopifnot(file.info(file.path(output, paste0(style, ".png")))$size > 1000)
}
# Re-render the saved, unchanged BRCA correlation matrices (no expression query).
brca <- if (length(args) >= 2) args[2] else "/Genomics_data/maggiec/OncoChat-deployments/brca-flt4-stc1-correlation-2026-11-28/output"
if (dir.exists(brca)) for (group in c("Primary_tumor", "Solid_tissue_normal")) {
  data <- read_table_auto(file.path(brca, paste0(group, "_correlation_matrix.tsv")))
  correlation <- as.matrix(data[, -1, drop = FALSE]); rownames(correlation) <- data$gene
  for (style in c("circle", "square")) {
    plot_heatmap(correlation, paste("BRCA FLT4/STC1 -", gsub("_", " ", group)),
      file.path(output, paste0(group, "_", style, ".png")), style, "Spearman rho")
  }
}
message("Heatmap scale tests passed. Artifacts: ", normalizePath(output))
