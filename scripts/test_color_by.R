args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
source(file.path(dirname(dirname(normalizePath(script))), "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("color-by-tests-")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
set.seed(381)
ids <- paste0("S", 1:60); genes <- paste0("GENE", 1:9)
x <- matrix(rnorm(9 * 60), nrow = 9); x[2, ] <- 0.6 * x[1, ] + x[2, ]
counts <- data.frame(Gene = genes, x, check.names = FALSE); names(counts)[-1] <- ids
metadata <- data.frame(SampleID = ids, Group = rep(c("Synthetic_A", "Synthetic_B"), each = 30),
  response = rep(c("Responder", "Non-responder", "Responder", NA, "Non-responder"), 12))
utils::write.table(counts, file.path(root, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(metadata, file.path(root, "metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
run <- function(name, n = 3, color = "", meta = metadata) {
  output <- file.path(root, name)
  run_multi_correlation(counts, meta, "Gene", "SampleID", genes[1:n], "Group",
    c("Synthetic_A", "Synthetic_B"), update_genes = FALSE, output_dir = output,
    fit_method = "linear", confidence_band = TRUE, max_scatter_pairs = 4, color_by = color)
  output
}
for (n in c(2, 3, 9)) {
  plain <- run(paste0(n, "-plain"), n)
  colored <- run(paste0(n, "-response"), n, "response", metadata[60:1, ])
  legend <- read_table_auto(file.path(colored, "scatter_color_legend.tsv"), na_strings = character())
  annotations <- read_table_auto(file.path(colored, "scatter_color_metadata.tsv"), na_strings = character())
  stopifnot(nrow(legend) == 3, sum(legend$n_samples) == 60,
    all(annotations$hex_color[annotations$is_missing] == "#999999"), sum(annotations$is_missing) == 12)
  expected <- metadata$response[match(annotations$sample_id, metadata$SampleID)]
  stopifnot(identical(annotations$color_value[!annotations$is_missing], expected[!is.na(expected)]))
  for (group in c("Synthetic_A", "Synthetic_B")) {
    for (suffix in c("pair_statistics", "correlation_matrix", "p_value_matrix", "fdr_matrix", "scatter_fit_curves")) {
      stopifnot(identical(readLines(file.path(plain, paste0(group, "_", suffix, ".tsv"))),
                          readLines(file.path(colored, paste0(group, "_", suffix, ".tsv")))))
    }
    mapped <- read_table_auto(file.path(colored, paste0(group, "_scatter_colors.tsv")), na_strings = character())
    stopifnot(identical(mapped$hex_color, annotations$hex_color[match(mapped$sample_id, annotations$sample_id)]))
  }
}
missing <- metadata; missing$response <- NA_character_
all_missing <- run("all_missing", color = "response", meta = missing)
legend <- read_table_auto(file.path(all_missing, "scatter_color_legend.tsv"))
stopifnot(nrow(legend) == 1, legend$is_missing, legend$n_samples == 60)
# Literal 'NA' is a label, distinct from a blank missing field in staged metadata.
literal <- metadata; literal$response <- "NA"
path <- file.path(root, "literal.tsv")
utils::write.table(literal, path, sep = "\t", quote = FALSE, row.names = FALSE)
read <- read_table_auto(path, na_strings = character(), col_classes = "character")
stopifnot(all(read$response == "NA"))
invisible(run("literal", color = "response", meta = read))
codes <- metadata; codes$response <- rep(c("01", "1"), 30)
utils::write.table(codes, path, sep = "\t", quote = FALSE, row.names = FALSE)
read_codes <- read_table_auto(path, na_strings = character(), col_classes = "character")
stopifnot(identical(unique(read_codes$response), c("01", "1")))
long <- metadata; long$response <- rep(c(strrep("A", 80), "Responder"), 30)
invisible(run("long_labels", n = 9, color = "response", meta = long))
for (task in list(function() run("missing_column", color = "absent"),
                  function() run("duplicate_metadata", color = "response", meta = rbind(metadata, metadata[1, ])),
                  function() {m <- metadata; m$response <- paste0("label", 1:60); run("continuous", color = "response", meta = m)})) {
  stopifnot(inherits(tryCatch(task(), error = identity), "error"))
}
message("Color-by alignment, legends, missingness and statistical invariance checks passed: ", normalizePath(root))
