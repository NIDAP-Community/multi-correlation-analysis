#!/usr/bin/env Rscript

# Command-line adapter for a portable counts-plus-metadata correlation run.
`%||%` <- function(left, right) if (is.null(left) || !length(left) || is.na(left)) right else left
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L || any(args %in% c("--help", "-h"))) {
  cat("Multi-Correlation Analysis\n\n",
      "Required: --counts FILE --metadata FILE --gene-column NAME --sample-column NAME\n",
      "          --genes GENE1,GENE2 --category-column NAME --categories VALUE1,VALUE2\n\n",
      "Optional: --samples ID1,ID2 --duplicate-policy sum|max --correlation-method pearson|spearman\n",
      "          --min-samples 3 --update-genes true|false --heatmap-style circle|square\n",
      "          --comparison-mode all_pairs|reference_gene --reference-gene SYMBOL\n",
      "          --gene-order hierarchical|requested --color-by METADATA_COLUMN\n",
      "          --donor-matching none|required\n",
      "          --axis-range shared|category --zoom-view true|false\n",
      "          --fit-method none|linear|loess --confidence-band true|false\n",
      "          --point-color '#2369A0' --point-size 1 --point-alpha 0.6\n",
      "          --point-shape circle|square|triangle|diamond\n",
      "          --line-color '#E69F00' --line-width 2 --line-type solid|dashed\n",
      "          --max-scatter-pairs 36 --output-dir DIRECTORY\n\n",
      "Small panels produce scatterplot matrices; reference-gene and larger panels use paginated grids.\n", sep = "")
  quit(status = 0)
}

parse_options <- function(arguments) {
  output <- list()
  i <- 1L
  while (i <= length(arguments)) {
    argument <- arguments[[i]]
    if (!startsWith(argument, "--")) stop("Unexpected argument: ", argument)
    key_value <- sub("^--", "", argument)
    if (grepl("=", key_value, fixed = TRUE)) {
      pieces <- strsplit(key_value, "=", fixed = TRUE)[[1]]
      output[[pieces[[1]]]] <- paste(pieces[-1], collapse = "=")
    } else {
      if (i == length(arguments) || startsWith(arguments[[i + 1L]], "--")) stop("Missing value for --", key_value)
      output[[key_value]] <- arguments[[i + 1L]]
      i <- i + 1L
    }
    i <- i + 1L
  }
  output
}

script_argument <- commandArgs(FALSE)
script_file <- sub("^--file=", "", script_argument[grepl("^--file=", script_argument)][1])
script_dir <- if (!is.na(script_file) && nzchar(script_file)) dirname(normalizePath(script_file)) else getwd()
source(file.path(script_dir, "R", "multi_correlation.R"))
options <- parse_options(args)
allowed <- c("counts", "metadata", "gene-column", "sample-column", "genes", "category-column", "categories",
             "samples", "duplicate-policy", "correlation-method", "min-samples", "update-genes",
             "heatmap-style", "gene-order", "comparison-mode", "reference-gene", "max-scatter-pairs", "output-dir",
             "fit-method", "point-color", "point-size", "point-alpha", "point-shape",
             "line-color", "line-width", "line-type", "confidence-band", "color-by", "axis-range", "zoom-view", "donor-matching")
unknown <- setdiff(names(options), allowed)
if (length(unknown)) stop("Unknown options: ", paste(unknown, collapse = ", "))
options$`comparison-mode` <- options$`comparison-mode` %||% "all_pairs"
options$`reference-gene` <- options$`reference-gene` %||% ""
options$`max-scatter-pairs` <- options$`max-scatter-pairs` %||% "36"
options$`donor-matching` <- options$`donor-matching` %||% "none"
options$`axis-range` <- options$`axis-range` %||% "shared"
options$`zoom-view` <- options$`zoom-view` %||% "false"
options$`color-by` <- options$`color-by` %||% ""
options$`gene-order` <- options$`gene-order` %||% "hierarchical"
options$`heatmap-style` <- tolower(options$`heatmap-style` %||% "circle")
style_defaults <- list(`fit-method` = "none", `point-color` = "#2369A0", `point-size` = "1",
  `point-alpha` = "0.6", `point-shape` = "circle", `line-color` = "#E69F00",
  `line-width` = "2", `line-type` = "solid", `confidence-band` = "false")
for (key in names(style_defaults)) options[[key]] <- options[[key]] %||% style_defaults[[key]]
required <- c("counts", "metadata", "gene-column", "sample-column", "genes", "category-column", "categories")
missing <- required[!required %in% names(options)]
if (length(missing)) stop("Missing required options: ", paste(paste0("--", missing), collapse = ", "))

counts <- read_table_auto(options$counts)
metadata <- read_table_auto(options$metadata, na_strings = character(), col_classes = "character")
summary <- run_multi_correlation(
  counts = counts, metadata = metadata, gene_column = options$`gene-column`,
  sample_column = options$`sample-column`, genes = parse_list(options$genes),
  category_column = options$`category-column`, categories = parse_list(options$categories),
  samples = parse_list(options$samples %||% ""), duplicate_policy = options$`duplicate-policy` %||% "max",
  correlation_method = options$`correlation-method` %||% "spearman",
  min_samples = as.integer(options$`min-samples` %||% 3L),
  update_genes = parse_bool(options$`update-genes` %||% "true"),
  heatmap_style = options$`heatmap-style`, gene_order = options$`gene-order`,
  output_dir = options$`output-dir` %||% "/output",
  comparison_mode = options$`comparison-mode`, reference_gene = options$`reference-gene`,
  max_scatter_pairs = as.numeric(options$`max-scatter-pairs`),
  fit_method = options$`fit-method`, point_color = options$`point-color`,
  point_size = as.numeric(options$`point-size`), point_alpha = as.numeric(options$`point-alpha`),
  point_shape = options$`point-shape`, line_color = options$`line-color`,
  line_width = as.numeric(options$`line-width`), line_type = options$`line-type`,
  confidence_band = parse_bool(options$`confidence-band`), color_by = options$`color-by`,
  axis_range = options$`axis-range`, zoom_view = parse_bool(options$`zoom-view`), donor_matching = options$`donor-matching`)
utils::write.table(data.frame(option = names(options), value = unlist(options, use.names = FALSE)),
                   file.path(options$`output-dir` %||% "/output", "run_parameters.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
print(summary, row.names = FALSE)
