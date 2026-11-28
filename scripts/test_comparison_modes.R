args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
project_dir <- dirname(dirname(normalizePath(script_file)))
source(file.path(project_dir, "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("comparison-mode-tests-")
set.seed(428)
ids <- paste0("S", 1:40)
genes <- c("STC1", "FLT4", paste0("GENE", 3:12))
x <- matrix(rnorm(12 * 40), nrow = 12, dimnames = list(genes, ids))
x[2, ] <- x[1, ] * 0.4 + x[2, ]; x[3, 1:4] <- NA; x[4, 5] <- Inf
counts <- data.frame(Gene = genes, x, check.names = FALSE)
metadata <- data.frame(SampleID = ids, Group = rep(c("Primary", "Normal"), each = 20))
run <- function(name, selected = genes[1:4], mode = "all_pairs", ref = "", cap = 36, input = counts, ordering = "hierarchical") {
  output <- file.path(root, name)
  summary <- run_multi_correlation(input, metadata, "Gene", "SampleID", selected,
    "Group", c("Primary", "Normal"), update_genes = FALSE, comparison_mode = mode,
    reference_gene = ref, max_scatter_pairs = cap, output_dir = output, gene_order = ordering)
  list(output = output, summary = summary)
}
all_pairs <- run("all_pairs")
reference <- run("reference", mode = "reference_gene", ref = "FLT4")
# Display order changes must preserve the complete statistical result.
requested <- run("requested", ordering = "requested")
reversed <- run("reversed", selected = rev(genes[1:4]), ordering = "requested")
for (group in c("Primary", "Normal")) {
  for (kind in c("correlation", "p_value", "fdr")) {
    suffix <- paste0(group, "_", kind, "_matrix.tsv")
    a <- read_table_auto(file.path(all_pairs$output, suffix))
    b <- read_table_auto(file.path(requested$output, suffix))
    c <- read_table_auto(file.path(reversed$output, suffix))
    stopifnot(identical(b$gene, genes[1:4]), identical(names(b)[-1], genes[1:4]),
              identical(c$gene, rev(genes[1:4])), identical(names(c)[-1], rev(genes[1:4])))
    stopifnot(isTRUE(all.equal(as.matrix(a[match(b$gene, a$gene), b$gene]),
                              as.matrix(b[, b$gene]), check.attributes = FALSE)))
  }
  stopifnot(identical(read_table_auto(file.path(all_pairs$output, paste0(group, "_pair_statistics.tsv"))),
                     read_table_auto(file.path(requested$output, paste0(group, "_pair_statistics.tsv")))))
}
filtered <- counts; filtered[filtered$Gene == "FLT4", ids] <- 1
filtered_run <- run("requested_filtered", selected = c("GENE4", "MISSING", "FLT4", "STC1", "GENE3"),
                    input = filtered, ordering = "requested")
for (group in c("Primary", "Normal")) {
  mat <- read_table_auto(file.path(filtered_run$output, paste0(group, "_correlation_matrix.tsv")))
  stopifnot(identical(mat$gene, c("GENE4", "STC1", "GENE3")))
}
stopifnot(inherits(tryCatch(run("bad_order", ordering = "alphabetical"), error = identity), "error"))

for (group in c("Primary", "Normal")) {
  for (result in list(all_pairs, reference)) {
    rows <- read_table_auto(file.path(result$output, paste0(group, "_pair_statistics.tsv")))
    reference_mode <- identical(result, reference)
    stopifnot(nrow(rows) == if (reference_mode) 3 else 6,
              all(rows$n_tests_in_fdr_family == nrow(rows)),
              max(abs(rows$fdr - p.adjust(rows$p_value, "BH"))) < 1e-12)
    if (reference_mode) stopifnot(all(rows$gene_x == "FLT4"), !any(rows$gene_y == "FLT4"))
    for (i in seq_len(nrow(rows))) {
      cols <- ids[metadata$Group == group]
      xx <- x[rows$gene_x[i], cols]; yy <- x[rows$gene_y[i], cols]
      keep <- is.finite(xx) & is.finite(yy)
      expected <- cor.test(xx[keep], yy[keep], method = "spearman", exact = FALSE)
      stopifnot(rows$n_paired_samples[i] == sum(keep),
        abs(rows$correlation[i] - unname(expected$estimate)) < 1e-12,
        abs(rows$p_value[i] - expected$p.value) < 1e-12)
    }
  }
  ref_matrix <- read_table_auto(file.path(reference$output, paste0(group, "_correlation_matrix.tsv")))
  stopifnot(is.na(ref_matrix[ref_matrix$gene == "STC1", "GENE3"]))
  stopifnot(file.exists(file.path(all_pairs$output, paste0(group, "_scatter_matrix.png"))),
            file.exists(file.path(reference$output, paste0(group, "_scatter_grid_page_001.png"))))
}
large <- run("large", selected = genes, cap = 10)
for (group in c("Primary", "Normal")) {
  rows <- read_table_auto(file.path(large$output, paste0(group, "_pair_statistics.tsv")))
  idx <- read_table_auto(file.path(large$output, paste0(group, "_scatter_plot_index.tsv")))
  stopifnot(nrow(rows) == 66, sum(idx$plot_status == "plotted") == 10,
            sum(idx$plot_status == "omitted_display_limit") == 56,
            length(unique(idx$figure[idx$plot_status == "plotted"])) == 2,
            max(abs(rows$fdr - p.adjust(rows$p_value, "BH"))) < 1e-12)
}
ref_large <- run("reference_large", selected = genes, mode = "reference_gene", ref = "STC1")
stopifnot(file.exists(file.path(ref_large$output, "Primary_scatter_grid_page_002.png")))
# Plot truncation must not change the inference or FDR family.
limited <- run("limited", cap = 1)
stopifnot(identical(read_table_auto(file.path(limited$output, "Primary_pair_statistics.tsv")),
                    read_table_auto(file.path(all_pairs$output, "Primary_pair_statistics.tsv"))))
for (f in list(function() run("bad_ref", mode = "reference_gene", ref = "MISSING"),
               function() run("empty_ref", mode = "reference_gene"),
               function() run("stray_ref", ref = "STC1"),
               function() run("bad_cap", cap = 1.5))) {
  stopifnot(inherits(tryCatch(f(), error = identity), "error"))
}
constant <- counts; constant[constant$Gene == "FLT4", ids] <- 2
skipped <- run("constant_reference", mode = "reference_gene", ref = "FLT4", input = constant)
stopifnot(all(skipped$summary$status == "reference_gene_not_variable"),
          length(list.files(skipped$output, pattern = "scatter.*png")) == 0)
message("Comparison-mode tests passed. Artifacts: ", normalizePath(root))
