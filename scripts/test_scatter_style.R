args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
source(file.path(dirname(dirname(normalizePath(script))), "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("scatter-style-")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
set.seed(194)
x <- seq(-2, 2, length.out = 60)
y <- 2 + 3 * x + rnorm(60, sd = 0.35)
style <- scatter_style(fit_method = "linear", confidence_band = TRUE, point_shape = "diamond",
                        point_color = "#009E73", point_size = 1.3, point_alpha = 0.4,
                        line_color = "#CC79A7", line_width = 2.5, line_type = "dashed")
fit <- scatter_fit(c(x, NA, Inf), c(y, 4, 5), style)
stopifnot(fit$status == "complete", fit$n == 60, nrow(fit$curve) == 200)
# Independent closed-form OLS fitted mean and t interval.
sxx <- sum((x - mean(x))^2); slope <- sum((x - mean(x)) * (y - mean(y))) / sxx
intercept <- mean(y) - slope * mean(x)
expected <- intercept + slope * fit$curve$x
sigma <- sqrt(sum((y - (intercept + slope * x))^2) / (length(x) - 2))
margin <- qt(0.975, length(x) - 2) * sigma * sqrt(1 / length(x) + (fit$curve$x - mean(x))^2 / sxx)
stopifnot(max(abs(fit$curve$fitted - expected)) < 1e-10,
          max(abs(fit$curve$lower - (expected - margin))) < 1e-10,
          max(abs(fit$curve$upper - (expected + margin))) < 1e-10)
lo <- scatter_fit(x, x^2 + rnorm(60, sd = 0.1), scatter_style(fit_method = "loess", confidence_band = TRUE))
stopifnot(lo$status == "complete", all(lo$curve$lower <= lo$curve$fitted),
          all(lo$curve$upper >= lo$curve$fitted),
          lo$curve$fitted[1] > lo$curve$fitted[100] + 1,
          lo$curve$fitted[200] > lo$curve$fitted[100] + 1)
stopifnot(scatter_fit(x, y, scatter_style())$status == "not_requested",
          scatter_fit(rep(1, 60), y, style)$status == "unavailable",
          scatter_fit(rep(1:2, 30), y, scatter_style(fit_method = "loess"))$status == "unavailable",
          scatter_fit(1:5001, 1:5001, scatter_style(fit_method = "loess"))$reason == "loess_sample_limit_5000")
for (bad in list(list(fit_method = "spline"), list(point_color = "red"), list(point_size = 0),
                 list(point_alpha = 2), list(point_shape = "cross"), list(line_width = Inf),
                 list(line_type = "dotted"), list(confidence_band = TRUE), list(confidence_band = "yes"))) {
  stopifnot(inherits(tryCatch(do.call(scatter_style, bad), error = identity), "error"))
}
ids <- paste0("S", seq_along(x)); genes <- paste0("GENE", 1:9)
values <- rbind(x, y, x^2 + rnorm(60), matrix(rnorm(6 * 60), nrow = 6))
counts <- data.frame(Gene = genes, values, check.names = FALSE); names(counts)[-1] <- ids
metadata <- data.frame(SampleID = ids, Group = "Test")
for (n in c(2, 3, 9)) {
  baseline <- NULL
  for (method in c("none", "linear", "loess")) {
    output <- file.path(root, paste(n, method, sep = "-"))
    run_multi_correlation(counts, metadata, "Gene", "SampleID", genes[seq_len(n)],
      "Group", "Test", update_genes = FALSE, max_scatter_pairs = 2L + as.integer(n == 3),
      fit_method = method, confidence_band = method != "none", point_color = "#009E73",
      point_shape = "diamond", line_color = "#CC79A7", line_type = "dashed", output_dir = output)
    table <- read_table_auto(file.path(output, "Test_pair_statistics.tsv"))
    if (is.null(baseline)) baseline <- table else stopifnot(identical(table, baseline))
    index <- read_table_auto(file.path(output, "Test_scatter_plot_index.tsv"))
    status <- read_table_auto(file.path(output, "Test_scatter_fit_status.tsv"))
    curve <- read_table_auto(file.path(output, "Test_scatter_fit_curves.tsv"))
    stopifnot(nrow(status) == sum(index$plot_status == "plotted"),
              all(status$status == if (method == "none") "not_requested" else "complete"),
              nrow(curve) == if (method == "none") 0 else 200 * nrow(status))
    stopifnot(all(file.exists(file.path(output, unique(index$figure[index$plot_status == "plotted"])))))
  }
}
message("Scatter styling, fit bounds and statistical invariance checks passed: ", normalizePath(root))
