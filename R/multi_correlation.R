# Core routines for the standalone Multi-Correlation Analysis application.
#
# Input counts are a wide table: one gene identifier column followed by one
# numeric expression column per sample. Metadata supplies the sample IDs and a
# user-selected category column used to make separate correlation analyses.

read_table_auto <- function(path, na_strings = "NA", col_classes = NA) {
  if (!file.exists(path)) stop("Input file does not exist: ", path)
  extension <- tolower(tools::file_ext(path))
  if (extension %in% c("tsv", "txt")) {
    utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = na_strings, colClasses = col_classes)
  } else {
    utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = na_strings, colClasses = col_classes)
  }
}

parse_list <- function(value) {
  if (is.null(value) || !length(value) || !nzchar(value)) return(character())
  if (file.exists(value)) {
    values <- trimws(readLines(value, warn = FALSE))
    return(values[nzchar(values)])
  }
  values <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
  values[nzchar(values)]
}

parse_bool <- function(value, default = FALSE) {
  if (is.null(value) || !length(value) || !nzchar(value)) return(default)
  value <- tolower(value)
  if (value %in% c("true", "t", "1", "yes", "y")) return(TRUE)
  if (value %in% c("false", "f", "0", "no", "n")) return(FALSE)
  stop("Expected a Boolean value, received: ", value)
}

resolve_column <- function(columns, requested, input_name) {
  matches <- columns[tolower(columns) == tolower(requested)]
  if (!length(matches)) {
    stop("Column '", requested, "' was not found in ", input_name,
         ". Available columns: ", paste(columns, collapse = ", "))
  }
  matches[[1]]
}

safe_name <- function(value) {
  result <- gsub("[^A-Za-z0-9_-]+", "_", value)
  result <- gsub("^_+|_+$", "", result)
  ifelse(nzchar(result), result, "unnamed_category")
}

normalize_genes <- function(genes, use_l2p = TRUE) {
  genes <- unique(trimws(genes[nzchar(genes)]))
  report <- data.frame(input_gene = genes, normalized_gene = genes,
                       method = "identity", stringsAsFactors = FALSE)
  if (!use_l2p || !length(genes)) return(report)

  if (!requireNamespace("l2p", quietly = TRUE)) {
    warning("l2p is unavailable; retaining supplied gene symbols.")
    return(report)
  }

  updated <- tryCatch(l2p::updategenes(genes), error = function(e) e)
  if (inherits(updated, "error") || !"newname" %in% names(updated)) {
    warning("l2p gene-symbol update failed; retaining supplied symbols.")
    return(report)
  }
  report$normalized_gene <- ifelse(is.na(updated$newname) | !nzchar(updated$newname),
                                   report$input_gene, updated$newname)
  report$method <- "l2p::updategenes"
  report
}

deduplicate_counts <- function(counts, gene_column, sample_columns, policy) {
  selected <- counts[, c(gene_column, sample_columns), drop = FALSE]
  selected[[gene_column]] <- trimws(as.character(selected[[gene_column]]))
  selected <- selected[!is.na(selected[[gene_column]]) &
                       nzchar(selected[[gene_column]]) &
                       selected[[gene_column]] != "---", , drop = FALSE]
  for (sample in sample_columns) {
    selected[[sample]] <- suppressWarnings(as.numeric(selected[[sample]]))
  }
  if (!nrow(selected)) stop("No usable gene rows remain after identifier filtering.")

  if (!anyDuplicated(selected[[gene_column]])) return(selected)
  groups <- split(seq_len(nrow(selected)), selected[[gene_column]])
  collapsed <- lapply(names(groups), function(gene) {
    rows <- selected[groups[[gene]], sample_columns, drop = FALSE]
    values <- if (policy == "sum") {
      vapply(rows, function(x) sum(x, na.rm = TRUE), numeric(1))
    } else {
      totals <- rowSums(rows, na.rm = TRUE)
      # Preserve the sample names after selecting the representative row.
      # Without them, data.frame() creates V1, V2, ... columns and downstream
      # sample selection fails for the default `max` policy.
      stats::setNames(as.numeric(rows[which.max(totals), , drop = TRUE]), sample_columns)
    }
    data.frame(gene = gene, t(values), check.names = FALSE, stringsAsFactors = FALSE)
  })
  collapsed <- do.call(rbind, collapsed)
  names(collapsed)[1] <- gene_column
  rownames(collapsed) <- NULL
  collapsed
}

comparison_pairs <- function(genes, reference_gene = "") {
  if (nzchar(reference_gene)) {
    others <- setdiff(genes, reference_gene)
    return(cbind(rep(reference_gene, length(others)), others))
  }
  t(utils::combn(genes, 2L))
}

correlation_statistics <- function(sample_by_gene, method, reference_gene = "", min_samples = 3L) {
  sample_by_gene[!is.finite(sample_by_gene)] <- NA_real_
  genes <- colnames(sample_by_gene)
  blank <- matrix(NA_real_, length(genes), length(genes), dimnames = list(genes, genes))
  correlation <- p_value <- fdr <- blank
  diag(correlation) <- 1
  diag(p_value) <- diag(fdr) <- 0
  pairs <- comparison_pairs(genes, reference_gene)
  pair_rows <- lapply(seq_len(nrow(pairs)), function(k) {
    left <- pairs[k, 1]; right <- pairs[k, 2]
    keep <- is.finite(sample_by_gene[, left]) & is.finite(sample_by_gene[, right])
    x <- sample_by_gene[keep, left]; y <- sample_by_gene[keep, right]
    status <- if (length(x) < min_samples) "insufficient_paired_samples" else if (
      stats::sd(x) == 0 || stats::sd(y) == 0) "constant_paired_expression" else "complete"
    r <- p <- NA_real_
    if (status == "complete") {
      result <- stats::cor.test(x, y, method = method, exact = FALSE)
      r <- unname(result$estimate); p <- result$p.value
      if (!is.finite(r) || !is.finite(p)) status <- "nonfinite_statistic"
    }
    correlation[left, right] <<- correlation[right, left] <<- r
    p_value[left, right] <<- p_value[right, left] <<- p
    data.frame(gene_x = left, gene_y = right, method = method,
      n_category_samples = nrow(sample_by_gene), n_paired_samples = length(x),
      n_excluded_nonfinite = sum(!keep), correlation = r, p_value = p,
      status = status, stringsAsFactors = FALSE)
  })
  pair_table <- do.call(rbind, pair_rows)
  valid <- pair_table$status == "complete"
  pair_table$fdr <- NA_real_
  pair_table$fdr[valid] <- stats::p.adjust(pair_table$p_value[valid], method = "BH")
  pair_table$fdr_family <- if (nzchar(reference_gene)) "reference_gene_within_category" else "all_unique_pairs_within_category"
  pair_table$n_tests_in_fdr_family <- sum(valid)
  for (k in seq_len(nrow(pair_table))) {
    left <- pair_table$gene_x[k]; right <- pair_table$gene_y[k]
    fdr[left, right] <- fdr[right, left] <- pair_table$fdr[k]
  }
  list(correlation = correlation, p_value = p_value, fdr = fdr, pairs = pair_table)
}

ordered_correlation <- function(correlation) {
  if (nrow(correlation) < 3L || any(!is.finite(correlation))) return(seq_len(nrow(correlation)))
  tryCatch(stats::hclust(stats::as.dist(1 - correlation))$order,
           error = function(e) seq_len(nrow(correlation)))
}

write_matrix_tsv <- function(matrix, path) {
  output <- data.frame(gene = rownames(matrix), matrix, check.names = FALSE)
  utils::write.table(output, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

correlation_colors <- function(values) {
  if (any(is.infinite(values)) || any(abs(values[is.finite(values)]) > 1 + 1e-12)) {
    stop("Correlation values must be between -1 and 1, or missing.")
  }
  palette <- grDevices::colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(1001)
  result <- rep("#E5E5E5", length(values))
  finite <- is.finite(values)
  # Fixed mapping for every group, independent of observed minima/maxima.
  indices <- round((pmax(-1, pmin(1, values[finite])) + 1) * 500) + 1L
  result[finite] <- palette[indices]
  result
}

plot_heatmap <- function(correlation, title, path, style = "circle",
                         correlation_label = "Correlation") {
  if (!style %in% c("circle", "square")) stop("heatmap_style must be 'circle' or 'square'.")
  if (!is.matrix(correlation) || nrow(correlation) != ncol(correlation) || nrow(correlation) < 2L) {
    stop("Expected a square correlation matrix with at least two genes.")
  }
  colors <- matrix(correlation_colors(as.vector(correlation)), nrow = nrow(correlation))
  n <- nrow(correlation)
  grDevices::png(path, width = 1800, height = 1600, res = 220)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(5, 1.3))
  graphics::par(oma = c(0, 0, 0, 0), mar = c(2, 6, 6, 0.5))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, n + 0.5), ylim = c(0.5, n + 0.5),
                         asp = 1, xaxs = "i", yaxs = "i")
  label_size <- max(0.45, min(1, 8 / n))
  for (i in seq_len(n)) for (j in i:n) {
    x <- j; y <- n - i + 1; value <- correlation[i, j]
    graphics::rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5,
                    col = "white", border = "#DDDDDD")
    if (!is.finite(value)) {
      graphics::rect(x - 0.48, y - 0.48, x + 0.48, y + 0.48,
                      col = "#E5E5E5", border = NA)
    } else if (style == "square") {
      graphics::rect(x - 0.48, y - 0.48, x + 0.48, y + 0.48,
                      col = colors[i, j], border = NA)
    } else if (value != 0) {
      graphics::symbols(x, y, circles = 0.46 * sqrt(min(1, abs(value))),
                         inches = FALSE, add = TRUE, bg = colors[i, j], fg = NA)
    }
    label <- if (is.finite(value)) sprintf("%.2f", value) else "NA"
    ink <- if (is.finite(value) && abs(value) >= 0.65) "white" else "black"
    graphics::text(x, y, label, cex = label_size * 0.85, col = ink)
  }
  graphics::axis(2, at = n:1, labels = rownames(correlation), las = 1,
                 tick = FALSE, line = -0.3, cex.axis = label_size)
  graphics::text(seq_len(n), n + 0.6, colnames(correlation), srt = 45,
                 adj = c(0, 0), xpd = NA, cex = label_size)
  graphics::mtext(paste(strwrap(title, width = 55), collapse = "\n"),
                  side = 3, line = 3.7, font = 2, cex = 1)
  # Draw our own fixed legend so the output never depends on corrplot availability.
  graphics::par(mar = c(4, 0.5, 6, 3))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(-1.3, 1.3), xaxs = "i", yaxs = "i")
  edges <- seq(-1, 1, length.out = 1002)
  graphics::rect(0.1, head(edges, -1), 0.35, tail(edges, -1),
                 col = correlation_colors(seq(-1, 1, length.out = 1001)), border = NA)
  graphics::rect(0.1, -1, 0.35, 1, border = "#555555")
  ticks <- c(-1, -0.5, 0, 0.5, 1)
  graphics::axis(4, at = ticks, labels = c("-1", "-0.5", "0", "0.5", "1"),
                 pos = 0.35, las = 1, cex.axis = 0.85, tck = -0.07)
  # Keep the title inside the dedicated legend panel, including longer labels.
  legend_title <- gsub(" ", "\n", correlation_label, fixed = TRUE)
  title_cex <- 0.78
  title_width <- max(graphics::strwidth(strsplit(legend_title, "\n", fixed = TRUE)[[1]], cex = title_cex))
  if (title_width > 0.85) title_cex <- title_cex * 0.85 / title_width
  graphics::text(0.1, 1.2, legend_title, adj = c(0, 0.5), cex = title_cex, xpd = FALSE)
  graphics::rect(0.1, -1.2, 0.35, -1.1, col = "#E5E5E5", border = "#555555")
  graphics::text(0.43, -1.15, "NA", adj = 0, cex = 0.8)
}

prepare_color_by <- function(metadata, sample_column, samples, color_by, output_dir) {
  if (length(color_by) != 1L || is.na(color_by) ||
      !grepl("^([A-Za-z][A-Za-z0-9_]{0,63})?$", color_by)) stop("color_by must be empty or a metadata column name.")
  if (!nzchar(color_by)) return(NULL)
  field <- resolve_column(names(metadata), color_by, "metadata color_by")
  records <- metadata[match(samples, metadata[[sample_column]]), , drop = FALSE]
  if (anyNA(records[[sample_column]])) stop("Color metadata is missing sample IDs.")
  value <- trimws(as.character(records[[field]])); missing <- is.na(value) | !nzchar(value)
  if (any(nchar(value[!missing]) > 80L) || any(grepl("[\t\r\n]", value[!missing]))) stop("Color labels must be single-line values up to 80 characters.")
  levels <- sort(unique(value[!missing]), method = "radix")
  if (length(levels) > 8L) stop("color_by supports at most 8 nonmissing categories; continuous values need an explicitly defined grouping.")
  palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
  map <- stats::setNames(head(palette, length(levels)), levels)
  colors <- unname(map[value]); colors[missing] <- "#999999"
  missing_label <- "(missing)"
  while (missing_label %in% levels) missing_label <- paste0(missing_label, "*")
  legend <- data.frame(color_by = rep(field, length(levels)), color_value = levels,
    display_label = levels, hex_color = unname(map), is_missing = rep(FALSE, length(levels)),
    n_samples = vapply(levels, function(level) sum(!missing & value == level, na.rm = TRUE), integer(1)),
    stringsAsFactors = FALSE)
  if (any(missing)) legend <- rbind(legend, data.frame(color_by = field, color_value = "",
    display_label = missing_label, hex_color = "#999999", is_missing = TRUE, n_samples = sum(missing)))
  value[missing] <- ""
  annotation <- data.frame(sample_id = samples, color_by = field, color_value = value,
    is_missing = missing, hex_color = colors, stringsAsFactors = FALSE)
  utils::write.table(legend, file.path(output_dir, "scatter_color_legend.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(annotation, file.path(output_dir, "scatter_color_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  list(field = field, annotation = annotation, legend = legend)
}

sample_point_colors <- function(coloring, sample_ids, fallback) {
  if (is.null(coloring)) return(rep(fallback, length(sample_ids)))
  index <- match(sample_ids, coloring$annotation$sample_id)
  if (anyNA(index)) stop("Unmatched scatterplot color metadata.")
  coloring$annotation$hex_color[index]
}

scatter_color_legend <- function(coloring, style) {
  if (is.null(coloring)) return(invisible(NULL))
  # Reserve a separate right margin; place the legend using device coordinates.
  wrap_label <- function(label) {
    lines <- strwrap(label, width = 20)
    lines <- unlist(lapply(lines, function(line) {
      starts <- seq.int(1L, max(1L, nchar(line)), by = 20L)
      substring(line, starts, starts + 19L)
    }), use.names = FALSE)
    paste(lines, collapse = "\n")
  }
  labels <- vapply(coloring$legend$display_label, wrap_label, character(1))
  graphics::legend(x = graphics::grconvertX(0.985, from = "ndc", to = "user"),
    y = graphics::grconvertY(0.82, from = "ndc", to = "user"), xjust = 1, yjust = 1,
    title = wrap_label(coloring$field),
    legend = labels, col = coloring$legend$hex_color,
    pch = c(circle = 16, square = 15, triangle = 17, diamond = 18)[[style$point_shape]],
    bty = "n", cex = 0.65, xpd = NA)
}

scatter_style <- function(fit_method = "none", point_color = "#2369A0", point_size = 1,
                          point_alpha = 0.6, point_shape = "circle", line_color = "#E69F00",
                          line_width = 2, line_type = "solid", confidence_band = FALSE) {
  choice <- function(value, choices, name) {
    if (length(value) != 1L || is.na(value) || !value %in% choices) stop(name, " must be one of: ", paste(choices, collapse = ", "))
  }
  number <- function(value, low, high, name) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < low || value > high) stop(name, " must be between ", low, " and ", high)
  }
  color <- function(value, name) {
    if (length(value) != 1L || is.na(value) || !grepl("^#[A-Fa-f0-9]{6}$", value)) stop(name, " must be a #RRGGBB hex color.")
  }
  choice(fit_method, c("none", "linear", "loess"), "fit_method")
  choice(point_shape, c("circle", "square", "triangle", "diamond"), "point_shape")
  choice(line_type, c("solid", "dashed"), "line_type")
  number(point_size, 0.2, 3, "point_size"); number(point_alpha, 0.05, 1, "point_alpha")
  number(line_width, 0.5, 5, "line_width"); color(point_color, "point_color"); color(line_color, "line_color")
  if (!is.logical(confidence_band) || length(confidence_band) != 1L || is.na(confidence_band)) stop("confidence_band must be true or false.")
  if (confidence_band && fit_method == "none") stop("confidence_band requires linear or loess fit_method.")
  list(fit_method = fit_method, point_color = point_color, point_size = point_size,
       point_alpha = point_alpha, point_shape = point_shape, line_color = line_color,
       line_width = line_width, line_type = line_type, confidence_band = confidence_band)
}

scatter_fit <- function(x, y, style) {
  keep <- is.finite(x) & is.finite(y); x <- x[keep]; y <- y[keep]
  empty <- data.frame(x = numeric(), fitted = numeric(), lower = numeric(), upper = numeric())
  result <- list(method = style$fit_method, n = length(x), status = "not_requested",
                 reason = "", warnings = "", confidence_band = FALSE, curve = empty)
  if (style$fit_method == "none") return(result)
  result$status <- "unavailable"
  if (length(x) < 3L || length(unique(x)) < 2L || stats::sd(y) == 0) {
    result$reason <- "insufficient_variable_data"; return(result)
  }
  if (style$fit_method == "loess" && (length(x) < 5L || length(unique(x)) < 4L)) {
    result$reason <- "loess_requires_five_samples_and_four_distinct_x_values"; return(result)
  }
  # LOESS standard errors use quadratic workspace; never silently subsample.
  if (style$fit_method == "loess" && length(x) > 5000L) {
    result$reason <- "loess_sample_limit_5000"; return(result)
  }
  grid <- data.frame(x = seq(min(x), max(x), length.out = 200L))
  warnings <- character()
  prediction <- tryCatch(withCallingHandlers({
    if (style$fit_method == "linear") {
      model <- stats::lm(y ~ x, data = data.frame(x = x, y = y))
      if (style$confidence_band) {
        p <- stats::predict(model, newdata = grid, interval = "confidence", level = 0.95)
        data.frame(x = grid$x, fitted = p[, "fit"], lower = p[, "lwr"], upper = p[, "upr"])
      } else data.frame(x = grid$x, fitted = as.numeric(stats::predict(model, grid)), lower = NA_real_, upper = NA_real_)
    } else {
      model <- stats::loess(y ~ x, data = data.frame(x = x, y = y), span = 0.75,
                            degree = 1, family = "gaussian", control = stats::loess.control(surface = "interpolate"))
      if (style$confidence_band) {
        p <- stats::predict(model, newdata = grid, se = TRUE)
        if (!is.finite(p$df) || p$df <= 0) stop("Nonpositive LOESS residual degrees of freedom")
        margin <- stats::qt(0.975, p$df) * as.numeric(p$se.fit)
        data.frame(x = grid$x, fitted = as.numeric(p$fit), lower = as.numeric(p$fit) - margin, upper = as.numeric(p$fit) + margin)
      } else data.frame(x = grid$x, fitted = as.numeric(stats::predict(model, grid)), lower = NA_real_, upper = NA_real_)
    }
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  result$warnings <- gsub("[\t\r\n]", " ", paste(unique(warnings), collapse = "; "))
  if (inherits(prediction, "error")) {
    result$reason <- gsub("[\t\r\n]", " ", conditionMessage(prediction)); return(result)
  }
  if (any(!is.finite(prediction$fitted)) || (style$confidence_band &&
      any(!is.finite(prediction$lower) | !is.finite(prediction$upper)))) {
    result$reason <- "nonfinite_predictions_or_confidence_bounds"; return(result)
  }
  # Numerical warnings from LOESS can indicate unstable local fits. Fail closed.
  if (style$fit_method == "loess" && length(warnings)) {
    result$reason <- "loess_numerical_warning"; return(result)
  }
  result$status <- "complete"; result$confidence_band <- style$confidence_band
  result$curve <- prediction; result
}

scatter_fit_key <- function(x, y) paste(x, y, sep = "::")
scatter_fit_label <- function(style) {
  if (style$fit_method == "none") return("")
  paste0(if (style$fit_method == "linear") "Linear fit" else "LOESS fit",
         if (style$confidence_band) " (95% mean CI)" else "")
}

scatter_marks <- function(x, y, fit, style, size = 0.8, point_colors = style$point_color) {
  if (fit$status == "complete" && fit$confidence_band) {
    z <- fit$curve
    graphics::polygon(c(z$x, rev(z$x)), c(z$lower, rev(z$upper)),
                      col = grDevices::adjustcolor(style$line_color, alpha.f = 0.18), border = NA)
  }
  graphics::points(x, y, pch = c(circle = 16, square = 15, triangle = 17, diamond = 18)[[style$point_shape]],
                   col = grDevices::adjustcolor(point_colors, alpha.f = style$point_alpha), cex = size * style$point_size)
  if (fit$status == "complete") {
    graphics::lines(fit$curve$x, fit$curve$fitted, col = style$line_color,
                    lwd = style$line_width, lty = style$line_type)
  } else if (fit$status == "unavailable") {
    graphics::legend("topleft", legend = "Fit unavailable", bty = "n", cex = 0.6)
  }
}

prepare_scatter_fits <- function(values, pairs, selected, style, prefix, category) {
  fits <- list(); status_rows <- list(); curve_rows <- list()
  for (i in selected) {
    pair <- pairs[i, ]; fit <- scatter_fit(values[, pair$gene_x], values[, pair$gene_y], style)
    fits[[scatter_fit_key(pair$gene_x, pair$gene_y)]] <- fit
    status_rows[[length(status_rows) + 1L]] <- data.frame(category = category,
      gene_x = pair$gene_x, gene_y = pair$gene_y, fit_method = fit$method,
      n_paired_samples = fit$n, status = fit$status, reason = fit$reason, warnings = fit$warnings,
      confidence_band = fit$confidence_band, confidence_level = if (fit$confidence_band) 0.95 else NA_real_)
    if (nrow(fit$curve)) curve_rows[[length(curve_rows) + 1L]] <- cbind(
      data.frame(category = category, gene_x = pair$gene_x, gene_y = pair$gene_y, fit_method = fit$method), fit$curve)
  }
  status <- if (length(status_rows)) do.call(rbind, status_rows) else data.frame(
    category = character(), gene_x = character(), gene_y = character(), fit_method = character(),
    n_paired_samples = integer(), status = character(), reason = character(), warnings = character(),
    confidence_band = logical(), confidence_level = numeric())
  curves <- if (length(curve_rows)) do.call(rbind, curve_rows) else data.frame(
    category = character(), gene_x = character(), gene_y = character(), fit_method = character(),
    x = numeric(), fitted = numeric(), lower = numeric(), upper = numeric())
  utils::write.table(status, paste0(prefix, "_scatter_fit_status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(curves, paste0(prefix, "_scatter_fit_curves.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fits
}

# Plotting windows never subset the inputs to statistics or fits.
expression_limits <- function(values, zoom = FALSE) {
  setNames(lapply(seq_len(ncol(values)), function(i) {
    finite <- values[is.finite(values[, i]), i]
    if (!length(finite)) return(c(0, 1))
    limits <- if (zoom) as.numeric(stats::quantile(finite, c(0.01, 0.99), type = 7)) else range(finite)
    if (diff(limits) == 0) limits <- range(finite)
    if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
    limits
  }), colnames(values))
}
outside_view <- function(x, y, xlim, ylim) {
  sum(is.finite(x) & is.finite(y) & (x < xlim[1] | x > xlim[2] | y < ylim[1] | y > ylim[2]))
}
scatter_title_suffix <- function(style) {
  labels <- c(style$cohort_label, style$view_label, scatter_fit_label(style))
  labels <- labels[nzchar(labels)]
  if (length(labels)) paste0("\n", paste(labels, collapse = " | ")) else ""
}

plot_two_gene_scatter <- function(sample_by_gene, statistics, category, method,
                                  prefix, min_samples, axis_limits, style = scatter_style(), fit = NULL, coloring = NULL) {
  genes <- colnames(sample_by_gene)
  if (is.null(fit)) fit <- scatter_fit(sample_by_gene[, 1], sample_by_gene[, 2], style)
  stopifnot(length(genes) == 2L)
  keep <- is.finite(sample_by_gene[, 1]) & is.finite(sample_by_gene[, 2])
  paired <- sample_by_gene[keep, , drop = FALSE]
  n <- nrow(paired)
  status <- if (n < min_samples) "insufficient_paired_samples" else if (
    stats::sd(paired[, 1]) == 0 || stats::sd(paired[, 2]) == 0
  ) "constant_paired_expression" else "complete"
  r <- statistics$correlation[genes[1], genes[2]]
  p <- statistics$p_value[genes[1], genes[2]]
  fdr <- statistics$fdr[genes[1], genes[2]]
  utils::write.table(data.frame(
    category = category, gene_x = genes[1], gene_y = genes[2], method = method,
    n_category_samples = nrow(sample_by_gene), n_paired_samples = n,
    n_excluded_nonfinite = sum(!keep), correlation = r, p_value = p, fdr = fdr,
    status = status, stringsAsFactors = FALSE
  ), paste0(prefix, "_scatter_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  if (status != "complete") return(invisible(status))
  utils::write.table(data.frame(
    sample_id = rownames(paired), category = category,
    gene_x = genes[1], gene_y = genes[2],
    expression_x = paired[, 1], expression_y = paired[, 2],
    stringsAsFactors = FALSE
  ), paste0(prefix, "_scatter_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  grDevices::png(paste0(prefix, "_correlation_scatter.png"),
                 width = 1800 + if (is.null(coloring)) 0 else 360, height = 1600, res = 220)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(5, 5, 7, 2), oma = c(0, 0, 0, if (is.null(coloring)) 0 else 9))
  graphics::plot(paired[, 1], paired[, 2],
                 xlim = axis_limits[[1]], ylim = axis_limits[[2]],
                 xaxs = if (isTRUE(style$zoom)) "i" else "r", yaxs = if (isTRUE(style$zoom)) "i" else "r",
                 xlab = paste(genes[1], "expression"), ylab = paste(genes[2], "expression"),
                 main = "",
                 type = "n", las = 1)
  graphics::mtext(paste(genes[1], "vs", genes[2], "-", category), side = 3, line = 5, font = 2, cex = 1.1)
  graphics::mtext(sub("^\\n", "", scatter_title_suffix(style)), side = 3, line = 3.5, cex = 0.85)
  scatter_marks(paired[, 1], paired[, 2], fit, style, size = 0.85,
    point_colors = sample_point_colors(coloring, rownames(paired), style$point_color))
  if (isTRUE(style$zoom)) graphics::mtext(sprintf("%d points outside view; statistics use all %d pairs",
    outside_view(paired[, 1], paired[, 2], axis_limits[[1]], axis_limits[[2]]), n), side = 3, line = 2, cex = 0.75)
  coefficient_label <- if (method == "spearman") "Spearman rho" else "Pearson r"
  graphics::mtext(sprintf("n = %d | %s = %.3f | p = %.3g | BH FDR = %.3g",
                         n, coefficient_label, r, p, fdr), side = 3, line = 0.7, cex = 0.8)
  scatter_color_legend(coloring, style)
  invisible(status)
}

# Versioned TCGA tumor/normal donor selection. No arbitrary aliquot ranking.
select_donor_pairs <- function(counts, metadata, sample_column, category_column,
                               genes, categories, min_samples, output_dir) {
  required <- c("donor_id", "project_id", "sample_type_code")
  if (!all(required %in% names(metadata))) stop("Donor matching requires donor_id, project_id and sample_type_code metadata.")
  if (length(categories) != 2L || any(tolower(categories) == "all") || anyDuplicated(categories))
    stop("Donor matching requires exactly two explicit tissue categories; pooling is not allowed.")
  audit <- data.frame(sample_id = metadata[[sample_column]], donor_id = as.character(metadata$donor_id),
    project_id = as.character(metadata$project_id), category = metadata[[category_column]],
    sample_type_code = as.character(metadata$sample_type_code), reason = "outside_requested_categories")
  requested <- which(audit$category %in% categories)
  if (!length(requested)) stop("No samples in the requested matching categories.")
  m <- audit[requested, , drop = FALSE]
  for (field in required) {
    if (anyNA(m[[field]]) || any(!nzchar(trimws(m[[field]]))) || any(grepl("[\t\r\n]", m[[field]])))
      stop("Missing or invalid matching identity: ", field)
  }
  if (length(unique(m$project_id)) != 1L) stop("Donor matching requires one project/cohort.")
  codes <- lapply(categories, function(g) unique(m$sample_type_code[m$category == g]))
  if (any(lengths(codes) != 1L) || !setequal(unlist(codes), c("01", "11")))
    stop("Matching categories must map uniquely to primary tumor (01) and solid-tissue normal (11).")
  # Eligibility precedes intersection. Keep a common complete panel in both tissues.
  expression <- as.matrix(counts[genes, m$sample_id, drop = FALSE])
  complete <- colSums(!is.finite(expression)) == 0L
  audit$reason[requested] <- ifelse(complete, "unmatched_donor", "incomplete_requested_gene_panel")
  eligible <- m[complete, , drop = FALSE]
  if (anyDuplicated(eligible[, c("donor_id", "sample_type_code")]))
    stop("Multiple eligible samples per donor/tissue: supply a documented sample-selection policy before matching.")
  tumor <- eligible[eligible$sample_type_code == "01", , drop = FALSE]
  normal <- eligible[eligible$sample_type_code == "11", , drop = FALSE]
  donors <- sort(intersect(tumor$donor_id, normal$donor_id))
  tumor <- tumor[match(donors, tumor$donor_id), , drop = FALSE]
  normal <- normal[match(donors, normal$donor_id), , drop = FALSE]
  pairs <- data.frame(project_id = tumor$project_id, donor_id = donors,
    tumor_sample_id = tumor$sample_id, normal_sample_id = normal$sample_id,
    tumor_category = tumor$category, normal_category = normal$category)
  selected <- c(pairs$tumor_sample_id, pairs$normal_sample_id)
  audit$reason[audit$sample_id %in% selected] <- "selected"
  write <- function(x, file) utils::write.table(x, file.path(output_dir, file), sep = "\t", quote = FALSE, row.names = FALSE)
  write(pairs, "donor_pairs.tsv")
  write(audit, "donor_selection_audit.tsv")
  summary <- do.call(rbind, lapply(categories, function(g) data.frame(
    category = g, donor_matching = "required", policy = "tcga_primary_solid_normal_complete_panel_v1",
    candidate_samples = sum(m$category == g), eligible_samples = sum(eligible$category == g),
    selected_samples = sum(audit$category == g & audit$reason == "selected"), matched_donors = length(donors),
    unmatched_samples = sum(audit$category == g & audit$reason == "unmatched_donor"),
    incomplete_panel_samples = sum(audit$category == g & audit$reason == "incomplete_requested_gene_panel"),
    duplicate_policy = "error_on_multiple_eligible_samples", inference = "separate_tissue_correlations_not_paired_difference_test")))
  write(summary, "donor_matching_summary.tsv")
  if (length(donors) < min_samples) stop("Too few complete donor pairs; unmatched analysis is not substituted.")
  metadata[metadata[[sample_column]] %in% selected, , drop = FALSE]
}

run_multi_correlation <- function(counts, metadata, gene_column, sample_column,
                                  genes, category_column, categories,
                                  samples = character(), duplicate_policy = "max",
                                  correlation_method = "spearman", min_samples = 3L,
                                  update_genes = TRUE, heatmap_style = "circle",
                                  output_dir = ".", comparison_mode = "all_pairs",
                                  reference_gene = "", max_scatter_pairs = 36L,
                                  gene_order = "hierarchical", fit_method = "none",
                                  point_color = "#2369A0", point_size = 1, point_alpha = 0.6,
                                  point_shape = "circle", line_color = "#E69F00", line_width = 2,
                                  line_type = "solid", confidence_band = FALSE, color_by = "",
                                  axis_range = "shared", zoom_view = FALSE, donor_matching = "none") {
  if (length(donor_matching) != 1L || is.na(donor_matching) || !donor_matching %in% c("none", "required"))
    stop("donor_matching must be none or required.")
  if (length(axis_range) != 1L || is.na(axis_range) || !axis_range %in% c("shared", "category"))
    stop("axis_range must be shared or category.")
  if (!is.logical(zoom_view) || length(zoom_view) != 1L || is.na(zoom_view)) stop("zoom_view must be true or false.")
  style <- scatter_style(fit_method, point_color, point_size, point_alpha, point_shape,
                         line_color, line_width, line_type, confidence_band)
  if (length(gene_order) != 1L || is.na(gene_order) ||
      !gene_order %in% c("hierarchical", "requested")) stop("gene_order must be hierarchical or requested.")
  if (!comparison_mode %in% c("all_pairs", "reference_gene")) stop("Unknown comparison_mode.")
  if (length(reference_gene) != 1L || is.na(reference_gene)) stop("reference_gene must be one gene symbol.")
  if (comparison_mode == "reference_gene" && (!nzchar(reference_gene) || !reference_gene %in% genes)) {
    stop("reference_gene must be a member of the requested genes.")
  }
  if (comparison_mode == "all_pairs" && nzchar(reference_gene)) stop("reference_gene requires reference_gene mode.")
  if (length(max_scatter_pairs) != 1L || !is.finite(max_scatter_pairs) ||
      max_scatter_pairs < 1 || max_scatter_pairs > 200 || max_scatter_pairs != floor(max_scatter_pairs)) {
    stop("max_scatter_pairs must be an integer from 1 to 200.")
  }
  heatmap_style <- tolower(heatmap_style)
  if (!duplicate_policy %in% c("sum", "max")) stop("duplicate_policy must be 'sum' or 'max'.")
  if (!correlation_method %in% c("pearson", "spearman")) stop("correlation_method must be pearson or spearman.")
  if (!heatmap_style %in% c("circle", "square")) stop("heatmap_style must be circle or square.")
  if (min_samples < 3L) stop("min_samples must be at least 3.")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.table(data.frame(option = names(style), value = unlist(style, use.names = FALSE)),
    file.path(output_dir, "scatter_style.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  gene_column <- resolve_column(names(counts), gene_column, "counts")
  sample_column <- resolve_column(names(metadata), sample_column, "metadata")
  category_column <- resolve_column(names(metadata), category_column, "metadata")
  metadata[[sample_column]] <- as.character(metadata[[sample_column]])
  available_samples <- intersect(names(counts)[names(counts) != gene_column], metadata[[sample_column]])
  selected_samples <- if (length(samples)) intersect(samples, available_samples) else available_samples
  if (!length(selected_samples)) stop("No count-table sample columns match the selected metadata samples.")
  metadata <- metadata[metadata[[sample_column]] %in% selected_samples, , drop = FALSE]
  if (anyDuplicated(metadata[[sample_column]])) stop("Metadata must have exactly one row per selected sample.")
  metadata <- metadata[match(selected_samples, metadata[[sample_column]]), , drop = FALSE]

  requested <- normalize_genes(genes, use_l2p = update_genes)
  utils::write.table(requested, file.path(output_dir, "gene_normalization.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  normalized_genes <- unique(requested$normalized_gene)
  counts <- deduplicate_counts(counts, gene_column, selected_samples, duplicate_policy)
  rownames(counts) <- counts[[gene_column]]
  present_genes <- intersect(normalized_genes, rownames(counts))
  missing_genes <- setdiff(normalized_genes, present_genes)
  if (comparison_mode == "reference_gene") {
    reference_gene <- requested$normalized_gene[match(reference_gene, requested$input_gene)]
    if (!reference_gene %in% present_genes) stop("Reference gene is absent from the expression matrix.")
  }
  if (donor_matching == "required" && length(missing_genes))
    stop("Donor matching requires every requested gene in the input matrix.")
  if (length(present_genes) < 2L) stop("Fewer than two requested genes are present after normalization and filtering.")
  utils::write.table(data.frame(gene = missing_genes), file.path(output_dir, "missing_genes.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)

  if (!length(categories) || any(tolower(categories) == "all")) {
    requested_categories <- unique(c(setdiff(categories, "all"), "all"))
  } else requested_categories <- categories
  if (anyDuplicated(vapply(requested_categories, safe_name, character(1)))) {
    stop("Requested category names collide after filename sanitization.")
  }
  if (donor_matching == "required") {
    metadata <- select_donor_pairs(counts, metadata, sample_column, category_column,
      present_genes, requested_categories, min_samples, output_dir)
    selected_samples <- metadata[[sample_column]]
    style$cohort_label <- "Donor-matched"
  }
  if (zoom_view) {
    names <- vapply(requested_categories, safe_name, character(1))
    if (anyDuplicated(c(names, paste0(names, "_zoom")))) stop("Category names collide with zoom output names.")
  }
  plot_samples <- if (any(tolower(requested_categories) == "all")) selected_samples else {
    intersect(selected_samples, metadata[[sample_column]][metadata[[category_column]] %in% requested_categories])
  }
  scatter_limits <- setNames(lapply(present_genes, function(gene) {
    values <- as.numeric(counts[gene, plot_samples, drop = TRUE])
    values <- values[is.finite(values)]
    if (!length(values)) return(c(0, 1))
    limits <- range(values)
    if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
    limits
  }), present_genes)
  coloring <- prepare_color_by(metadata, sample_column, plot_samples, color_by, output_dir)
  summary_rows <- list()
  for (category in requested_categories) {
    category_samples <- if (tolower(category) == "all") selected_samples else {
      intersect(selected_samples, metadata[[sample_column]][metadata[[category_column]] == category])
    }
    status <- "complete"
    if (length(category_samples) < min_samples) status <- "insufficient_samples"
    if (status == "complete") {
      expression <- as.matrix(counts[present_genes, category_samples, drop = FALSE])
      sample_by_gene <- t(expression)
      colnames(sample_by_gene) <- present_genes
      sample_by_gene[!is.finite(sample_by_gene)] <- NA_real_
      variable <- vapply(seq_len(ncol(sample_by_gene)), function(i) {
        sum(is.finite(sample_by_gene[, i])) >= min_samples && stats::sd(sample_by_gene[, i], na.rm = TRUE) > 0
      }, logical(1))
      gene_status <- data.frame(gene = present_genes, status = ifelse(variable, "included", "insufficient_or_constant_expression"))
      if (length(missing_genes)) gene_status <- rbind(gene_status, data.frame(gene = missing_genes, status = "missing_gene"))
      utils::write.table(gene_status, file.path(output_dir, paste0(safe_name(category), "_gene_status.tsv")),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      if (comparison_mode == "reference_gene" && !variable[match(reference_gene, present_genes)]) {
        status <- "reference_gene_not_variable"
      } else if (sum(variable) < 2L) {
        status <- "fewer_than_two_variable_genes"
      } else {
        sample_by_gene <- sample_by_gene[, variable, drop = FALSE]
        statistics <- correlation_statistics(sample_by_gene, correlation_method, reference_gene, min_samples)
        order <- if (gene_order == "requested") seq_len(ncol(sample_by_gene)) else
          ordered_correlation(statistics$correlation)
        for (name in c("correlation", "p_value", "fdr")) statistics[[name]] <- statistics[[name]][order, order, drop = FALSE]
        prefix <- file.path(output_dir, safe_name(category))
        write_matrix_tsv(statistics$correlation, paste0(prefix, "_correlation_matrix.tsv"))
        write_matrix_tsv(statistics$p_value, paste0(prefix, "_p_value_matrix.tsv"))
        write_matrix_tsv(statistics$fdr, paste0(prefix, "_fdr_matrix.tsv"))
        render_scatter_outputs(sample_by_gene, statistics, category, correlation_method,
                               prefix, min_samples, scatter_limits, comparison_mode,
                               reference_gene, max_scatter_pairs, style, coloring, axis_range, zoom_view)
        plot_heatmap(statistics$correlation,
                     sprintf("Gene correlation: %s (n = %d)%s", category, length(category_samples),
                       if (donor_matching == "required") " | Donor-matched" else ""),
                     paste0(prefix, "_correlation_heatmap.png"), style = heatmap_style,
                     correlation_label = if (correlation_method == "spearman") "Spearman rho" else "Pearson r")
      }
    }
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      category = category, donor_matching = donor_matching, n_samples = length(category_samples), n_requested_genes = length(normalized_genes),
      n_present_genes = length(present_genes), n_missing_genes = length(missing_genes), status = status,
      stringsAsFactors = FALSE)
  }
  summary <- do.call(rbind, summary_rows)
  utils::write.table(summary, file.path(output_dir, "analysis_summary.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  invisible(summary)
}

scatter_panel <- function(values, pair, limits, compact = FALSE, style = scatter_style(), fit = NULL, coloring = NULL) {
  xgene <- pair$gene_x; ygene <- pair$gene_y
  if (pair$status != "complete") {
    graphics::plot.new()
    graphics::title(main = paste(xgene, "vs", ygene), cex.main = 0.8)
    graphics::text(0.5, 0.5, paste("n =", pair$n_paired_samples, "\n", pair$status), cex = 0.7)
    return(invisible(NULL))
  }
  keep <- is.finite(values[, xgene]) & is.finite(values[, ygene])
  if (is.null(fit)) fit <- scatter_fit(values[keep, xgene], values[keep, ygene], style)
  graphics::plot(values[keep, xgene], values[keep, ygene],
    xlim = limits[[xgene]], ylim = limits[[ygene]], type = "n",
    xaxs = if (isTRUE(style$zoom)) "i" else "r", yaxs = if (isTRUE(style$zoom)) "i" else "r",
    xlab = xgene, ylab = ygene, cex.axis = 0.7, cex.lab = 0.8,
    main = "", cex.main = 0.9)
  scatter_marks(values[keep, xgene], values[keep, ygene], fit, style, if (compact) 0.7 else 0.8,
    sample_point_colors(coloring, rownames(values)[keep], style$point_color))
  if (isTRUE(style$zoom)) graphics::mtext(sprintf("%d outside view",
    outside_view(values[, xgene], values[, ygene], limits[[xgene]], limits[[ygene]])),
    side = 3, line = if (compact) -1 else 1.8, cex = 0.6)
  if (!compact) graphics::mtext(paste(xgene, "vs", ygene), side = 3, line = 3, font = 2, cex = 0.9)
  if (!compact) graphics::mtext(sprintf("n=%d | %s=%.3f\np=%.3g | BH FDR=%.3g",
    pair$n_paired_samples, if (pair$method == "spearman") "rho" else "r",
    pair$correlation, pair$p_value, pair$fdr), side = 3, line = 0.2, cex = 0.65)
}

scatter_matrix <- function(values, pairs, limits, category, method, path, style = scatter_style(), fits = list(), coloring = NULL) {
  genes <- colnames(values); n <- length(genes)
  grDevices::png(path, width = max(1800, n * 340) + if (is.null(coloring)) 0 else 360, height = max(1800, n * 340), res = 180)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(n, n), mar = c(3, 3, 0.8, 0.5), oma = c(0, 0, 4, if (is.null(coloring)) 0 else 9),
                mgp = c(1.6, 0.45, 0), tcl = -0.25, cex = 1)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i == j) {
      finite <- values[is.finite(values[, i]), i]
      graphics::hist(finite, main = "", xlab = genes[i], ylab = "Count",
        col = "#B8D2E5", border = "white", xlim = limits[[genes[i]]],
        cex.axis = 0.65, cex.lab = 0.8)
      graphics::mtext(paste0(genes[i], " (n=", length(finite), ")"), side = 3, line = -1, cex = 0.7)
    } else {
      pair <- pairs[pairs$gene_x == genes[min(i, j)] & pairs$gene_y == genes[max(i, j)], , drop = FALSE]
      if (i > j) scatter_panel(values, pair, limits, compact = TRUE, style = style,
                                fit = fits[[scatter_fit_key(pair$gene_x, pair$gene_y)]], coloring = coloring) else {
        graphics::plot.new()
        label <- if (pair$status == "complete") sprintf("%s = %.3f\nn = %d\np = %.3g\nBH FDR = %.3g",
          if (method == "spearman") "rho" else "r", pair$correlation, pair$n_paired_samples, pair$p_value, pair$fdr) else
          paste("n =", pair$n_paired_samples, "\n", gsub("_", "\n", pair$status))
        graphics::text(0.5, 0.5, label, cex = 0.8)
      }
    }
  }
  graphics::mtext(paste0(paste("Gene-gene scatterplot matrix:", category),
                         scatter_title_suffix(style)), side = 3, outer = TRUE, line = 1.3, cex = 1.1)
  scatter_color_legend(coloring, style)
}

scatter_grid <- function(values, pairs, limits, category, mode, page, pages, path, style = scatter_style(), fits = list(), coloring = NULL) {
  columns <- min(3L, nrow(pairs)); rows <- ceiling(nrow(pairs) / columns)
  grDevices::png(path, width = columns * 750 + if (is.null(coloring)) 0 else 360, height = rows * 650 + 180, res = 180)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(rows, columns), mar = c(4, 4, 5, 1), oma = c(0, 0, 4, if (is.null(coloring)) 0 else 9),
                mgp = c(2, 0.6, 0), tcl = -0.25, cex = 1)
  for (i in seq_len(nrow(pairs))) scatter_panel(values, pairs[i, , drop = FALSE], limits, style = style,
    fit = fits[[scatter_fit_key(pairs$gene_x[i], pairs$gene_y[i])]], coloring = coloring)
  for (i in seq_len(rows * columns - nrow(pairs))) graphics::plot.new()
  graphics::mtext(paste0(sprintf("%s: %s | page %d/%d", if (mode == "reference_gene") "Reference gene correlations" else "Gene-pair correlations", category, page, pages), scatter_title_suffix(style)),
                  side = 3, outer = TRUE, line = 1.3, cex = 1.15)
  scatter_color_legend(coloring, style)
}

render_scatter_outputs <- function(values, statistics, category, method, prefix,
                                   min_samples, limits, mode, reference_gene, max_pairs, style = scatter_style(), coloring = NULL,
                                   axis_range = "shared", zoom_view = FALSE) {
  pairs <- cbind(category = category, statistics$pairs, stringsAsFactors = FALSE)
  utils::write.table(pairs, paste0(prefix, "_pair_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  # Compact wide data plus pair records reconstruct every plotted coordinate
  # without duplicating every sample across potentially hundreds of gene pairs.
  utils::write.table(data.frame(sample_id = rownames(values), values, check.names = FALSE),
    paste0(prefix, "_scatter_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(coloring)) {
    annotation <- coloring$annotation[match(rownames(values), coloring$annotation$sample_id), , drop = FALSE]
    utils::write.table(annotation, paste0(prefix, "_scatter_colors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  index <- pairs[, c("category", "gene_x", "gene_y", "status")]
  names(index)[4] <- "plot_status"
  index$figure <- ""
  eligible <- which(pairs$status == "complete")
  chosen <- if (ncol(values) <= 2L || (mode == "all_pairs" && ncol(values) <= 8L && nrow(pairs) <= max_pairs)) eligible else head(eligible, max_pairs)
  fits <- prepare_scatter_fits(values, pairs, chosen, style, prefix, category)
  base_prefix <- prefix
  full_limits <- if (axis_range == "shared") limits else expression_limits(values)
  for (view in c("full", if (zoom_view) "zoom")) {
    prefix <- if (view == "full") base_prefix else paste0(base_prefix, "_zoom")
    limits <- if (view == "full") full_limits else expression_limits(values, zoom = TRUE)
    style$zoom <- view == "zoom"
    style$view_label <- if (style$zoom) "ZOOM: 1-99% per gene" else
      if (axis_range == "category") "Full range within category" else ""
    if (ncol(values) == 2L) {
      pair_values <- values[, c(pairs$gene_x[1], pairs$gene_y[1]), drop = FALSE]
      status <- plot_two_gene_scatter(pair_values, statistics, category, method, prefix,
                                     min_samples, limits[colnames(pair_values)], style,
                                     fits[[scatter_fit_key(pairs$gene_x[1], pairs$gene_y[1])]], coloring)
      if (status == "complete") {
        index$plot_status <- "plotted"
        index$figure <- basename(paste0(prefix, "_correlation_scatter.png"))
      }
    } else if (mode == "all_pairs" && ncol(values) <= 8L && nrow(pairs) <= max_pairs) {
      path <- paste0(prefix, "_scatter_matrix.png")
      scatter_matrix(values, pairs, limits, category, method, path, style, fits, coloring)
      index$figure <- basename(path)
      index$plot_status <- ifelse(pairs$status == "complete", "plotted", pairs$status)
    } else {
      eligible <- which(pairs$status == "complete")
      chosen <- head(eligible, max_pairs)
      index$plot_status[eligible] <- "omitted_display_limit"
      pages <- ceiling(length(chosen) / 9)
      for (page in seq_len(pages)) {
        selected <- chosen[seq.int((page - 1L) * 9L + 1L, min(page * 9L, length(chosen)))]
        path <- paste0(prefix, "_scatter_grid_page_", sprintf("%03d", page), ".png")
        scatter_grid(values, pairs[selected, , drop = FALSE], limits, category, mode, page, pages, path, style, fits, coloring)
        index$plot_status[selected] <- "plotted"; index$figure[selected] <- basename(path)
      }
    }
    utils::write.table(index, paste0(prefix, "_scatter_plot_index.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    shown <- which(index$plot_status == "plotted")
    if (length(shown)) {
      viewport <- do.call(rbind, lapply(shown, function(i) {
        x <- pairs$gene_x[i]; y <- pairs$gene_y[i]
        data.frame(category = category, view = view, axis_range = if (style$zoom) "category_quantile_01_99" else axis_range,
          gene_x = x, gene_y = y, x_min = limits[[x]][1], x_max = limits[[x]][2],
          y_min = limits[[y]][1], y_max = limits[[y]][2], n_analyzed = pairs$n_paired_samples[i],
          n_outside_view = outside_view(values[, x], values[, y], limits[[x]], limits[[y]]),
          figure = index$figure[i])
      }))
      utils::write.table(viewport, paste0(prefix, "_scatter_viewports.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
  invisible(index)
}
