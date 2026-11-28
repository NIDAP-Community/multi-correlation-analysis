# Changelog

## Unreleased

- Add optional categorical `color_by` metadata, shared palettes and legends in
  every scatterplot layout. Preserve missing labels in gray and leave all
  correlations/fits unchanged. Export sample-color mappings and level counts.
- Preserve text metadata labels and reject duplicate selected sample IDs.

- Add optional linear/LOESS fits and fitted-mean confidence bands to all
  scatterplot layouts, independent of correlation testing. Export fit status,
  warnings and curve coordinates; retain points when fitting is unavailable.
- Add point color, size, opacity and shape plus line color, width and type.
  Keep blue dots and no fit by default; standardize dot opacity at 0.6.

- Add `--gene-order requested` to override hierarchical heatmap ordering with
  the supplied gene list; record the choice in run parameters.
- Remove explanatory footers from all heatmaps and scatterplot layouts,
  preserving axis labels, statistics and legends.

- Fix heatmap colors to blue (-1), white (0), red (+1), with a visible labeled
  legend in both circle and square styles. Use one base-R renderer so optional
  package availability cannot change scale, direction or legend behavior.
- Regenerate BRCA heatmap previews from saved numerical matrices; statistics
  and earlier evidence artifacts remain unchanged.

- Add explicit all-pairs and reference-gene comparison modes. Apply BH
  correction across valid tested pairs in the selected mode within each group.
- Add scatterplot matrices for 3–8 eligible genes and paginated grids for
  reference-gene/larger panels; retain full results when display is capped.
- Export complete pair statistics, compact plot expression, a plot index and
  gene exclusion statuses. Validate the reference and reject unknown CLI options.
- Enforce the requested minimum paired sample count in statistical testing.

- Add per-category scatterplots for exactly two requested genes, preserving
  the existing heatmaps and correlation/p-value/FDR matrices.
- Export plotted sample coordinates and paired-sample/exclusion statistics.
  Reuse the correlation matrices' statistics and share axis ranges across groups.
- Treat nonfinite expression consistently as missing for both statistics and
  plotting. Skip plots with insufficient paired observations or constant values.
- Add deterministic Pearson/Spearman, missingness, panel and output-packaging
  checks. The published v0.1.1 image and OncoChat deployment are unchanged.

## 0.1.1 — 2026-10-25

- Adds a selectable correlation-heatmap style: the circle/bubble view is now the default, and `--heatmap-style square` retains the colored-square alternative.
- Fixes the default `max` duplicate-gene policy so its representative row retains the original sample-column names.

## 0.1.0 — 2026-10-25

- Initial standalone implementation of category-specific gene-gene correlation analysis.
- Adds L2P-assisted gene normalization, duplicate-gene policies, correlation/p-value/FDR matrices, heatmaps, a fixture smoke test, and an AMD64 OCI container contract.
- Published the validated AMD64 OCI image to GHCR with `v0.1.0`, `latest`, and immutable source tag `52f5c9f`.
