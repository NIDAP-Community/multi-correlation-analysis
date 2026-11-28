# Multi-Correlation Analysis

A containerized R application for category-specific gene-gene correlation analysis. It accepts a normalized counts table and matching sample metadata, then writes correlation, p-value, and false-discovery-rate (FDR) matrices with a heatmap for each selected category.

This is a standalone application for command-line, HPC, and future OncoChat use. It is intentionally distinct from `multi-gene-correlations`, which correlates individual genes with a signature score.

## Example output from real data

The figure below was generated with normalized bulk RNA-seq expression from the public [TCGA-PRAD project](https://portal.gdc.cancer.gov/projects/TCGA-PRAD). It shows pooled Spearman correlations across 549 matched samples for a small prostate-expression panel (`AR`, `FOXA1`, `KLK2`, `KLK3`, `NKX3-1`, `TMPRSS2`, and `ERG`). This is a workflow demonstration, not a prognostic or clinical claim.

| Circle / bubble view (default) | Square view (`--heatmap-style square`) |
| --- | --- |
| ![TCGA-PRAD pooled prostate-expression-panel Spearman bubble correlation heatmap](docs/images/tcga_prad_prostate_panel_spearman_circle_heatmap.png) | ![TCGA-PRAD pooled prostate-expression-panel Spearman square correlation heatmap](docs/images/tcga_prad_prostate_panel_spearman_square_heatmap.png) |

The same run also produced separate category outputs for 496 primary tumor samples and 52 normal-tissue samples. Source details, parameters, sample accounting, and a reproducible command are in [the TCGA-PRAD example record](docs/examples/tcga-prad-7gene-panel.md). The repository includes only this derived figure; no TCGA input data are redistributed.

## Inputs

- Normalized expression counts in CSV or TSV format: one gene-identifier column followed by sample columns.
- Sample metadata in CSV or TSV format: a sample-ID column and a category column.
- At least two requested genes and three samples in each category.

Gene symbols are normalized with L2P by default in the container. Use `--update-genes false` when inputs are already curated or when strict literal matching is required.

## Run with Docker

Pull the published AMD64 image:

```bash
docker pull ghcr.io/nidap-community/multi-correlation-analysis:v0.1.1
```

`v0.1.1`, `latest`, and `b963f8d` resolve to the validated release image at `sha256:c0dbdf4627cb8f749792233570d5a25bac93d5bf2fb9cc8026ca5c33855b7db5`. Prefer `v0.1.1` for reproducible use; `latest` is provided for convenience.

Build a local AMD64 image:

```bash
container/build_docker.sh multi-correlation-analysis:local
```

Run it with explicit data and output mounts:

```bash
docker run --rm --platform linux/amd64 \
  -v /path/to/data:/data:ro \
  -v /path/to/output:/output \
  multi-correlation-analysis:local \
  --counts /data/counts.tsv \
  --metadata /data/metadata.tsv \
  --gene-column Gene \
  --sample-column SampleID \
  --genes "ESR1,PGR,ERBB2,MKI67,GATA3" \
  --category-column Subtype \
  --categories "Luminal,HER2,all" \
  --duplicate-policy sum \
  --correlation-method spearman \
  --heatmap-style circle \
  --output-dir /output
```

`--categories all` analyzes every selected sample in addition to any named category. `--samples` accepts a comma-separated list or a file with one sample ID per line. For duplicate gene rows, use `sum` for RNA-seq-style counts and `max` for probe-style microarray data.

`--heatmap-style circle` is the default bubble view: circle area represents correlation magnitude and color represents direction. Use `--heatmap-style square` for the same data and labels in a colored-square matrix. Both retain coefficient labels. Gene ordering defaults to hierarchical clustering within each category; `--gene-order requested` overrides clustering and uses the order in `--genes` on both axes and in the exported matrices. The Benjamini-Hochberg FDR matrix is always written as a separate output.

## Input file formats

Counts are a CSV or TSV table with one row per gene and a gene-identifier column followed by numeric sample columns. Metadata are a CSV or TSV table with the matching sample identifiers and one or more category columns. Names are resolved case-insensitively, but each selected sample ID must occur in both input tables.

For example:

```text
Gene,S01,S02,S03
ESR1,10.2,11.4,8.7
PGR,5.1,6.3,4.8
```

```text
SampleID,Subtype
S01,Luminal
S02,Luminal
S03,HER2
```

## Outputs

The working branch adds the modes below. They are **not included in the
published v0.1.1 image**; build a new image from this source to use them.

### Comparison modes

- `--comparison-mode all_pairs` (default): test each unique gene pair.
- `--comparison-mode reference_gene --reference-gene STC1`: test STC1 against
  each other requested gene. STC1 must be included in `--genes`. A missing or
  non-variable reference does not trigger a substitute reference or all-pairs run.

For example, use `--genes STC1,FLT4,ESR1,PGR --comparison-mode reference_gene
--reference-gene STC1 --categories Primary,Normal` with validated input tissue
labels to produce separate reference-gene grids. These flags accompany the
existing required counts/metadata and column flags. For all-pairs matrices,
use the same genes with `--comparison-mode all_pairs` and no reference.

BH correction covers **all valid tested comparisons in the chosen mode within
one category**, independently of plot limits. Reference mode therefore has a
different testing family from all-pairs mode. Non-reference pairs are NA in
reference-mode matrices. Pair-specific minimum sample count and variation are
required for each test; invalid comparisons have an explicit status and NA
statistics. No between-category comparison test or automatic pooling is added.

### Figures

- Two eligible genes: the existing `<category>_correlation_scatter.png`.
- All-pairs with 3–8 eligible genes and no display truncation:
  `<category>_scatter_matrix.png`. Diagonal cells show per-gene distributions,
  lower cells show scatterplots, and upper cells show pair-specific n,
  Pearson r/Spearman rho, p-value and BH FDR.
- Reference mode and larger panels: `<category>_scatter_grid_page_001.png`,
  etc., with up to nine panels per page. The reference gene is always x.
- Existing `<category>_correlation_heatmap.png` remains available. Both styles
  now use an explicit fixed scale: blue at -1, white at 0, red at +1. A labeled
  color legend is always shown with ticks at -1, -0.5, 0, 0.5 and 1. Missing or
  untested cells are grey and labeled NA. Coefficients are never row-scaled or
  mapped to each panel's observed minimum/maximum. Circle area represents the
  absolute coefficient. Rendering uses base R consistently in every environment.

`--max-scatter-pairs 36` limits displayed pairs per category (range 1–200).
Eligible pairs are displayed in requested-gene order, never selected by their
p-value or correlation strength. If the limit is smaller than a small panel's
pair count, grids replace its full matrix. **All tested numerical results are
retained**, including undisplayed pairs. The plot index records omissions.
Axes retain input expression units and consistent per-gene ranges across the
requested groups. No fitted line or extra transformation is added. A diagonal
histogram uses all finite values for that gene; off-diagonal panels use only
finite pairs, so their sample counts may differ.

### Tables and provenance

Each analyzed category writes correlation, p-value and FDR matrices plus:

- `<category>_pair_statistics.tsv`: every selected pair, n, exclusions, method,
  statistics, status, FDR family and the number of valid tests in that family.
- `<category>_scatter_expression.tsv`: sample IDs and exact expression values
  after existing preprocessing. Pairwise finite filtering reconstructs every
  plotted coordinate without duplicating large datasets for every pair.
- `<category>_scatter_plot_index.tsv`: the figure for each pair, invalid-pair
  status or `omitted_display_limit`.
- `<category>_gene_status.tsv`: included, missing and insufficient/constant genes.

Two-gene runs also retain `_scatter_data.tsv` and `_scatter_statistics.tsv` for
compatibility. A reduced panel can produce a two-gene plot; all removed genes
remain explicit in the gene-status and summary tables. A constant reference
is reported as `reference_gene_not_variable` without substituting another test.

The existing `analysis_summary.tsv`, `gene_normalization.tsv`, `missing_genes.tsv`
and CLI `run_parameters.tsv` remain. Use a fresh output directory for each run.
The generic OncoChat output adapter has separate figure/file size limits;
clients must report any transport-level skipped-output warnings as well.

## Local validation

Run the compact representative fixture:

```bash
bash scripts/run_rscript_project.sh scripts/smoke_test.R
bash scripts/run_rscript_project.sh scripts/test_scatterplots.R
bash scripts/run_rscript_project.sh scripts/test_comparison_modes.R
bash scripts/run_rscript_project.sh scripts/test_scatter_style.R
bash scripts/run_rscript_project.sh scripts/test_color_by.R
bash scripts/run_rscript_project.sh scripts/test_heatmap_scale.R
```

After building the image, validate its public container interface:

```bash
bash container/smoke_test.sh multi-correlation-analysis:local
```

## Local R workflow (`renv`)

The tracked `renv.lock` pins the local R package set. It is intentionally not auto-activated, so command-line and container execution remain predictable.

```bash
Rscript --vanilla -e 'install.packages("renv", repos = "https://cloud.r-project.org")'
Rscript --vanilla -e 'renv::restore(project = ".", prompt = FALSE)'
bash scripts/run_rscript_project.sh scripts/smoke_test.R
```

The lockfile includes the exact L2P tarball URL. On macOS, restoring L2P from source requires a configured compiler toolchain and any applicable Xcode license acceptance; the supported AMD64 container already supplies L2P.

## HPC with Apptainer or Singularity

Pull the published GHCR image, then bind input and output directories explicitly:

```bash
singularity pull multi-correlation-analysis.sif \
  docker://ghcr.io/nidap-community/multi-correlation-analysis:latest

singularity run \
  --bind /path/to/data:/data:ro \
  --bind /path/to/output:/output \
  multi-correlation-analysis.sif \
  --counts /data/counts.tsv --metadata /data/metadata.tsv \
  --gene-column Gene --sample-column SampleID \
  --genes "ESR1,PGR,ERBB2,MKI67,GATA3" \
  --category-column Subtype --categories "Luminal,HER2,all" \
  --output-dir /output
```

## Container contract

The published `v0.1.1` image targets `linux/amd64`, uses `/data` as read-only input, and uses `/output` as writable output. It passed `container/smoke_test.sh` with the included representative fixture before publication.

## Requirements

- R 4.5.x (the container uses `rocker/r-ver:4.5.2`)
- Base R graphics for both heatmap styles, including fixed correlation colors and legend
- L2P for automatic gene-symbol updates
- Docker, Apptainer, or Singularity for container execution

## Citation and provenance

This standalone application preserves the user-facing intent of the released Multi-Correlation Analysis Template Hub v5 (`ri.vector.main.template.135bc29e-541d-48a0-a14b-84972f614d5c`). It corrects the original template's reshape issue and persists correlation, p-value, and FDR outputs.

## License and support

This software is provided as-is for research use. Please report issues at [NIDAP-Community/multi-correlation-analysis](https://github.com/NIDAP-Community/multi-correlation-analysis/issues).

## Version

**Current version:** 0.1.1

**Base image:** `rocker/r-ver:4.5.2`

**Template reference:** v5

### User-selected gene order

Use `--gene-order requested --genes STC1,FLT4,PTEN,SPRY2,CKM` to keep that
sequence in the bubble/square heatmaps and coefficient/p-value/FDR matrices.
The default is `--gene-order hierarchical`, which clusters each group
independently using distance `1 - correlation`. Where clustering cannot run
(for example, incomplete matrices in reference mode), input order is retained.

Requested order follows the existing gene normalization and deduplication;
missing or constant genes remain excluded and documented in the status tables.
Changing this option alone never changes tested pairs, coefficients, p-values
or BH adjustment. Scatterplots already follow the supplied gene list; their
display cap and pair selection are unchanged by `gene_order`.

All figure footers are omitted. Axis labels, method/statistics annotations,
titles and the fixed -1 to +1 heatmap legend remain. Expression-scale and
multiple-testing details belong in the accompanying results/report.

### Scatterplot appearance and optional fits

All scatterplot layouts accept these optional parameters. CLI names use
hyphens; MCP names use underscores (for example, `fit_method`).

| CLI parameter | Default | Options |
|---|---|---|
| `--fit-method` | `none` | `none`, `linear`, `loess` |
| `--point-color` | `#2369A0` | `#RRGGBB` hex color |
| `--point-size` | `1` | Relative size multiplier, 0.2–3 |
| `--point-alpha` | `0.6` | Opacity, 0.05–1 |
| `--point-shape` | `circle` | `circle`, `square`, `triangle`, `diamond` |
| `--line-color` | `#E69F00` | `#RRGGBB` hex color; also used for the band |
| `--line-width` | `2` | 0.5–5 |
| `--line-type` | `solid` | `solid`, `dashed` |
| `--confidence-band` | `false` | `true`/`false`; requires a linear or LOESS fit |

For example, append these options to the input/cohort arguments:

```bash
--fit-method linear --confidence-band true \
--point-color '#009E73' --point-shape diamond --point-size 1.2 \
--point-alpha 0.5 --line-color '#E69F00' --line-width 2 --line-type dashed
```

Fits model plotted y-expression as a function of x-expression using the same
finite sample pairs as the scatterplot. They never change the requested
correlation method, p-values or FDR. Choosing a linear fit with Spearman
correlation does not transform the expression or change rho to Pearson r.
The fit label appears in the figure title; no footer is added. Default dots
retain the blue color, with opacity standardized to 0.6 across layouts.

Linear fits use ordinary least squares. Bands are pointwise 95% confidence
intervals for the fitted mean, not prediction intervals, correlation intervals
or simultaneous bands. LOESS uses degree 1, span 0.75 and Gaussian family;
its bands use prediction standard errors and approximate residual degrees of
freedom. See the R documentation for [linear-model prediction](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/predict.lm.html)
and [LOESS prediction](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/predict.loess.html).

Curves are evaluated at 200 points within each pair's observed x range, without
extrapolation. Existing shared data-axis limits are preserved, so bands may be
clipped at the plotting boundary. LOESS requires at least five finite pairs
and four distinct x values; above 5,000 pairs it is omitted to bound its
quadratic standard-error workspace. No subsampling or fallback fit occurs.
Numerically unstable LOESS fits, nonfinite predictions and other fit failures
leave the points visible, mark the panel as `Fit unavailable`, and record the
reason. Warnings are retained. Constant/unavailable correlation pairs keep
the existing exclusion policy.

Only displayed pairs are fitted; the full correlation test family is unchanged.
`scatter_style.tsv` records effective styling for direct R and CLI runs.
Each category exports `_scatter_fit_status.tsv` and `_scatter_fit_curves.tsv`
with method, sample count, fit status/warnings, confidence-band status and exact
curve/band coordinates. With no fit, the status is `not_requested` and the curve
table is empty. The OncoChat stage-out exposes a bounded `scatter_fit_summary`
and packages both tables. These interface changes remain pending deployment.

### Color points by sample metadata

`--color-by response` (MCP: `"color_by": "response"`) colors points using a
categorical column in the metadata file. Default is empty: use `point_color`.
For OncoChat, add that exact alias to every long-format cohort SQL row alongside
`sample_id`, `gene_symbol`, `normalized_expression`, and `group_label`.
The stage-in adapter carries only the selected annotation, checks consistency
across each sample's gene rows, and rejects missing columns or conflicting
values (including a mixture of null and non-null labels for one sample).
Reserved expression/identity/group column names cannot be reused as the
extra annotation. Select the field using an approved definition and source;
coloring does not infer treatment response from expression.

The option supports up to eight nonmissing categorical labels, each at most
80 characters. Colors are assigned in sorted label order and remain identical
across all requested groups and panels in that run. A separate legend is
provided for individual plots, matrices and grids. Missing/blank values remain
in the analysis and are gray; all-missing fields yield a gray-only legend.
The selected metadata color overrides `point_color`; size, opacity and shape
still apply. Heatmap colors continue to represent correlation coefficients.

Coloring does not split the tests or fitted lines: every correlation, p-value,
FDR and curve still uses all eligible paired samples within its analysis
category. To test response-specific relationships, explicitly define those
analysis categories instead. Counts in the exported legend describe selected
samples across the requested groups, not pair-specific finite observations.

`scatter_color_legend.tsv` records the palette and counts;
`scatter_color_metadata.tsv` maps each sample ID to its original label,
missingness flag and color. Each category also exports `_scatter_colors.tsv`
for alignment with `_scatter_expression.tsv`. OncoChat returns the bounded
`scatter_color_summary` and packages these files. Staged metadata is read as
text so labels such as `01` and `1` stay distinct; literal `NA` remains a label,
whereas null/blank is missing. Selected metadata sample IDs must be unique.
No response annotation has been verified or added for the BRCA demonstration;
response-colored tests and previews use explicitly synthetic data.

Deployment requires the matching analysis, stage-in and stage-out images plus
the updated Fargate launcher and pending manifest. The launcher sends
`CORRELATION_COLOR_BY` to stage-in and `--color-by` to the analysis container.

### Full-range and zoomed scatterplot views

`--axis-range shared` (default) keeps matching gene axes across the requested
categories, making tumor/normal comparisons easier. `--axis-range category`
uses each category's full observed gene range instead. Both retain all points.

`--zoom-view true` adds separate, labeled zoom figures alongside the full-range
figures. Zoom limits are the 1st and 99th percentiles of each gene's finite
values within the category (R quantile type 7). These are per-gene limits, not
a claim that exactly 98% of pairs are visible. Degenerate quantiles fall back
to the full observed range. Points outside the window are clipped only for
display; every statistic and fitted line still uses all eligible observations.
Each zoom panel reports how many paired observations fall outside its window.
No outliers are removed or winsorized, and no fit is recalculated for the zoom.

MCP parameter names are `axis_range` and `zoom_view` (default `false`).
Full-range files keep their original names. Additional views insert `_zoom`
after the category name. Each view exports `_scatter_viewports.tsv` with
gene-pair bounds, analyzed sample count, outside-view count and figure name.
The stage-out returns `scatter_view_summary` and packages both views. Heatmaps
retain coefficient scales; these options affect scatterplot axes only.

Full-range plots are the primary comparison view. A zoom is supplementary,
especially when isolated high-expression values compress the main cluster.
Zoom limits may differ between categories and should not be used to compare
absolute expression ranges across tissues. Image limits in the stage-out
still apply; inspect `skipped_outputs` for large requests with many categories.

### Explicit donor-matched tumor/normal cohorts

`--donor-matching none|required` (MCP `donor_matching`, default `none`) controls
cohort selection. `none` preserves the existing eligible-sample workflow; it
does not imply donors are independent between groups. Ask users to choose when
a tumor/normal comparison is ambiguous. "Paired" or "same patients" requests
require matching; never silently fall back to `none` after a failure.

The first `required` policy is
`tcga_primary_solid_normal_complete_panel_v1`. It requires exactly two explicit
categories, mapping uniquely to TCGA primary tumor `01` and solid-tissue normal
`11`, within one project. The metadata TSV must add `donor_id`, `project_id` and
`sample_type_code`; read codes as text to preserve leading zeros. For OncoChat,
cohort SQL must return these three additional aliases on every gene/sample row,
joined from verified sample/material/donor metadata. The stage-in checks that
each sample has consistent identities and carries them into the metadata file.
The analysis validates the supplied metadata; it does not independently query
the database or prove upstream QC/release eligibility.

Selection proceeds before correlations, color legends or axis calculations:

1. Restrict to the two requested tissue categories. Each requested gene must
   exist in the matrix; a missing gene stops the run.
2. Exclude samples without finite values for the entire requested gene panel.
3. Require one eligible sample per donor/tissue. Multiple candidates stop the
   run: resolve them upstream using a documented, approved selection policy.
   The application never ranks aliquots or chooses the smallest sample ID.
4. Retain only donors with both tissues. Fewer than `min_samples` complete
   pairs stops the run; no unmatched fallback occurs.

This common complete-panel cohort ensures that missing values cannot silently
change donor membership between gene pairs or tissues. Donors are matched by
identity, not by stage or other clinical attributes; matching does not imply
same biospecimen, aliquot, collection time or identical tissue composition.
The first policy does not generalize TCGA codes to other datasets or tissues.

`donor_pairs.tsv` records donor/project and the chosen tumor and normal sample
IDs. `donor_selection_audit.tsv` records every submitted candidate and its
selection/exclusion reason. `donor_matching_summary.tsv` reports candidate,
eligible, matched, unmatched and incomplete-panel counts and policy. The
stage-out exposes this summary and packages the tables. Counts cover the
submitted candidates, not samples already excluded upstream by SQL or QC.

Figures are labeled donor-matched. Correlations and fitted curves are still
calculated separately within each tissue. This is not a paired test of the
difference between tissue correlations or a paired differential-expression
analysis. All gene comparisons in the selected family retain their existing
within-tissue multiple-testing correction. Changing the donor cohort can change
the resulting correlations; this is a scientific selection, unlike zooming.

Deployment requires matching analysis, stage-in and stage-out images, the shim
update that passes `CORRELATION_DONOR_MATCHING`, and promotion of the pending
manifest. Registration or a local preview alone does not establish availability.
