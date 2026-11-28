#!/usr/bin/env bash
# Exercise the container's public CLI and ensure its required portable outputs.
set -euo pipefail
script_dir="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(CDPATH= cd -- "${script_dir}/.." && pwd)"
image_tag="${1:-multi-correlation-analysis:local}"
root="$(mktemp -d "${TMPDIR:-/tmp}/multi-correlation-container-smoke.XXXXXX")"
output_dir="${root}/output"
"${script_dir}/run_docker.sh" "${image_tag}" "${project_dir}/test_data" "${output_dir}" \
  --counts /data/counts.tsv --metadata /data/metadata.tsv --gene-column Gene \
  --sample-column SampleID --genes "ESR1,PGR,ERBB2,MKI67,GATA3" \
  --category-column Subtype --categories "Luminal,HER2,all" --duplicate-policy sum \
  --update-genes false --output-dir /output
for path in analysis_summary.tsv run_parameters.tsv all_correlation_matrix.tsv all_correlation_heatmap.png; do
  [[ -s "${output_dir}/${path}" ]] || { printf 'Missing container artifact: %s\n' "${path}" >&2; exit 1; }
done
pair_output_dir="${root}/two-gene-output"
"${script_dir}/run_docker.sh" "${image_tag}" "${project_dir}/test_data" "${pair_output_dir}" \
  --counts /data/counts.tsv --metadata /data/metadata.tsv --gene-column Gene \
  --sample-column SampleID --genes "ESR1,PGR" \
  --category-column Subtype --categories "Luminal,HER2" --duplicate-policy sum \
  --update-genes false --output-dir /output
for category in Luminal HER2; do
  for suffix in correlation_heatmap.png correlation_scatter.png scatter_data.tsv scatter_statistics.tsv; do
    [[ -s "${pair_output_dir}/${category}_${suffix}" ]] || {
      printf 'Missing two-gene artifact: %s_%s\n' "${category}" "${suffix}" >&2; exit 1;
    }
  done
done
reference_output_dir="${root}/reference-output"
"${script_dir}/run_docker.sh" "${image_tag}" "${project_dir}/test_data" "${reference_output_dir}" \
  --counts /data/counts.tsv --metadata /data/metadata.tsv --gene-column Gene \
  --sample-column SampleID --genes "ESR1,PGR,ERBB2,MKI67,GATA3" \
  --category-column Subtype --categories "Luminal,HER2" --duplicate-policy sum \
  --comparison-mode reference_gene --reference-gene ESR1 --max-scatter-pairs 2 \
  --update-genes false --output-dir /output
for category in Luminal HER2; do
  for suffix in scatter_grid_page_001.png pair_statistics.tsv scatter_plot_index.tsv; do
    [[ -s "${reference_output_dir}/${category}_${suffix}" ]] || exit 1
  done
done
printf 'Container smoke test passed. Artifacts retained at: %s\n' "${output_dir}"
