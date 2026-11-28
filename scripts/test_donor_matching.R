args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
source(file.path(dirname(dirname(normalizePath(script))), "R", "multi_correlation.R"))
root <- if (length(args)) args[1] else tempfile("donor-matching-")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
set.seed(719)
ids <- c(paste0("T", 1:6), paste0("N", 1:6))
meta <- data.frame(SampleID = ids, Group = rep(c("Tumor", "Normal"), each = 6),
  donor_id = c(paste0("D", 1:6), paste0("D", 1:5), "D7"), project_id = "P1",
  sample_type_code = rep(c("01", "11"), each = 6))
counts <- data.frame(Gene = c("G1", "G2", "G3"), matrix(rnorm(36), nrow = 3), check.names = FALSE)
names(counts)[-1] <- ids
run <- function(name, mode = "required", md = meta, ct = counts, categories = c("Tumor", "Normal"), genes = c("G1", "G2", "G3")) {
  out <- file.path(root, name)
  run_multi_correlation(ct, md, "Gene", "SampleID", genes, "Group", categories,
    donor_matching = mode, update_genes = FALSE, output_dir = out, fit_method = "linear", zoom_view = TRUE)
  out
}
read <- function(out, name) read.delim(file.path(out, name), check.names = FALSE)
matched <- run("matched", md = meta[12:1, ])
pairs <- read(matched, "donor_pairs.tsv")
stopifnot(identical(pairs$donor_id, paste0("D", 1:5)), identical(pairs$tumor_sample_id, paste0("T", 1:5)),
          identical(pairs$normal_sample_id, paste0("N", 1:5)))
summary <- read(matched, "donor_matching_summary.tsv")
stopifnot(all(summary$selected_samples == 5), all(summary$unmatched_samples == 1))
for (group in c("Tumor", "Normal")) {
  stat <- read(matched, paste0(group, "_pair_statistics.tsv"))
  stopifnot(all(stat$n_paired_samples == 5))
  subset_ids <- if (group == "Tumor") paste0("T", 1:5) else paste0("N", 1:5)
  expected <- cor(as.numeric(counts[1, subset_ids]), as.numeric(counts[2, subset_ids]), method = "spearman")
  stopifnot(isTRUE(all.equal(stat$correlation[stat$gene_x == "G1" & stat$gene_y == "G2"], expected)))
}
# Matching excludes incomplete samples before intersecting donors; the partner
# remains an unmatched exclusion, so every retained pair has the same donors.
sparse <- counts; sparse[1, "T5"] <- NA
out <- run("sparse", ct = sparse)
audit <- read(out, "donor_selection_audit.tsv")
stopifnot(nrow(read(out, "donor_pairs.tsv")) == 4,
          audit$reason[audit$sample_id == "T5"] == "incomplete_requested_gene_panel",
          audit$reason[audit$sample_id == "N5"] == "unmatched_donor")
# Complete-panel selection is independent of whether a gene is displayed.
for (name in c("Tumor", "Normal")) stopifnot(all(read(out, paste0(name, "_pair_statistics.tsv"))$n_paired_samples == 4))
plain <- run("none", "none", md = meta[, c("SampleID", "Group")])
stopifnot(!file.exists(file.path(plain, "donor_pairs.tsv")), all(read(plain, "analysis_summary.tsv")$n_samples == 6))
bad <- function(name, ...) stopifnot(inherits(try(run(name, ...), silent = TRUE), "try-error"))
bad("no-identities", md = meta[, c("SampleID", "Group")])
bad("all", categories = "all")
bad("missing-gene", genes = c("G1", "G2", "MISSING"))
multiple <- meta; multiple$donor_id[6] <- "D1"; bad("multiple", md = multiple)
mixed <- meta; mixed$project_id[1] <- "P2"; bad("mixed", md = mixed)
wrong <- meta; wrong$sample_type_code[1] <- "06"; bad("wrong-tissue", md = wrong)
wrong <- meta; wrong$donor_id[1] <- NA; bad("missing-donor", md = wrong)
few <- meta; few$donor_id[9:12] <- paste0("X", 9:12); bad("too-few", md = few)
bad("unknown-mode", mode = "automatic")
cat("Donor matching: exact pairs, complete-panel eligibility, statistics and fail-closed checks passed.\n")
