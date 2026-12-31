#!/usr/bin/env Rscript

# Combine per-simulation sampled-tree count outputs.
#
# Usage:
#   Rscript combine_sampled_tree_counts.R /path/to/sim_10y_10s

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1) {
  stop("Usage: Rscript combine_sampled_tree_counts.R <simulation_root>")
}

simulation_root <- normalizePath(arguments[[1]], mustWork = TRUE)
results_dir <- file.path(
  simulation_root,
  "results",
  "migration_counts",
  "sim_sampled_counts"
)

input_files <- list.files(
  results_dir,
  pattern = "^sampled_tree_counts_sim_[0-9]+\\.csv$",
  full.names = TRUE
)

if (length(input_files) == 0) {
  stop("No per-simulation sampled-tree count files found in ", results_dir)
}

combined <- lapply(input_files, function(path) {
  read_csv(path, show_col_types = FALSE)
}) |>
  bind_rows() |>
  arrange(simulation, sampling_scheme, draw, origin, destination)

out_dir <- results_dir <- file.path(
  simulation_root,
  "results",
  "migration_counts"
)

output_path <- file.path(out_dir, "sampled_tree_counts.csv")
write_csv(combined, output_path, na = "NA")
message("Wrote ", nrow(combined), " rows to ", output_path)
