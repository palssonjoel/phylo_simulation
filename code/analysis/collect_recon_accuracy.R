#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# -------------------------------------------------------------------------
# Usage:
#
# Rscript collect_reconstruction_accuracy.R output/sim_10y_10s
# -------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop(
    "Usage: Rscript collect_reconstruction_accuracy.R ",
    "<simulation_root>"
  )
}

simulation_root <- normalizePath(
  args[[1]],
  mustWork = TRUE
)

output_dir <- file.path(
  simulation_root,
  "results",
  "recon_accuracy"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# -------------------------------------------------------------------------
# Find files while excluding the output directory
# -------------------------------------------------------------------------

find_reconstruction_files <- function(
    simulation_root,
    pattern,
    output_dir
) {
  files <- list.files(
    path = simulation_root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  
  if (length(files) == 0) {
    return(character(0))
  }
  
  files_normalized <- normalizePath(
    files,
    mustWork = FALSE
  )
  
  output_normalized <- normalizePath(
    output_dir,
    mustWork = FALSE
  )
  
  output_prefix <- paste0(
    output_normalized,
    .Platform$file.sep
  )
  
  files[
    !startsWith(
      files_normalized,
      output_prefix
    )
  ]
}

# -------------------------------------------------------------------------
# Read and combine files of one type
# -------------------------------------------------------------------------

read_and_combine <- function(
    files,
    file_type
) {
  if (length(files) == 0) {
    message(
      "No files found for ",
      file_type
    )
    
    return(tibble())
  }
  
  data_list <- lapply(
    files,
    function(file_path) {
      message(
        "Reading ",
        file_path
      )
      
      data <- read_csv(
        file_path,
        show_col_types = FALSE,
        progress = FALSE
      )
      
      data <- as_tibble(data)
      
      # Keep track of the source reconstruction.
      data <- data |>
        mutate(
          source_file = file_path,
          .before = 1
        )
      
      # Add analysis_id if it is not already present.
      if (!"analysis_id" %in% names(data)) {
        filename <- basename(file_path)
        
        suffix <- paste0(
          "_",
          file_type,
          ".csv"
        )
        
        analysis_id <- sub(
          paste0(
            suffix,
            "$"
          ),
          "",
          filename
        )
        
        data <- data |>
          mutate(
            analysis_id = analysis_id,
            .after = 1
          )
      }
      
      data
    }
  )
  
  bind_rows(data_list)
}

# -------------------------------------------------------------------------
# Collect node-level reconstruction results
# -------------------------------------------------------------------------

node_files <- find_reconstruction_files(
  simulation_root = simulation_root,
  pattern = "_node_results\\.csv$",
  output_dir = output_dir
)

all_node_results <- read_and_combine(
  files = node_files,
  file_type = "node_results"
)

if (nrow(all_node_results) > 0) {
  node_output_path <- file.path(
    output_dir,
    "all_node_results.csv"
  )
  
  write_csv(
    all_node_results,
    node_output_path,
    na = "NA"
  )
  
  message(
    "Wrote ",
    node_output_path,
    " with ",
    nrow(all_node_results),
    " rows"
  )
}

# -------------------------------------------------------------------------
# Collect tree-level summaries
# -------------------------------------------------------------------------

summary_files <- find_reconstruction_files(
  simulation_root = simulation_root,
  pattern = "_summary\\.csv$",
  output_dir = output_dir
)

all_summaries <- read_and_combine(
  files = summary_files,
  file_type = "summary"
)

if (nrow(all_summaries) > 0) {
  summary_output_path <- file.path(
    output_dir,
    "all_summaries.csv"
  )
  
  write_csv(
    all_summaries,
    summary_output_path,
    na = "NA"
  )
  
  message(
    "Wrote ",
    summary_output_path,
    " with ",
    nrow(all_summaries),
    " rows"
  )
}

# -------------------------------------------------------------------------
# Collect proximal or migration-transition results
# -------------------------------------------------------------------------

proximal_files <- find_reconstruction_files(
  simulation_root = simulation_root,
  pattern = "_prox_results\\.csv$",
  output_dir = output_dir
)

all_prox_results <- read_and_combine(
  files = proximal_files,
  file_type = "prox_results"
)

if (nrow(all_prox_results) > 0) {
  prox_output_path <- file.path(
    output_dir,
    "all_prox_results.csv"
  )
  
  write_csv(
    all_prox_results,
    prox_output_path,
    na = "NA"
  )
  
  message(
    "Wrote ",
    prox_output_path,
    " with ",
    nrow(all_prox_results),
    " rows"
  )
}

# -------------------------------------------------------------------------
# Final message
# -------------------------------------------------------------------------

message("")
message("Finished.")
message(
  "Output directory: ",
  output_dir
)