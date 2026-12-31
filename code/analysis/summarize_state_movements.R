#!/usr/bin/env Rscript

# Calculate forward-time migration counts from Nosoi simulation state tables.
#
# Usage:
#   Rscript summarize_migration_counts.R /path/to/sim_10y_10s
#   Rscript summarize_migration_counts.R /path/to/sim_10y_5s 1,2,3
#
# Output:
#   <simulation_root>/results/migration_counts/full_simulation_counts.csv
#   <simulation_root>/results/migration_counts/processing_errors.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(nosoi)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1 || length(arguments) > 2) {
  stop(
    "Usage: Rscript summarize_migration_counts.R ",
    "<simulation_root> [simulation_id or comma-separated IDs]"
  )
}

simulation_root <- normalizePath(arguments[[1]], mustWork = TRUE)
requested_simulations <- if (length(arguments) == 2) {
  requested <- strsplit(arguments[[2]], ",", fixed = TRUE)[[1]]
  requested <- trimws(requested)
  requested[nzchar(requested)]
} else {
  NULL
}

results_dir <- file.path(
  simulation_root,
  "results",
  "migration_counts"
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

calc_moves <- function(state_table) {
  state_table |>
    arrange(hosts.ID, time.from, time.to) |>
    group_by(hosts.ID) |>
    mutate(
      origin = state,
      destination = lead(state)
    ) |>
    ungroup() |>
    filter(
      !is.na(origin),
      !is.na(destination),
      origin != destination
    ) |>
    count(origin, destination, name = "true_counts")
}

simulation_directories <- tibble(
  path = list.dirs(
    simulation_root,
    full.names = TRUE,
    recursive = FALSE
  )
) |>
  mutate(simulation = basename(path)) |>
  filter(grepl("^[0-9]+$", simulation)) |>
  arrange(as.integer(simulation))

if (!is.null(requested_simulations)) {
  simulation_directories <- simulation_directories |>
    filter(simulation %in% requested_simulations)
}

if (nrow(simulation_directories) == 0) {
  stop("No requested numbered simulation directories found under ", simulation_root)
}

count_results <- list()
processing_errors <- list()

for (simulation_index in seq_len(nrow(simulation_directories))) {
  simulation <- simulation_directories$simulation[[simulation_index]]
  simulation_dir <- simulation_directories$path[[simulation_index]]
  
  message("Processing simulation ", simulation)
  
  tryCatch({
    simulation_object <- readRDS(
      file.path(simulation_dir, "reduced_nosoi_sim.rds")
    )
    
    state_table <- getTableState(simulation_object) |>
      filter(
        !is.na(state),
        !is.na(time.from),
        !is.na(time.to),
        time.to >= time.from
      )
    
    state_names <- sort(unique(as.character(state_table$state)))
    if (length(state_names) < 2) {
      stop("Fewer than two states found in the simulation state table")
    }
    
    all_routes <- expand_grid(
      origin = state_names,
      destination = state_names
    ) |>
      filter(origin != destination)
    
    observed_moves <- calc_moves(state_table)
    
    count_results[[length(count_results) + 1]] <- all_routes |>
      left_join(observed_moves, by = c("origin", "destination")) |>
      mutate(
        simulation = as.integer(simulation),
        true_counts = replace_na(true_counts, 0L),
        .before = 1
      )
  }, error = function(error) {
    processing_errors[[length(processing_errors) + 1]] <<- tibble(
      simulation = as.integer(simulation),
      error = conditionMessage(error)
    )
    warning(
      "Skipping simulation ", simulation, ": ",
      conditionMessage(error),
      call. = FALSE
    )
  })
}

full_simulation_counts <- bind_rows(count_results) |>
  arrange(simulation, origin, destination)

errors <- bind_rows(processing_errors)

write_csv(
  full_simulation_counts,
  file.path(results_dir, "full_simulation_counts.csv"),
  na = "NA"
)

#write_csv(
#  errors,
#  file.path(results_dir, "processing_errors.csv"),
#  na = "NA"
#)

message(
  "Wrote ", nrow(full_simulation_counts),
  " route counts to ",
  file.path(results_dir, "full_simulation_counts.csv")
)
if (nrow(errors) > 0) {
  message("Skipped ", nrow(errors), " simulation(s); see processing_errors.csv")
}