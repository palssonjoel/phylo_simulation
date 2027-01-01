#!/usr/bin/env Rscript

# Extract posterior MASCOT migration-event counts from combined MASCOT logs.
# Outputs both route-level summaries (for Kendall's tau) and tree-wide total
# jump summaries (summed per MCMC draw before computing quantiles).
#
# Usage:
#   Rscript calc_mascot_migration_counts.R /path/to/sim_10y_5s
#   Rscript calc_mascot_migration_counts.R /path/to/sim_10y_5s 1,2,3

suppressPackageStartupMessages({
  library(tidyverse)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1 || length(arguments) > 2) {
  stop(
    "Usage: Rscript calc_mascot_migration_counts.R ",
    "<simulation_root> [simulation_id or comma-separated IDs]"
  )
}

simulation_root <- normalizePath(arguments[[1]], mustWork = TRUE)
requested_simulations <- if (length(arguments) == 2) {
  str_split(arguments[[2]], ",", simplify = TRUE) |>
    as.character() |>
    str_trim() |>
    discard(~ .x == "")
} else {
  NULL
}

results_dir <- file.path(
  simulation_root,
  "results",
  "migration_counts"
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

sampling_conditions <- tibble(
  sampling_scheme = c("biased", "biased", "prop", "prop"),
  draw = c(1L, 2L, 1L, 2L)
)

find_mascot_log <- function(simulation_dir, analysis_id) {
  log_dir <- file.path(simulation_dir, "mascot_results", "combined")
  if (!dir.exists(log_dir)) {
    stop("MASCOT combined-log directory does not exist: ", log_dir)
  }
  
  log_files <- list.files(
    log_dir,
    pattern = "\\.log$",
    full.names = TRUE
  )
  
  expected_prefix <- paste0(
    analysis_id,
    "_",
    analysis_id,
    "_mascot_"
  )
  
  matches <- log_files[
    str_detect(basename(log_files), fixed(expected_prefix))
  ]
  
  if (length(matches) != 1) {
    warning(
      "Expected one MASCOT log for ", analysis_id,
      ", found: ", paste(basename(matches), collapse = ", "),
      " in ", log_dir
    )
    return(NULL)
  }
  
  matches[[1]]
}

summarize_posterior_draws <- function(df, group_cols, tool_name) {
  df |>
    filter(is.finite(count)) |>
    group_by(across(all_of(group_cols))) |>
    summarise(
      tool = tool_name,
      count_mean = mean(count),
      count_median = median(count),
      count_q10 = quantile(count, 0.10, names = FALSE),
      count_q25 = quantile(count, 0.25, names = FALSE),
      count_q75 = quantile(count, 0.75, names = FALSE),
      count_q90 = quantile(count, 0.90, names = FALSE),
      count_lower_95 = quantile(count, 0.025, names = FALSE),
      count_upper_95 = quantile(count, 0.975, names = FALSE),
      n_posterior_samples = n(),
      .groups = "drop"
    )
}

extract_count_summary <- function(log_path, simulation, sampling_scheme, draw) {
  mascot_log <- readr::read_tsv(
    log_path,
    comment = "#",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )
  
  event_columns <- names(mascot_log)[
    str_detect(
      names(mascot_log),
      "^(migrationEvents|migration\\.events)\\."
    )
  ]
  
  if (length(event_columns) == 0) {
    stop("No MASCOT migration-event columns found in ", log_path)
  }
  
  # 1. Tree-wide total jumps summed per MCMC sample
  event_matrix <- mascot_log |>
    select(all_of(event_columns)) |>
    mutate(across(everything(), as.numeric)) |>
    as.matrix()
  
  total_summary <- tibble(
    simulation = simulation,
    sampling_scheme = sampling_scheme,
    draw = draw,
    count = rowSums(event_matrix, na.rm = FALSE)
  ) |>
    summarize_posterior_draws(
      c("simulation", "sampling_scheme", "draw"),
      "MASCOT"
    ) |>
    select(simulation, sampling_scheme, draw, tool, everything())
  
  # 2. Route-level jumps (forward-time: A_to_B -> origin = A, destination = B)
  events_long <- mascot_log |>
    select(all_of(event_columns)) |>
    pivot_longer(
      cols = everything(),
      names_to = "parameter",
      values_to = "count"
    ) |>
    mutate(
      route = parameter |>
        str_remove("^(migrationEvents|migration\\.events)\\.") |>
        str_remove("\\[[0-9]+\\]$")
    )
  
  route_parts <- str_split_fixed(events_long$route, "_to_", 2)
  if (any(route_parts[, 1] == "" | route_parts[, 2] == "")) {
    stop(
      "Could not parse MASCOT event route names in ", log_path,
      ". Expected names such as migrationEvents.A_to_B"
    )
  }
  
  route_summary <- events_long |>
    mutate(
      origin = route_parts[, 1],
      destination = route_parts[, 2],
      count = as.numeric(count),
      simulation = simulation,
      sampling_scheme = sampling_scheme,
      draw = draw
    ) |>
    summarize_posterior_draws(
      c("simulation", "sampling_scheme", "draw", "origin", "destination"),
      "MASCOT"
    ) |>
    select(
      simulation,
      sampling_scheme,
      draw,
      origin,
      destination,
      tool,
      everything()
    )
  
  list(routes = route_summary, totals = total_summary)
}

simulation_directories <- tibble(
  path = list.dirs(
    simulation_root,
    full.names = TRUE,
    recursive = FALSE
  )
) |>
  mutate(simulation = basename(path)) |>
  filter(str_detect(simulation, "^[0-9]+$")) |>
  arrange(as.integer(simulation))

if (!is.null(requested_simulations)) {
  simulation_directories <- simulation_directories |>
    filter(simulation %in% requested_simulations)
}

if (nrow(simulation_directories) == 0) {
  stop("No requested numbered simulation directories found under ", simulation_root)
}

results <- list()

for (simulation_index in seq_len(nrow(simulation_directories))) {
  simulation <- simulation_directories$simulation[[simulation_index]]
  simulation_dir <- simulation_directories$path[[simulation_index]]
  
  message("Processing MASCOT simulation ", simulation)
  
  for (condition_index in seq_len(nrow(sampling_conditions))) {
    sampling_scheme <- sampling_conditions$sampling_scheme[[condition_index]]
    draw <- sampling_conditions$draw[[condition_index]]
    analysis_id <- paste(sampling_scheme, draw, sep = "_")
    
    log_path <- find_mascot_log(simulation_dir, analysis_id)
    
    if (is.null(log_path)) {
      message("Skipping...")
      next
    }
    
    message("  ", analysis_id, ": ", basename(log_path))
    
    results[[length(results) + 1]] <- extract_count_summary(
      log_path = log_path,
      simulation = simulation,
      sampling_scheme = sampling_scheme,
      draw = draw
    )
  }
}

mascot_counts <- map(results, "routes") |>
  bind_rows() |>
  arrange(
    as.integer(simulation),
    sampling_scheme,
    draw,
    origin,
    destination
  )

mascot_totals <- map(results, "totals") |>
  bind_rows() |>
  arrange(
    as.integer(simulation),
    sampling_scheme,
    draw
  )

route_output_path <- file.path(results_dir, "mascot_migration_counts.csv")
total_output_path <- file.path(results_dir, "mascot_tree_total_counts.csv")

write_csv(mascot_counts, route_output_path, na = "NA")
write_csv(mascot_totals, total_output_path, na = "NA")

message("Wrote ", nrow(mascot_counts), " route summaries to ", route_output_path)
message("Wrote ", nrow(mascot_totals), " tree-total summaries to ", total_output_path)
