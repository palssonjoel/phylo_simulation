#!/usr/bin/env Rscript

# Extract posterior CTMC migration counts from combined DTA logs.
#
# Usage:
#   Rscript calc_dta_migration_counts.R /path/to/sim_10y_10s
#   Rscript calc_dta_migration_counts.R /path/to/sim_10y_10s 1,2,3
#
# Output:
#   <simulation_root>/results/migration_counts/ctmc_migration_counts.csv

suppressPackageStartupMessages({
  library(tidyverse)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1 || length(arguments) > 2) {
  stop(
    "Usage: Rscript calc_dta_migration_counts.R ",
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

find_dta_log <- function(simulation_dir, analysis_id) {
  log_dir <- file.path(simulation_dir, "DTA_results", "combined")
  if (!dir.exists(log_dir)) {
    stop("DTA combined-log directory does not exist: ", log_dir)
  }

  log_files <- list.files(
    log_dir,
    pattern = "\\.log$",
    full.names = TRUE
  )

  matches <- log_files[
    str_detect(basename(log_files), fixed(analysis_id)) &
      str_detect(basename(log_files), "combined\\.log$") &
      !str_detect(basename(log_files), fixed("location.rates"))
  ]

  # Warn if file is missing, but since low ess outputs are removed/renamed
  # and should be excluded, some missing files is expected
  if (length(matches) != 1) {
    warning(
      "Expected one combined DTA log for ", analysis_id,
      ", found: ", paste(basename(matches), collapse = ", "),
      " in ", log_dir
    )
    return(NULL)
  }

  matches[[1]]
}

extract_count_summary <- function(log_path, simulation, sampling_scheme, draw) {
  dta_log <- readr::read_tsv(
    log_path,
    comment = "#",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )

  count_columns <- names(dta_log)[
    str_detect(names(dta_log), "^c_location\\.") &
      !str_detect(names(dta_log), "^c_location\\.count(?:\\[|$)")
  ]

  if (length(count_columns) == 0) {
    stop("No pairwise c_location count columns found in ", log_path)
  }

  counts_long <- dta_log |>
    select(all_of(count_columns)) |>
    pivot_longer(
      cols = everything(),
      names_to = "parameter",
      values_to = "count"
    ) |>
    mutate(
      route = parameter |>
        str_remove("^c_location\\.") |>
        str_remove("\\[[0-9]+\\]$")
    )

  route_parts <- str_split_fixed(counts_long$route, "\\.", 2)
  if (any(route_parts[, 1] == "" | route_parts[, 2] == "")) {
    stop("Could not parse one or more CTMC route names in ", log_path)
  }

  counts_long |>
    mutate(
      origin = route_parts[, 1],
      destination = route_parts[, 2],
      count = as.numeric(count),
      simulation = simulation,
      sampling_scheme = sampling_scheme,
      draw = draw
    ) |>
    filter(is.finite(count)) |>
    group_by(
      simulation,
      sampling_scheme,
      draw,
      origin,
      destination
    ) |>
    summarise(
      tool = "DTA",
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

  message("Processing DTA simulation ", simulation)

  for (condition_index in seq_len(nrow(sampling_conditions))) {
    sampling_scheme <- sampling_conditions$sampling_scheme[[condition_index]]
    draw <- sampling_conditions$draw[[condition_index]]
    analysis_id <- paste(sampling_scheme, draw, sep = "_")

    log_path <- find_dta_log(simulation_dir, analysis_id)
    
    if (is.null(log_path)) {
      message("SKipping...")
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

ctmc_counts <- bind_rows(results) |>
  arrange(
    as.integer(simulation),
    sampling_scheme,
    draw,
    origin,
    destination
  )

output_path <- file.path(
  results_dir,
  "ctmc_migration_counts.csv"
)
write_csv(ctmc_counts, output_path, na = "NA")
message("Wrote ", nrow(ctmc_counts), " route summaries to ", output_path)
