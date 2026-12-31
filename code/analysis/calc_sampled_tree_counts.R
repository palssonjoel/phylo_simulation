#!/usr/bin/env Rscript

# Calculate true route-specific movement counts for the sampled transmission
# subtree of one Nosoi simulation.
#
# The tree is used to identify the sampled subtree and its MRCA. Migration
# events are counted from consecutive state_table rows for hosts in that
# subtree. Internal tree labels have the form H-hostID_count, so the host ID
# is everything before the final underscore.
#
# Usage:
#   Rscript calc_sampled_tree_counts.R <simulation_root> <simulation_id>

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(nosoi)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2) {
  stop(
    "Usage: Rscript calc_sampled_tree_counts.R ",
    "<simulation_root> <simulation_id>"
  )
}

simulation_root <- normalizePath(arguments[[1]], mustWork = TRUE)
simulation_id <- as.character(arguments[[2]])
simulation_dir <- file.path(simulation_root, simulation_id)

if (!dir.exists(simulation_dir)) {
  stop("Simulation directory does not exist: ", simulation_dir)
}

results_dir <- file.path(
  simulation_root,
  "results",
  "migration_counts",
  "sim_sampled_counts"
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  reduced_tree = file.path(simulation_dir, "reduced_tree.nwk"),
  reduced_simulation = file.path(simulation_dir, "reduced_nosoi_sim.rds"),
  sample_table = file.path(simulation_dir, "sample_table.csv")
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Missing required files for simulation ", simulation_id, ": ",
    paste(names(missing_files), collapse = ", ")
  )
}

simulation_object <- readRDS(
  file.path(simulation_dir, "reduced_nosoi_sim.rds")
)

state_table <- getTableState(simulation_object) |>
  as_tibble() |>
  mutate(
    hosts.ID = as.character(hosts.ID),
    state = as.character(state),
    time.from = as.numeric(time.from),
    time.to = as.numeric(time.to)
  ) |>
  arrange(hosts.ID, time.from, time.to)

full_tree <- ape::read.tree(
  file.path(simulation_dir, "reduced_tree.nwk")
)

sample_table <- readr::read_csv(
  file.path(simulation_dir, "sample_table.csv"),
  show_col_types = FALSE,
  # sample_table.csv has an unnamed first index column.
  name_repair = "unique"
) |>
  transmute(
    sampled_host = as.character(hosts.ID),
    sampling_scheme = as.character(scheme),
    draw = as.integer(draw)
  ) |>
  distinct()

sampling_conditions <- sample_table |>
  distinct(sampling_scheme, draw) |>
  arrange(sampling_scheme, draw)

count_state_transitions <- function(filtered_state_table) {
  filtered_state_table |>
    arrange(hosts.ID, time.from, time.to) |>
    group_by(hosts.ID) |>
    mutate(
      previous_state = lag(state)
    ) |>
    ungroup() |>
    filter(
      !is.na(previous_state),
      !is.na(state),
      previous_state != state
    ) |>
    count(
      origin = previous_state,
      destination = state,
      name = "true_counts"
    )
}

acc <- new.env(parent = emptyenv())
acc$results <- list()
acc$diagnostics <- list()
acc$errors <- list()

for (condition_index in seq_len(nrow(sampling_conditions))) {
  current_scheme <- sampling_conditions$sampling_scheme[[condition_index]]
  current_draw <- sampling_conditions$draw[[condition_index]]
  condition_id <- paste(current_scheme, current_draw, sep = "_")
  
  message(
    "Processing simulation ", simulation_id,
    ", sampling condition ", condition_id
  )
  
  tryCatch({
    sampled_hosts <- sample_table |>
      filter(
        sampling_scheme == current_scheme,
        draw == current_draw
      ) |>
      pull(sampled_host) |>
      unique()
    
    missing_tips <- setdiff(sampled_hosts, full_tree$tip.label)
    if (length(missing_tips) > 0) {
      stop(
        "Sampled hosts missing from reduced_tree.nwk: ",
        paste(head(missing_tips, 20), collapse = ", ")
      )
    }
    
    sampled_tree <- ape::keep.tip(full_tree, sampled_hosts)
    if (length(sampled_tree$tip.label) < 2) {
      stop("Fewer than two sampled tips remain after pruning")
    }
    
    n_tips <- length(sampled_tree$tip.label)
    internal_labels <- sampled_tree$node.label
    if (is.null(internal_labels)) {
      stop("The reduced tree has no internal node labels")
    }
    
    all_node_labels <- c(sampled_tree$tip.label, internal_labels)
    all_node_is_tip <- c(
      rep(TRUE, n_tips),
      rep(FALSE, length(internal_labels))
    )
    
    mrca_node <- ape::getMRCA(
      sampled_tree,
      sampled_tree$tip.label
    )
    if (is.na(mrca_node)) {
      stop("Could not identify the sampled-tree MRCA")
    }
    
    mrca_label <- all_node_labels[[mrca_node]]
    mrca_host_id <- sub("_[^_]+$", "", mrca_label)
    
    retained_host_ids <- unique(
      sub("_[^_]+$", "", as.character(all_node_labels))
    )
    
    retained_state_table <- state_table |>
      filter(hosts.ID %in% retained_host_ids)
    
    if (nrow(retained_state_table) == 0) {
      stop("No state_table rows found for sampled-subtree hosts")
    }
    
    repeated_host_summary <- retained_state_table |>
      count(hosts.ID, name = "n_state_rows") |>
      filter(n_state_rows > 1)
    
    transition_counts <- count_state_transitions(
      retained_state_table
    ) |>
      group_by(origin, destination) |>
      summarise(
        true_counts = sum(true_counts),
        .groups = "drop"
      )
    
    state_names <- sort(unique(na.omit(state_table$state)))
    all_routes <- expand_grid(
      origin = state_names,
      destination = state_names
    ) |>
      filter(origin != destination)
    
    acc$results <- append(
      acc$results,
      list(
        all_routes |>
          left_join(transition_counts, by = c("origin", "destination")) |>
          mutate(
            simulation = as.integer(simulation_id),
            sampling_scheme = current_scheme,
            draw = current_draw,
            true_counts = replace_na(true_counts, 0L),
            .before = 1
          ) |>
          select(
            simulation,
            sampling_scheme,
            draw,
            origin,
            destination,
            true_counts
          )
      )
    )
    
    acc$diagnostics <- append(
      acc$diagnostics,
      list(tibble(
        simulation = as.integer(simulation_id),
        sampling_scheme = current_scheme,
        draw = current_draw,
        n_sampled_hosts = length(sampled_hosts),
        n_retained_hosts = length(retained_host_ids),
        mrca_label = mrca_label,
        mrca_host_id = mrca_host_id,
        n_repeated_hosts = nrow(repeated_host_summary),
        n_movement_events = sum(transition_counts$true_counts)
      ))
    )
  }, error = function(error) {
    acc$errors <- append(
      acc$errors,
      list(tibble(
        simulation = as.integer(simulation_id),
        sampling_scheme = current_scheme,
        draw = current_draw,
        error = conditionMessage(error)
      ))
    )
    warning(
      "Skipping ", condition_id, ": ", conditionMessage(error),
      call. = FALSE
    )
  })
}

if (length(acc$results) == 0) {
  error_table <- if (length(acc$errors) == 0) {
    tibble(
      simulation = integer(),
      sampling_scheme = character(),
      draw = integer(),
      error = character()
    )
  } else {
    bind_rows(acc$errors) |>
      arrange(simulation, sampling_scheme, draw)
  }
  write_csv(
    error_table,
    file.path(
      results_dir,
      paste0("sampled_tree_counts_errors_sim_", simulation_id, ".csv")
    ),
    na = "NA"
  )
  stop(
    "No sampling conditions were processed for simulation ",
    simulation_id,
    ". See the per-simulation errors file."
  )
}

sampled_counts <- bind_rows(acc$results) |>
  arrange(simulation, sampling_scheme, draw, origin, destination)

diagnostic_table <- bind_rows(acc$diagnostics) |>
  arrange(simulation, sampling_scheme, draw)

error_table <- if (length(acc$errors) == 0) {
  tibble(
    simulation = integer(),
    sampling_scheme = character(),
    draw = integer(),
    error = character()
  )
} else {
  bind_rows(acc$errors) |>
    arrange(simulation, sampling_scheme, draw)
}

write_csv(
  sampled_counts,
  file.path(
    results_dir,
    paste0("sampled_tree_counts_sim_", simulation_id, ".csv")
  ),
  na = "NA"
)

write_csv(
  diagnostic_table,
  file.path(
    results_dir,
    paste0("sampled_tree_counts_diagnostics_sim_", simulation_id, ".csv")
  ),
  na = "NA"
)

write_csv(
  error_table,
  file.path(
    results_dir,
    paste0("sampled_tree_counts_errors_sim_", simulation_id, ".csv")
  ),
  na = "NA"
)

rm(simulation_object, state_table, full_tree)
gc()

message(
  "Wrote ", nrow(sampled_counts),
  " route rows for simulation ", simulation_id
)