#!/usr/bin/env Rscript

# Calculate true route-specific movement counts for the sampled transmission
# subtree of one Nosoi simulation.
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

# Precompute node times and parent lookup on full_tree
root_time <- min(state_table$time.from, na.rm = TRUE)
full_node_times <- root_time + ape::node.depth.edgelength(full_tree)
full_labels <- c(full_tree$tip.label, full_tree$node.label)
full_label_to_node <- setNames(seq_along(full_labels), full_labels)
full_parent_of <- integer(length(full_labels))
full_parent_of[full_tree$edge[, 2]] <- full_tree$edge[, 1]

sample_table <- readr::read_csv(
  file.path(simulation_dir, "sample_table.csv"),
  show_col_types = FALSE,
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
    
    if (is.null(sampled_tree$node.label)) {
      stop("The reduced tree has no internal node labels")
    }
    
    sampled_labels <- c(sampled_tree$tip.label, sampled_tree$node.label)
    
    # Walk up full_tree for every edge in sampled_tree to recover unsampled intermediate hosts
    segment_list <- vector("list", nrow(sampled_tree$edge))
    for (e in seq_len(nrow(sampled_tree$edge))) {
      u_full <- full_label_to_node[[sampled_labels[[sampled_tree$edge[e, 1]]]]]
      v_full <- full_label_to_node[[sampled_labels[[sampled_tree$edge[e, 2]]]]]
      
      path_nodes <- integer()
      curr <- v_full
      while (curr != 0L && curr != u_full) {
        path_nodes <- c(curr, path_nodes)
        curr <- full_parent_of[[curr]]
      }
      if (curr != u_full) {
        stop("Failed to trace ancestor path between ", u_full, " and ", v_full)
      }
      path_nodes <- c(u_full, path_nodes)
      
      parent_nodes <- path_nodes[-length(path_nodes)]
      child_nodes  <- path_nodes[-1]
      
      segment_list[[e]] <- tibble(
        sampled_edge = e,
        parent_node  = parent_nodes,
        child_node   = child_nodes,
        hosts.ID     = sub("_[^_]+$", "", full_labels[parent_nodes]),
        seg_from     = full_node_times[parent_nodes],
        seg_to       = full_node_times[child_nodes]
      )
    }
    
    branch_host_segments <- bind_rows(segment_list)
    
    # Count all state transitions overlapping each exact branch segment
    transition_counts <- state_table |>
      inner_join(branch_host_segments, by = "hosts.ID", relationship = "many-to-many") |>
      filter(time.from < seg_to, time.to > seg_from) |>
      arrange(sampled_edge, seg_from, time.from, time.to) |>
      group_by(sampled_edge) |>
      mutate(previous_state = lag(state)) |>
      ungroup() |>
      filter(!is.na(previous_state), previous_state != state) |>
      count(origin = previous_state, destination = state, name = "true_counts")
    
    # Keep diagnostic fields compatible with your existing diagnostics output
    mrca_node <- ape::getMRCA(sampled_tree, sampled_tree$tip.label)
    mrca_label <- sampled_labels[[mrca_node]]
    mrca_host_id <- sub("_[^_]+$", "", mrca_label)
    retained_host_ids <- unique(branch_host_segments$hosts.ID)
    repeated_host_summary <- state_table |>
      filter(hosts.ID %in% retained_host_ids) |>
      count(hosts.ID, name = "n_state_rows") |>
      filter(n_state_rows > 1)
    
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
