#!/usr/bin/env Rscript

# Calculate true route-specific migration counts on sampled transmission
# subtrees from Nosoi simulation output.
#
# The script counts transitions between consecutive state_table intervals.
# Nosoi processes movement before transmission, so transmission events do not
# add an additional geographic transition.
#
# Usage:
#   Rscript calc_sampled_tree_counts.R <simulation_root> <simulation_id>
#
# Example:
#   Rscript calc_sampled_tree_counts.R /path/to/sim_10y_10s 1
#
# Outputs:
#   results/migration_counts/sampled_tree_counts_sim_<simulation_id>.csv
#   results/migration_counts/sampled_tree_counts_diagnostics_sim_<simulation_id>.csv
#   results/migration_counts/sampled_tree_counts_errors_sim_<simulation_id>.csv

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
  "migration_counts"
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  reduced_tree = file.path(simulation_dir, "reduced_tree.nwk"),
  reduced_host_table = file.path(simulation_dir, "reduced_host_table.rds"),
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

read_host_table <- function(path) {
  x <- readRDS(path)

  if (is.data.frame(x)) {
    return(as_tibble(x))
  }

  if (is.list(x) && "table.hosts" %in% names(x)) {
    return(as_tibble(x$table.hosts))
  }

  stop("Could not identify a host table in ", path)
}

build_node_times <- function(host_table) {
  required_columns <- c(
    "hosts.ID",
    "inf.by",
    "inf.time",
    "inf.in",
    "current.in",
    "out.time"
  )
  missing_columns <- setdiff(required_columns, names(host_table))
  if (length(missing_columns) > 0) {
    stop(
      "Host table is missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  hosts <- host_table |>
    mutate(
      row_index = row_number(),
      host_id = as.character(hosts.ID),
      infector_id = as.character(inf.by),
      infection_time = as.numeric(inf.time),
      exit_time = as.numeric(out.time)
    )

  transmission_events <- hosts |>
    filter(
      !is.na(infector_id),
      infector_id %in% host_id,
      is.finite(infection_time)
    ) |>
    group_by(infector_id, infection_time) |>
    summarise(
      first_row = min(row_index),
      .groups = "drop"
    ) |>
    mutate(
      parent_index = match(infector_id, hosts$host_id)
    ) |>
    arrange(parent_index, first_row) |>
    group_by(parent_index) |>
    mutate(event_number = row_number()) |>
    ungroup()

  events_per_host <- transmission_events |>
    count(parent_index, name = "number_of_events")

  counter_by_host <- tibble(
    parent_index = seq_len(nrow(hosts))
  ) |>
    left_join(events_per_host, by = "parent_index") |>
    mutate(
      number_of_events = replace_na(number_of_events, 0L),
      counter_before_host = 1L + cumsum(
        lag(number_of_events + 1L, default = 0L)
      )
    )

  transmission_nodes <- transmission_events |>
    left_join(counter_by_host, by = "parent_index") |>
    transmute(
      node_label = paste0(
        infector_id,
        "_",
        counter_before_host + event_number - 1L
      ),
      node_time = infection_time
    )

  tip_nodes <- hosts |>
    transmute(
      node_label = host_id,
      node_time = exit_time
    )

  bind_rows(transmission_nodes, tip_nodes) |>
    distinct(node_label, .keep_all = TRUE)
}

count_state_transitions <- function(
    state_table,
    host_id,
    start_time,
    end_time
) {
  if (!is.finite(start_time) || !is.finite(end_time)) {
    return(tibble(
      origin = character(),
      destination = character(),
      true_counts = integer()
    ))
  }

  host_states <- state_table |>
    filter(hosts.ID == host_id) |>
    mutate(
      state = as.character(state),
      time.from = as.numeric(time.from),
      time.to = as.numeric(time.to)
    ) |>
    arrange(time.from)

  if (nrow(host_states) < 2) {
    return(tibble(
      origin = character(),
      destination = character(),
      true_counts = integer()
    ))
  }

  host_states |>
    mutate(
      previous_state = lag(state),
      transition_time = time.from
    ) |>
    filter(
      !is.na(previous_state),
      previous_state != state,
      transition_time > start_time,
      transition_time <= end_time
    ) |>
    count(
      origin = previous_state,
      destination = state,
      name = "true_counts"
    )
}

simulation_object <- readRDS(
  file.path(simulation_dir, "reduced_nosoi_sim.rds")
)
host_table <- read_host_table(
  file.path(simulation_dir, "reduced_host_table.rds")
)
state_table <- getTableState(simulation_object) |>
  as_tibble() |>
  mutate(hosts.ID = as.character(hosts.ID))

full_tree <- ape::read.tree(
  file.path(simulation_dir, "reduced_tree.nwk")
)
node_times <- build_node_times(host_table)

sample_table <- readr::read_csv(
  file.path(simulation_dir, "sample_table.csv"),
  show_col_types = FALSE,
  name_repair = "minimal"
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

results <- list()
diagnostics <- list()
errors <- list()

for (condition_index in seq_len(nrow(sampling_conditions))) {
  sampling_scheme <- sampling_conditions$sampling_scheme[[condition_index]]
  draw <- sampling_conditions$draw[[condition_index]]
  condition_id <- paste(sampling_scheme, draw, sep = "_")

  message(
    "Processing simulation ", simulation_id,
    ", sampling condition ", condition_id
  )

  tryCatch({
    sampled_hosts <- sample_table |>
      filter(
        sampling_scheme == !!sampling_scheme,
        draw == !!draw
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
      internal_labels <- rep(NA_character_, sampled_tree$Nnode)
    }

    tree_nodes <- tibble(
      node = seq_len(n_tips + sampled_tree$Nnode),
      node_label = c(sampled_tree$tip.label, internal_labels),
      is_tip = seq_len(n_tips + sampled_tree$Nnode) <= n_tips
    ) |>
      left_join(node_times, by = "node_label")

    if (any(is.na(tree_nodes$node_label))) {
      stop("Sampled tree contains missing node labels")
    }
    if (any(is.na(tree_nodes$node_time))) {
      missing_nodes <- tree_nodes |>
        filter(is.na(node_time)) |>
        pull(node_label)
      stop(
        "Could not assign times to sampled tree nodes: ",
        paste(head(missing_nodes, 20), collapse = ", ")
      )
    }

    root_node <- ape::getMRCA(
      sampled_tree,
      sampled_tree$tip.label
    )
    if (is.na(root_node)) {
      stop("Could not identify the sampled-tree MRCA")
    }

    root_row <- tree_nodes |>
      filter(node == root_node)
    if (nrow(root_row) != 1) {
      stop("Could not identify the sampled-tree MRCA node")
    }

    tree_nodes <- tree_nodes |>
      mutate(
        host_id = if_else(
          is_tip,
          node_label,
          sub("_[0-9]+$", "", node_label)
        )
      )

    retained_hosts <- tree_nodes |>
      group_by(host_id) |>
      summarise(
        end_time = max(node_time),
        .groups = "drop"
      ) |>
      left_join(
        host_table |>
          transmute(
            host_id = as.character(hosts.ID),
            infection_time = as.numeric(inf.time)
          ) |>
          distinct(host_id, .keep_all = TRUE),
        by = "host_id"
      ) |>
      mutate(
        start_time = if_else(
          host_id == sub("_[0-9]+$", "", root_row$node_label[[1]]),
          root_row$node_time[[1]],
          infection_time
        )
      )

    missing_hosts <- retained_hosts |>
      filter(is.na(infection_time) & start_time != end_time) |>
      pull(host_id)
    if (length(missing_hosts) > 0) {
      stop(
        "Could not find infection times for retained hosts: ",
        paste(head(missing_hosts, 20), collapse = ", ")
      )
    }

    transition_counts <- purrr::map_dfr(
      seq_len(nrow(retained_hosts)),
      function(index) {
        host_row <- retained_hosts[index, ]
        count_state_transitions(
          state_table = state_table,
          host_id = host_row$host_id[[1]],
          start_time = host_row$start_time[[1]],
          end_time = host_row$end_time[[1]]
        )
      }
    ) |>
      group_by(origin, destination) |>
      summarise(
        true_counts = sum(true_counts),
        .groups = "drop"
      )

    state_names <- sort(unique(as.character(state_table$state)))
    all_routes <- expand_grid(
      origin = state_names,
      destination = state_names
    ) |>
      filter(origin != destination)

    results[[length(results) + 1]] <<- all_routes |>
      left_join(transition_counts, by = c("origin", "destination")) |>
      mutate(
        simulation = as.integer(simulation_id),
        sampling_scheme = sampling_scheme,
        draw = draw,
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

    diagnostics[[length(diagnostics) + 1]] <<- tibble(
      simulation = as.integer(simulation_id),
      sampling_scheme = sampling_scheme,
      draw = draw,
      n_sampled_hosts = length(sampled_hosts),
      n_retained_hosts = nrow(retained_hosts),
      mrca_label = root_row$node_label[[1]],
      mrca_time = root_row$node_time[[1]],
      n_movement_events = sum(transition_counts$true_counts)
    )
  }, error = function(error) {
    errors[[length(errors) + 1]] <<- tibble(
      simulation = as.integer(simulation_id),
      sampling_scheme = sampling_scheme,
      draw = draw,
      error = conditionMessage(error)
    )
    warning(
      "Skipping ", condition_id, ": ", conditionMessage(error),
      call. = FALSE
    )
  })
}

sampled_counts <- bind_rows(results) |>
  arrange(simulation, sampling_scheme, draw, origin, destination)

diagnostic_table <- bind_rows(diagnostics) |>
  arrange(simulation, sampling_scheme, draw)

error_table <- bind_rows(errors) |>
  arrange(simulation, sampling_scheme, draw)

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

rm(simulation_object, state_table, host_table, full_tree)
gc()

message(
  "Wrote ", nrow(sampled_counts),
  " route rows for simulation ", simulation_id
)
