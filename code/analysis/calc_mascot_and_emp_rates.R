#!/usr/bin/env Rscript

# Calculate full-simulation and sampled-transmission-tree empirical rates,
# reconstruct forward-in-time MASCOT migration rates, and compare the two
# truth baselines.
#
# MASCOT logs contain backward-in-time migration constants. For each posterior
# sample, this script transposes them and applies the effective-population-size
# correction:
#
#   forward A -> B = backward B -> A * Ne[B] / Ne[A]
#
# Usage:
#   Rscript calc_mascot_and_emp_rates.R /path/to/sim_10y_5s
#
# The script assumes that BEAST tip dates are relative decimal years created
# from Nosoi days / 365, as in the current analyses.

suppressPackageStartupMessages({
  library(tidyverse)
  library(nosoi)
  library(ape)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1 || length(arguments) > 2) {
  stop(
    "Usage: Rscript calc_mascot_and_emp_rates.R ",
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

output_label <- if (is.null(requested_simulations)) {
  "all"
} else {
  paste0("sim_", paste(requested_simulations, collapse = "_"))
}

results_dir <- file.path(simulation_root, "results", output_label)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

days_per_year <- 365
expected_sampling_conditions <- tibble(
  sampling_scheme = c("biased", "biased", "prop", "prop"),
  draw = c(1L, 2L, 1L, 2L)
)  |> 
  mutate(analysis_id = paste(sampling_scheme, draw, sep = "_"))

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

first_existing_column <- function(data, candidates) {
  existing <- candidates[candidates %in% names(data)]
  if (length(existing) == 0) {
    return(NA_character_)
  }
  existing[[1]]
}

read_sample_table <- function(sample_table_path) {
  sample_table <- readr::read_csv(
    sample_table_path,
    show_col_types = FALSE,
    progress = FALSE
  )
  
  host_column <- first_existing_column(
    sample_table,
    c("hosts.ID", "host", "hosts")
  )
  scheme_column <- first_existing_column(
    sample_table,
    c("scheme", "sampling_scheme")
  )
  draw_column <- first_existing_column(
    sample_table,
    c("draw", "replicate")
  )
  
  if (is.na(host_column) || is.na(scheme_column) || is.na(draw_column)) {
    stop(
      "sample_table.csv must contain host, scheme, and draw columns. Found: ",
      paste(names(sample_table), collapse = ", ")
    )
  }
  
  sample_table |>
    transmute(
      host_id = as.character(.data[[host_column]]),
      sampling_scheme = case_when(
        str_detect(as.character(.data[[scheme_column]]), regex("biased", ignore_case = TRUE)) ~ "biased",
        str_detect(as.character(.data[[scheme_column]]), regex("prop", ignore_case = TRUE)) ~ "prop",
        TRUE ~ as.character(.data[[scheme_column]])
      ),
      draw = as.integer(.data[[draw_column]])
    ) |>
    mutate(analysis_id = paste(sampling_scheme, draw, sep = "_")) |>
    distinct()
}

find_mascot_log <- function(simulation_dir, analysis_id) {
  log_dir <- file.path(simulation_dir, "mascot_results", "combined")
  if (!dir.exists(log_dir)) {
    stop("MASCOT log directory does not exist: ", log_dir)
  }

  log_files <- list.files(log_dir, pattern = "\\.log$", full.names = TRUE)

  # Expected names are similar to:
  # biased_1_biased_1_mascot_*.log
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
    stop(
      "Expected one MASCOT log for ", analysis_id,
      ", found: ", paste(basename(matches), collapse = ", "),
      " in ", log_dir
    )
  }

  matches[[1]]
}

# -----------------------------------------------------------------------------
# Empirical rate calculations
# -----------------------------------------------------------------------------

# Empirical rates are the sum of movements between each state pair divided by 
# the sum of time spent in each "from" state.

prepare_state_table <- function(state_table, total_time) {
  required_columns <- c("hosts.ID", "state", "time.from", "time.to")
  missing_columns <- setdiff(required_columns, names(state_table))
  
  if (length(missing_columns) > 0) {
    stop(
      "table.state is missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  state_table |>
    transmute(
      host_id = as.character(.data[["hosts.ID"]]),
      state = na_if(as.character(.data[["state"]]), ""),
      time_from = as.numeric(.data[["time.from"]]),
      time_to = as.numeric(.data[["time.to"]])
    ) |>
    mutate(
      time_to = coalesce(time_to, total_time),
      exposure_years = (time_to - time_from) / days_per_year
    ) |>
    filter(
      !is.na(host_id),
      !is.na(state),
      !is.na(time_from),
      !is.na(time_to),
      time_to >= time_from
    )
}

calculate_empirical_rates <- function(state_table, total_time, host_ids = NULL) {
  prepared_states <- prepare_state_table(state_table, total_time)
  
  if (!is.null(host_ids)) {
    prepared_states <- prepared_states |>
      filter(host_id %in% host_ids)
  }
  
  state_names <- sort(unique(prepared_states$state))
  
  ordered_states <- prepared_states |>
    arrange(host_id, time_from, time_to) |>
    group_by(host_id) |>
    mutate(next_state = lead(state)) |>
    ungroup()
  
  movement_counts <- ordered_states |>
    filter(
      !is.na(state),
      !is.na(next_state),
      state != next_state
    ) |>
    count(
      origin = state,
      destination = next_state,
      name = "movement_count"
    )
  
  exposure <- prepared_states |>
    group_by(origin = state) |>
    summarise(
      exposure_years = sum(exposure_years),
      .groups = "drop"
    )
  
  rates <- expand_grid(
    origin = state_names,
    destination = state_names
  ) |>
    filter(origin != destination) |>
    left_join(movement_counts, by = c("origin", "destination")) |>
    left_join(exposure, by = "origin") |>
    mutate(
      movement_count = replace_na(movement_count, 0L),
      rate_per_year = if_else(
        exposure_years > 0,
        movement_count / exposure_years,  # convert to years to match BEAST 
        NA_real_
      )
    )
  
  preferences <- rates |>
    group_by(origin) |>
    mutate(
      total_outgoing_movements = sum(movement_count),
      preference = if_else(
        total_outgoing_movements > 0,
        movement_count / total_outgoing_movements,
        NA_real_
      )
    ) |>
    ungroup() |>
    select(origin, destination, preference)
  
  list(
    rates = rates,
    preferences = preferences,
    state_table = prepared_states
  )
}

build_transmission_node_states <- function(simulation_object) {
  host_table <- getTableHosts(simulation_object, pop = "A") %>%
    as_tibble()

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
      "table.hosts is missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  host_table <- host_table %>%
    mutate(
      row_index = row_number(),
      host_id = as.character(hosts.ID),
      infector_id = as.character(inf.by),
      infection_time = as.numeric(inf.time),
      infection_state = na_if(as.character(inf.in), ""),
      current_state = na_if(as.character(current.in), ""),
      exit_time = as.numeric(out.time),
      parent_index = match(infector_id, host_id)
    )

  # Nosoi creates one internal tree node per distinct infector/time pair.
  # Its internal label is infector_ID_counter, where counter is global over
  # transmission events and terminal hosts.
  transmission_events <- host_table %>%
    filter(!is.na(infector_id), !is.na(infection_time)) %>%
    group_by(infector_id, infection_time) %>%
    summarise(
      child_state = first(infection_state),
      child_time = first(infection_time),
      first_row = min(row_index),
      .groups = "drop"
    ) %>%
    mutate(parent_index = match(infector_id, host_table$host_id)) %>%
    arrange(parent_index, first_row) %>%
    group_by(parent_index) %>%
    mutate(
      event_number = row_number(),
      events_for_parent = n()
    ) %>%
    ungroup()

  events_per_host <- transmission_events %>%
    count(parent_index, name = "number_of_events")

  counter_by_host <- tibble(
    parent_index = seq_len(nrow(host_table))
  ) %>%
    left_join(events_per_host, by = "parent_index") %>%
    mutate(
      number_of_events = replace_na(number_of_events, 0L),
      counter_before_host = 1L + cumsum(lag(number_of_events + 1L, default = 0L))
    )

  transmission_nodes <- transmission_events %>%
    left_join(counter_by_host, by = "parent_index") %>%
    transmute(
      node_label = paste0(
        infector_id,
        "_",
        counter_before_host + event_number - 1L
      ),
      state = child_state,
      node_time = child_time
    )

  tip_nodes <- host_table %>%
    transmute(
      node_label = host_id,
      state = current_state,
      node_time = exit_time
    )

  bind_rows(transmission_nodes, tip_nodes) %>%
    distinct(node_label, .keep_all = TRUE)
}

calculate_sampled_tree_edge_rates <- function(
    reduced_tree,
    sampled_hosts,
    node_state_lookup
) {
  sampled_subtree <- keep.tip(reduced_tree, sampled_hosts)

  node_labels <- c(
    sampled_subtree$tip.label,
    sampled_subtree$node.label
  ) %>%
    na.omit()

  missing_states <- setdiff(node_labels, node_state_lookup$node_label)
  if (length(missing_states) > 0) {
    stop(
      "No transmission state found for tree labels: ",
      paste(head(missing_states, 20), collapse = ", ")
    )
  }

  node_lookup <- bind_rows(
    tibble(
      node = seq_along(sampled_subtree$tip.label),
      node_label = sampled_subtree$tip.label
    ),
    tibble(
      node = length(sampled_subtree$tip.label) + seq_len(sampled_subtree$Nnode),
      node_label = sampled_subtree$node.label
    )
  ) %>%
    left_join(node_state_lookup, by = "node_label")

  edges <- as_tibble(sampled_subtree$edge) %>%
    rename(
      parent_node = V1,
      child_node = V2
    ) %>%
    mutate(branch_length_days = sampled_subtree$edge.length) %>%
    left_join(
      node_lookup %>%
        select(parent_node = node, parent_label = node_label, parent_state = state),
      by = "parent_node"
    ) %>%
    left_join(
      node_lookup %>%
        select(child_node = node, child_label = node_label, child_state = state),
      by = "child_node"
    ) %>%
    filter(
      !is.na(parent_state),
      !is.na(child_state),
      !is.na(branch_length_days),
      branch_length_days >= 0
    )

  state_names <- sort(unique(c(edges$parent_state, edges$child_state)))

  edge_counts <- edges %>%
    filter(parent_state != child_state) %>%
    count(
      origin = parent_state,
      destination = child_state,
      name = "edge_count"
    )

  edge_exposure <- edges %>%
    group_by(origin = parent_state) %>%
    summarise(
      exposure_years = sum(branch_length_days) / days_per_year,
      .groups = "drop"
    )

  rates <- expand_grid(
    origin = state_names,
    destination = state_names
  ) %>%
    filter(origin != destination) %>%
    left_join(edge_counts, by = c("origin", "destination")) %>%
    left_join(edge_exposure, by = "origin") %>%
    mutate(
      edge_count = replace_na(edge_count, 0L),
      rate_per_year = if_else(
        exposure_years > 0,
        edge_count / exposure_years,
        NA_real_
      )
    )

  preferences <- rates %>%
    group_by(origin) %>%
    mutate(
      total_outgoing_edges = sum(edge_count),
      preference = if_else(
        total_outgoing_edges > 0,
        edge_count / total_outgoing_edges,
        NA_real_
      )
    ) %>%
    ungroup() %>%
    select(origin, destination, preference)

  list(
    rates = rates,
    preferences = preferences,
    retained_host_count = length(unique(sub("_[0-9]+$", "", node_labels))),
    edge_count = nrow(edges)
  )
}

# -----------------------------------------------------------------------------
# MASCOT forward-rate reconstruction
# -----------------------------------------------------------------------------

summarise_posterior_matrix <- function(
    sample_matrix,
    pair_info,
    value_name
) {
  quantile_levels <- c(
    0.10,
    0.25,
    0.50,
    0.75,
    0.90
  )
  
  posterior_quantiles <- apply(
    sample_matrix,
    2,
    quantile,
    probs = quantile_levels,
    na.rm = TRUE,
    names = FALSE
  )
  
  tibble(
    origin = pair_info$origin,
    destination = pair_info$destination,
    
    !!paste0(value_name, "_mean") :=
      colMeans(sample_matrix, na.rm = TRUE),
    
    !!paste0(value_name, "_median") :=
      apply(
        sample_matrix,
        2,
        median,
        na.rm = TRUE
      ),
    
    !!paste0(value_name, "_q10") :=
      posterior_quantiles[1, ],
    
    !!paste0(value_name, "_q25") :=
      posterior_quantiles[2, ],
    
    !!paste0(value_name, "_q50") :=
      posterior_quantiles[3, ],
    
    !!paste0(value_name, "_q75") :=
      posterior_quantiles[4, ],
    
    !!paste0(value_name, "_q90") :=
      posterior_quantiles[5, ],
    
    !!paste0(value_name, "_lower_95") :=
      apply(
        sample_matrix,
        2,
        quantile,
        probs = 0.025,
        na.rm = TRUE,
        names = FALSE
      ),
    
    !!paste0(value_name, "_upper_95") :=
      apply(
        sample_matrix,
        2,
        quantile,
        probs = 0.975,
        na.rm = TRUE,
        names = FALSE
      )
  )
}

parse_mascot_rate_columns <- function(rate_columns) {
  routes <- str_remove(
    rate_columns,
    "^b_migrationConstant\\."
  )

  split_routes <- str_split_fixed(routes, "_to_", 2)
  if (any(split_routes[, 1] == "" | split_routes[, 2] == "")) {
    stop(
      "Could not parse all MASCOT migration columns. Expected names like ",
      "b_migrationConstant.A_to_B. Found: ",
      paste(rate_columns, collapse = ", ")
    )
  }

  tibble(
    column = rate_columns,
    backward_origin = split_routes[, 1],
    backward_destination = split_routes[, 2]
  )
}

reconstruct_mascot_rates <- function(
    log_path,
    simulation_id,
    sampling_scheme,
    draw
) {
  mascot_log <- readr::read_tsv(
    log_path,
    comment = "#",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )

  rate_columns <- grep(
    "^b_migrationConstant\\.",
    names(mascot_log),
    value = TRUE
  )
  ne_columns <- grep(
    "^NeConstant\\.",
    names(mascot_log),
    value = TRUE
  )
  event_columns <- grep(
    "^migrationEvents\\.",
    names(mascot_log),
    value = TRUE
  )

  if (length(rate_columns) == 0) {
    stop("No b_migrationConstant columns found in ", log_path)
  }
  if (length(ne_columns) == 0) {
    stop("No NeConstant columns found in ", log_path)
  }

  rate_info <- parse_mascot_rate_columns(rate_columns)
  state_names <- str_remove(ne_columns, "^NeConstant\\.")
  state_count <- length(state_names)
  expected_rate_count <- state_count * (state_count - 1L)

  if (length(rate_columns) != expected_rate_count) {
    stop(
      "Found ", length(rate_columns),
      " MASCOT migration constants for ", state_count,
      " states, but expected ", expected_rate_count,
      " in ", log_path
    )
  }

  rate_states <- unique(c(
    rate_info$backward_origin,
    rate_info$backward_destination
  ))
  if (!setequal(rate_states, state_names)) {
    stop(
      "State names in b_migrationConstant columns do not match NeConstant columns. ",
      "Ne states: ", paste(state_names, collapse = ", "),
      "; migration states: ", paste(rate_states, collapse = ", ")
    )
  }

  # Check that all ordered pairs occur exactly once.
  if (nrow(distinct(rate_info, backward_origin, backward_destination)) !=
      expected_rate_count ||
      any(rate_info$backward_origin == rate_info$backward_destination)) {
    stop(
      "MASCOT migration columns do not contain exactly one parameter for each ",
      "ordered pair of distinct states in ", log_path
    )
  }

  posterior_columns <- c(ne_columns, rate_columns)
  posterior <- mascot_log |>
    select(all_of(posterior_columns)) |>
    mutate(across(everything(), as.numeric)) |>
    drop_na()

  if (nrow(posterior) == 0) {
    stop("No complete posterior rows available in ", log_path)
  }

  # Forward routes are deliberately named in forward-time order. For a
  # forward route A -> B, use the MASCOT backward parameter B -> A and apply
  # the Ne correction: b[B -> A] * Ne[B] / Ne[A].
  forward_pair_info <- expand_grid(
    origin = state_names,
    destination = state_names
  ) |>
    filter(origin != destination) |>
    mutate(
      backward_origin = destination,
      backward_destination = origin,
      backward_column = paste0(
        "b_migrationConstant.",
        backward_origin,
        "_to_",
        backward_destination
      ),
      origin_ne_column = paste0("NeConstant.", origin),
      destination_ne_column = paste0("NeConstant.", destination)
    )

  missing_columns <- setdiff(
    c(
      forward_pair_info$backward_column,
      forward_pair_info$origin_ne_column,
      forward_pair_info$destination_ne_column
    ),
    names(posterior)
  )
  if (length(missing_columns) > 0) {
    stop(
      "MASCOT conversion columns missing from posterior: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  rate_matrix_dimension <- nrow(forward_pair_info)
  
  # Raw backward rates.
  #
  # For a forward route A -> B, this retrieves:
  # b_migrationConstant.B_to_A
  backward_rate_samples <- t(
    vapply(
      seq_len(nrow(posterior)),
      function(row_index) {
        as.numeric(
          posterior[
            row_index,
            forward_pair_info$backward_column,
            drop = TRUE
          ]
        )
      },
      numeric(rate_matrix_dimension)
    )
  )
  
  # Effective population-size correction:
  #
  # forward A -> B =
  # backward B -> A * Ne[B] / Ne[A]
  ne_ratio_samples <- t(
    vapply(
      seq_len(nrow(posterior)),
      function(row_index) {
        origin_ne_values <- as.numeric(
          posterior[
            row_index,
            forward_pair_info$origin_ne_column,
            drop = TRUE
          ]
        )
        
        destination_ne_values <- as.numeric(
          posterior[
            row_index,
            forward_pair_info$destination_ne_column,
            drop = TRUE
          ]
        )
        
        destination_ne_values / origin_ne_values
      },
      numeric(rate_matrix_dimension)
    )
  )
  
  # Reconstructed forward rates
  forward_rate_samples <- (
    backward_rate_samples *
      ne_ratio_samples
  )
  
  pair_labels <- paste(
    forward_pair_info$origin,
    forward_pair_info$destination,
    sep = "__"
  )
  
  colnames(backward_rate_samples) <- pair_labels
  colnames(ne_ratio_samples) <- pair_labels
  colnames(forward_rate_samples) <- pair_labels

  mascot_rate_summary <- summarise_posterior_matrix(
    forward_rate_samples,
    forward_pair_info,
    "mascot_rate_per_year"
  ) |>
    mutate(
      simulation = simulation_id,
      sampling_scheme = sampling_scheme,
      draw = draw,
      .before = 1
    )
  
  backward_rate_summary <- summarise_posterior_matrix(
    backward_rate_samples,
    forward_pair_info,
    "mascot_backward_rate"
  ) |>
    select(
      origin,
      destination,
      mascot_backward_rate_median
    )
  
  ne_ratio_summary <- summarise_posterior_matrix(
    ne_ratio_samples,
    forward_pair_info,
    "mascot_ne_ratio"
  ) |>
    select(
      origin,
      destination,
      mascot_ne_ratio_median
    )
  
  mascot_rate_summary <- mascot_rate_summary |>
    left_join(
      backward_rate_summary,
      by = c(
        "origin",
        "destination"
      )
    ) |>
    left_join(
      ne_ratio_summary,
      by = c(
        "origin",
        "destination"
      )
    )

  preference_samples <- forward_rate_samples
  for (origin_state in state_names) {
    origin_columns <- which(forward_pair_info$origin == origin_state)
    if (length(origin_columns) > 0) {
      row_totals <- rowSums(
        forward_rate_samples[, origin_columns, drop = FALSE]
      )
      preference_samples[, origin_columns] <- sweep(
        forward_rate_samples[, origin_columns, drop = FALSE],
        MARGIN = 1,
        STATS = row_totals,
        FUN = "/"
      )
    }
  }

  preference_summary <- summarise_posterior_matrix(
    preference_samples,
    forward_pair_info,
    "mascot_preference"
  ) |>
    mutate(
      simulation = simulation_id,
      sampling_scheme = sampling_scheme,
      draw = draw,
      .before = 1
    )

  ne_summary <- posterior |>
    summarise(
      across(
        all_of(ne_columns),
        list(mean = ~ mean(.x, na.rm = TRUE), median = ~ median(.x, na.rm = TRUE)),
        .names = "{.col}_{.fn}"
      )
  )

  normalization_check <- tibble(
    simulation = simulation_id,
    sampling_scheme = sampling_scheme,
    draw = draw,
    posterior_samples = nrow(posterior),
    state_count = state_count
  ) |>
    bind_cols(ne_summary)

  event_summary <- NULL
  if (length(event_columns) > 0) {
    event_routes <- str_remove(event_columns, "^migrationEvents\\.")
    event_route_parts <- str_split_fixed(event_routes, "_to_", 2)
    event_info <- tibble(
      column = event_columns,
      backward_origin = event_route_parts[, 1],
      backward_destination = event_route_parts[, 2]
    )

    # MASCOT event columns use the same A_to_B route labels as the backward
    # migration constants. Rename them to the corresponding forward route.
    event_summary <- tibble(
      origin = event_info$backward_destination,
      destination = event_info$backward_origin,
      migration_events_mean = vapply(
        event_columns,
        function(column) mean(as.numeric(mascot_log[[column]]), na.rm = TRUE),
        numeric(1)
      ),
      migration_events_median = vapply(
        event_columns,
        function(column) median(as.numeric(mascot_log[[column]]), na.rm = TRUE),
        numeric(1)
      ),
      migration_events_lower_95 = vapply(
        event_columns,
        function(column) quantile(
          as.numeric(mascot_log[[column]]),
          probs = 0.025,
          na.rm = TRUE,
          names = FALSE
        ),
        numeric(1)
      ),
      migration_events_upper_95 = vapply(
        event_columns,
        function(column) quantile(
          as.numeric(mascot_log[[column]]),
          probs = 0.975,
          na.rm = TRUE,
          names = FALSE
        ),
        numeric(1)
      ),
      simulation = simulation_id,
      sampling_scheme = sampling_scheme,
      draw = draw,
      .before = 1
    )

    total_event_columns <- grep(
      "^nrMigrationEvents$",
      names(mascot_log),
      value = TRUE
    )
    if (length(total_event_columns) == 1) {
      event_summary <- event_summary |>
        mutate(
          total_migration_events_mean = mean(
            as.numeric(mascot_log[[total_event_columns]]),
            na.rm = TRUE
          ),
          total_migration_events_median = median(
            as.numeric(mascot_log[[total_event_columns]]),
            na.rm = TRUE
          )
        )
    }
  }

  list(
    rates = mascot_rate_summary,
    preferences = preference_summary,
    normalization_check = normalization_check,
    migration_events = event_summary
  )
}

# -----------------------------------------------------------------------------
# Main loop
# -----------------------------------------------------------------------------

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

full_rate_results <- list()
full_preference_results <- list()
sampled_tree_rate_results <- list()
sampled_tree_preference_results <- list()
mascot_rate_results <- list()
mascot_preference_results <- list()
mascot_normalization_results <- list()
mascot_event_results <- list()
processing_errors <- list()

for (directory_index in seq_len(nrow(simulation_directories))) {
  simulation_id <- simulation_directories$simulation[[directory_index]]
  simulation_dir <- simulation_directories$path[[directory_index]]
  
  message("Processing simulation ", simulation_id)
  
  tryCatch({
    message("  Loading reduced Nosoi object")
    simulation_object <- readRDS(
      file.path(simulation_dir, "reduced_nosoi_sim.rds")
    )

    message("  Extracting state table")
    state_table <- getTableState(simulation_object)
    total_simulation_time <- as.numeric(simulation_object$total.time)
    
    message("  Calculating full-simulation rates")
    full_rates <- calculate_empirical_rates(
      state_table = state_table,
      total_time = total_simulation_time
    )
    
    full_rate_results[[length(full_rate_results) + 1]] <- full_rates$rates |>
      mutate(simulation = simulation_id, .before = 1)
    
    full_preference_results[[length(full_preference_results) + 1]] <- full_rates$preferences |>
      mutate(simulation = simulation_id, .before = 1)
    
    message("  Loading reduced transmission tree")
    reduced_tree <- ape::read.tree(
      file.path(simulation_dir, "reduced_tree.nwk")
    )

    message("  Building transmission-node state lookup")
    node_state_lookup <- build_transmission_node_states(simulation_object)
    
    sample_table <- read_sample_table(
      file.path(simulation_dir, "sample_table.csv")
    )
    
    for (condition_index in seq_len(nrow(expected_sampling_conditions))) {
      sampling_scheme <- expected_sampling_conditions$sampling_scheme[[condition_index]]
      draw <- expected_sampling_conditions$draw[[condition_index]]
      analysis_id <- expected_sampling_conditions$analysis_id[[condition_index]]
      
      message("  Processing ", analysis_id)
      
      tryCatch({
        selected_hosts <- sample_table |>
          filter(
            sampling_scheme == !!sampling_scheme,
            draw == !!draw
          ) |>
          pull(host_id)
        
        if (length(selected_hosts) == 0) {
          stop("No sampled hosts found for ", analysis_id)
        }
        
        mascot_log_path <- find_mascot_log(simulation_dir, analysis_id)

        missing_sampled_tips <- setdiff(
          selected_hosts,
          reduced_tree$tip.label
        )
        if (length(missing_sampled_tips) > 0) {
          stop(
            "Reduced tree is missing selected tips: ",
            paste(missing_sampled_tips, collapse = ", ")
          )
        }

        message("    Calculating parent-child edge rates")
        sampled_tree_rates <- calculate_sampled_tree_edge_rates(
          reduced_tree = reduced_tree,
          sampled_hosts = selected_hosts,
          node_state_lookup = node_state_lookup
        )
        
        sampled_tree_rate_results[[length(sampled_tree_rate_results) + 1]] <-
          sampled_tree_rates$rates |>
          mutate(
            simulation = simulation_id,
            sampling_scheme = sampling_scheme,
            draw = draw,
            analysis_id = analysis_id,
            retained_host_count = sampled_tree_rates$retained_host_count,
            sampled_tree_edge_count = sampled_tree_rates$edge_count,
            .before = 1
          )
        
        sampled_tree_preference_results[[length(sampled_tree_preference_results) + 1]] <-
          sampled_tree_rates$preferences |>
          mutate(
            simulation = simulation_id,
            sampling_scheme = sampling_scheme,
            draw = draw,
            analysis_id = analysis_id,
            retained_host_count = sampled_tree_rates$retained_host_count,
            sampled_tree_edge_count = sampled_tree_rates$edge_count,
            .before = 1
          )
        
        message("    Reconstructing MASCOT forward rates")
        mascot_results <- reconstruct_mascot_rates(
          log_path = mascot_log_path,
          simulation_id = simulation_id,
          sampling_scheme = sampling_scheme,
          draw = draw
        )
        
        mascot_rate_results[[length(mascot_rate_results) + 1]] <- mascot_results$rates |>
          mutate(analysis_id = analysis_id, .after = draw)
        
        mascot_preference_results[[length(mascot_preference_results) + 1]] <-
          mascot_results$preferences |>
          mutate(analysis_id = analysis_id, .after = draw)
        
        mascot_normalization_results[[length(mascot_normalization_results) + 1]] <-
          mascot_results$normalization_check |>
          mutate(analysis_id = analysis_id, .after = draw)

        if (!is.null(mascot_results$migration_events)) {
          mascot_event_results[[length(mascot_event_results) + 1]] <-
            mascot_results$migration_events |>
            mutate(analysis_id = analysis_id, .after = draw)
        }
      }, error = function(error) {
        processing_errors[[length(processing_errors) + 1]] <<- tibble(
          simulation = simulation_id,
          analysis_id = analysis_id,
          stage = "sampling_condition",
          error = conditionMessage(error)
        )
        message("    ERROR: ", conditionMessage(error))
      })
    }
  }, error = function(error) {
    processing_errors[[length(processing_errors) + 1]] <<- tibble(
      simulation = simulation_id,
      analysis_id = NA_character_,
      stage = "simulation",
      error = conditionMessage(error)
    )
    message("  ERROR: ", conditionMessage(error))
  })
}

full_rates <- bind_rows(full_rate_results)
full_preferences <- bind_rows(full_preference_results)
sampled_tree_rates <- bind_rows(sampled_tree_rate_results)
sampled_tree_preferences <- bind_rows(sampled_tree_preference_results)
mascot_rates <- bind_rows(mascot_rate_results)
mascot_preferences <- bind_rows(mascot_preference_results)
mascot_normalization_checks <- bind_rows(mascot_normalization_results)
mascot_migration_events <- bind_rows(mascot_event_results)
errors <- bind_rows(processing_errors)

rate_comparisons <- mascot_rates |>
  select(
    simulation,
    sampling_scheme,
    draw,
    analysis_id = analysis_id,
    origin,
    destination,
    mascot_rate_per_year_median,
    mascot_rate_per_year_mean,
    
    mascot_backward_rate_median,
    mascot_ne_ratio_median,
    
    mascot_rate_per_year_q10,
    mascot_rate_per_year_q25,
    mascot_rate_per_year_q50,
    mascot_rate_per_year_q75,
    mascot_rate_per_year_q90,
    
    mascot_rate_per_year_lower_95,
    mascot_rate_per_year_upper_95
  ) |>
  left_join(
    full_rates |>
      select(simulation, origin, destination, full_rate_per_year = rate_per_year),
    by = c("simulation", "origin", "destination")
  ) |>
  left_join(
    sampled_tree_rates |>
      select(
        simulation,
        analysis_id,
        origin,
        destination,
        sampled_tree_rate_per_year = rate_per_year,
        retained_host_count
      ),
    by = c("simulation", "analysis_id", "origin", "destination")
  ) |>
  mutate(
    mascot_minus_full = mascot_rate_per_year_median - full_rate_per_year,
    mascot_minus_sampled_tree =
      mascot_rate_per_year_median - sampled_tree_rate_per_year,
    mascot_to_full_ratio = if_else(
      full_rate_per_year > 0,
      mascot_rate_per_year_median / full_rate_per_year,
      NA_real_
    ),
    mascot_to_sampled_tree_ratio = if_else(
      sampled_tree_rate_per_year > 0,
      mascot_rate_per_year_median / sampled_tree_rate_per_year,
      NA_real_
    )
  )

write_csv(full_rates, file.path(results_dir, "full_simulation_rates.csv"), na = "NA")
write_csv(
  full_preferences,
  file.path(results_dir, "full_simulation_preferences.csv"),
  na = "NA"
)
write_csv(
  sampled_tree_rates,
  file.path(results_dir, "sampled_transmission_tree_rates.csv"),
  na = "NA"
)
write_csv(
  sampled_tree_preferences,
  file.path(results_dir, "sampled_transmission_tree_preferences.csv"),
  na = "NA"
)
write_csv(
  mascot_rates,
  file.path(results_dir, "mascot_forward_rates.csv"),
  na = "NA"
)
write_csv(
  mascot_preferences,
  file.path(results_dir, "mascot_forward_preferences.csv"),
  na = "NA"
)
write_csv(
  mascot_normalization_checks,
  file.path(results_dir, "mascot_normalization_checks.csv"),
  na = "NA"
)
write_csv(
  mascot_migration_events,
  file.path(results_dir, "mascot_migration_events.csv"),
  na = "NA"
)
write_csv(
  rate_comparisons,
  file.path(results_dir, "mascot_rate_comparisons.csv"),
  na = "NA"
)
write_csv(
  errors,
  file.path(results_dir, "processing_errors.csv"),
  na = "NA"
)

message("Finished. Results written to: ", results_dir)
if (nrow(errors) > 0) {
  message("Some analyses failed. See processing_errors.csv")
}
