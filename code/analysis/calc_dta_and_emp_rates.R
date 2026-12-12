#!/usr/bin/env Rscript

# Calculate full-simulation and sampled-transmission-tree empirical rates,
# reconstruct absolute DTA rates, and compare the two truth baselines.
#
# Usage:
#   Rscript calc_dta_and_emp_rates.R /path/to/sim_10y_10s
#
# The script assumes that BEAST tip dates are relative decimal years created
# from Nosoi days / 365, as in the current analyses.

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(xml2)
  library(nosoi)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1) {
  stop("Usage: Rscript calculate_dta_and_truth_rates.R <simulation_root>")
}

simulation_root <- normalizePath(arguments[[1]], mustWork = TRUE)
results_dir <- file.path(simulation_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

days_per_year <- 365.25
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

find_analysis_xml <- function(simulation_dir, analysis_id) {
  xml_files <- list.files(
    file.path(simulation_dir, "DTA"),
    pattern = "\\.xml$",
    full.names = TRUE
  )
  
  matches <- xml_files[
    str_starts(basename(xml_files), paste0(analysis_id, "_DTA"))
  ]
  
  if (length(matches) != 1) {
    stop(
      "Expected one DTA XML for ", analysis_id,
      ", found: ", paste(basename(matches), collapse = ", ")
    )
  }
  
  matches[[1]]
}

find_analysis_log <- function(simulation_dir, analysis_id) {
  log_dir <- file.path(simulation_dir, "DTA_results", "combined")
  log_files <- list.files(log_dir, pattern = "\\.log$", full.names = TRUE)
  
  matches <- log_files[
    str_detect(basename(log_files), fixed(analysis_id)) &
      str_detect(basename(log_files), "combined\\.log$") &
      !str_detect(basename(log_files), fixed("location.rates"))
  ]
  
  if (length(matches) != 1) {
    stop(
      "Expected one regular combined DTA log for ", analysis_id,
      ", found: ", paste(basename(matches), collapse = ", ")
    )
  }
  
  matches[[1]]
}

read_beast_tip_dates <- function(xml_path) {
  xml_document <- read_xml(xml_path)
  taxa <- xml_find_all(xml_document, ".//taxon")
  
  if (length(taxa) == 0) {
    stop("No taxon elements found in DTA XML: ", xml_path)
  }
  
  get_taxon_date <- function(taxon_node) {
    date_node <- xml_find_first(taxon_node, "./date")
    date_value <- xml_attr(date_node, "value")
    
    if (is.na(date_value) || is.null(date_value)) {
      date_value <- xml_text(date_node)
    }
    
    as.numeric(date_value)
  }
  
  tibble(
    label = xml_attr(taxa, "id"),
    beast_time = map_dbl(taxa, get_taxon_date)
  ) |>
    filter(!is.na(label), !is.na(beast_time)) |>
    distinct(label, .keep_all = TRUE)
}

build_sample_data <- function(sampled_hosts, xml_path) {
  tip_dates <- read_beast_tip_dates(xml_path)
  
  samples <- tibble(host_id = sampled_hosts) |>
    left_join(tip_dates, by = c("host_id" = "label"))
  
  missing_dates <- samples |>
    filter(is.na(beast_time)) |>
    pull(host_id)
  
  if (length(missing_dates) > 0) {
    stop(
      "Sampling dates were not found in the DTA XML for: ",
      paste(missing_dates, collapse = ", ")
    )
  }
  
  data.table(
    hosts = samples$host_id,
    times = samples$beast_time * days_per_year,
    labels = samples$host_id
  )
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

extract_retained_hosts <- function(sampled_tree) {
  tree_data <- as_tibble(sampled_tree@data)
  host_column <- first_existing_column(tree_data, c("host", "hosts.ID"))
  
  if (is.na(host_column)) {
    stop("The sampled transmission tree does not contain a host column.")
  }
  
  tree_data |>
    transmute(host_id = as.character(.data[[host_column]])) |>
    filter(!is.na(host_id), host_id != "") |>
    distinct() |>
    pull(host_id)
}

# -----------------------------------------------------------------------------
# DTA absolute-rate reconstruction
# -----------------------------------------------------------------------------

summarise_posterior_matrix <- function(sample_matrix, pair_info, value_name) {
  tibble(
    origin = pair_info$origin,
    destination = pair_info$destination,
    !!paste0(value_name, "_mean") := colMeans(sample_matrix, na.rm = TRUE),
    !!paste0(value_name, "_median") := apply(sample_matrix, 2, median, na.rm = TRUE),
    !!paste0(value_name, "_lower_95") := apply(
      sample_matrix,
      2,
      quantile,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
    !!paste0(value_name, "_upper_95") := apply(
      sample_matrix,
      2,
      quantile,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

reconstruct_dta_rates <- function(log_path, simulation_id, sampling_scheme, draw) {
  dta_log <- readr::read_tsv(
    log_path,
    comment = "#",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )
  
  rate_columns <- grep("^location\\.rates\\.", names(dta_log), value = TRUE)
  clock_column <- first_existing_column(
    dta_log,
    c("location.clock.rate", "location.rate", "location.meanRate")
  )
  
  if (length(rate_columns) != 72) {
    stop("Expected 72 location-rate columns, found ", length(rate_columns))
  }
  if (is.na(clock_column)) {
    stop("No location clock-rate column found in ", log_path)
  }
  
  pair_info <- tibble(
    column = rate_columns,
    route = str_remove(rate_columns, "^location\\.rates\\.")
  ) |>
    mutate(
      parts = str_split_fixed(route, fixed("."), 2),
      origin = parts[, 1],
      destination = parts[, 2]
    ) |>
    select(-parts)
  
  state_names <- unique(c(pair_info$origin, pair_info$destination))
  state_count <- length(state_names)
  state_frequencies <- rep(1 / state_count, state_count)
  names(state_frequencies) <- state_names
  
  posterior <- dta_log |>
    select(all_of(c(clock_column, rate_columns))) |>
    mutate(across(everything(), as.numeric)) |>
    drop_na()
  
  if (nrow(posterior) == 0) {
    stop("No complete posterior rows available in ", log_path)
  }
  
  origin_index <- match(pair_info$origin, state_names)
  destination_index <- match(pair_info$destination, state_names)
  rate_matrix_dimension <- length(pair_info$origin)
  
  absolute_rate_samples <- t(vapply(seq_len(nrow(posterior)), function(row_index) {
    relative_matrix <- matrix(
      0,
      nrow = state_count,
      ncol = state_count,
      dimnames = list(state_names, state_names)
    )
    
    relative_values <- as.numeric(posterior[row_index, rate_columns])
    relative_matrix[cbind(origin_index, destination_index)] <- relative_values
    
    raw_matrix <- sweep(
      relative_matrix,
      MARGIN = 2,
      STATS = state_frequencies,
      FUN = "*"
    )
    diag(raw_matrix) <- -rowSums(raw_matrix)
    
    normalization_factor <- -sum(
      state_frequencies * diag(raw_matrix)
    )
    
    absolute_matrix <- as.numeric(posterior[[clock_column]][row_index]) *
      raw_matrix / normalization_factor
    
    absolute_matrix[cbind(origin_index, destination_index)]
  }, numeric(rate_matrix_dimension)))
  
  pair_labels <- paste(pair_info$origin, pair_info$destination, sep = "__")
  colnames(absolute_rate_samples) <- pair_labels
  
  absolute_rate_summary <- summarise_posterior_matrix(
    absolute_rate_samples,
    pair_info,
    "dta_rate_per_year"
  ) |>
    mutate(
      simulation = simulation_id,
      sampling_scheme = sampling_scheme,
      draw = draw,
      .before = 1
    )
  
  preference_samples <- absolute_rate_samples
  for (origin_state in state_names) {
    origin_columns <- which(pair_info$origin == origin_state)
    if (length(origin_columns) > 0) {
      row_totals <- rowSums(absolute_rate_samples[, origin_columns, drop = FALSE])
      preference_samples[, origin_columns] <- sweep(
        absolute_rate_samples[, origin_columns, drop = FALSE],
        MARGIN = 1,
        STATS = row_totals,
        FUN = "/"
      )
    }
  }
  
  preference_summary <- summarise_posterior_matrix(
    preference_samples,
    pair_info,
    "dta_preference"
  ) |>
    mutate(
      simulation = simulation_id,
      sampling_scheme = sampling_scheme,
      draw = draw,
      .before = 1
    )
  
  normalization_check <- tibble(
    simulation = simulation_id,
    sampling_scheme = sampling_scheme,
    draw = draw,
    posterior_samples = nrow(posterior),
    location_clock_rate_mean = mean(posterior[[clock_column]], na.rm = TRUE),
    location_clock_rate_median = median(posterior[[clock_column]], na.rm = TRUE)
  )
  
  list(
    rates = absolute_rate_summary,
    preferences = preference_summary,
    normalization_check = normalization_check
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

if (nrow(simulation_directories) == 0) {
  stop("No numbered simulation directories found under ", simulation_root)
}

full_rate_results <- list()
full_preference_results <- list()
sampled_tree_rate_results <- list()
sampled_tree_preference_results <- list()
dta_rate_results <- list()
dta_preference_results <- list()
normalization_results <- list()
processing_errors <- list()

for (directory_index in seq_len(nrow(simulation_directories))) {
  simulation_id <- simulation_directories$simulation[[directory_index]]
  simulation_dir <- simulation_directories$path[[directory_index]]
  
  message("Processing simulation ", simulation_id)
  
  tryCatch({
    simulation_object <- readRDS(
      file.path(simulation_dir, "reduced_nosoi_sim.rds")
    )
    state_table <- getTableState(simulation_object, pop = "A")
    total_simulation_time <- as.numeric(simulation_object$total.time)
    
    full_rates <- calculate_empirical_rates(
      state_table = state_table,
      total_time = total_simulation_time
    )
    
    full_rate_results[[length(full_rate_results) + 1]] <- full_rates$rates |>
      mutate(simulation = simulation_id, .before = 1)
    
    full_preference_results[[length(full_preference_results) + 1]] <- full_rates$preferences |>
      mutate(simulation = simulation_id, .before = 1)
    
    full_tree <- getTransmissionTree(simulation_object)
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
        
        xml_path <- find_analysis_xml(simulation_dir, analysis_id)
        dta_log_path <- find_analysis_log(simulation_dir, analysis_id)
        
        samples <- build_sample_data(selected_hosts, xml_path)
        
        sampled_tree <- sampleTransmissionTree(
          nosoiInf = simulation_object,
          tree = full_tree,
          samples = samples
        )
        
        sampled_tip_labels <- as.character(sampled_tree@phylo$tip.label)
        missing_sampled_tips <- setdiff(selected_hosts, sampled_tip_labels)
        if (length(missing_sampled_tips) > 0) {
          stop(
            "Sampled tree is missing selected tips: ",
            paste(missing_sampled_tips, collapse = ", ")
          )
        }
        
        retained_hosts <- extract_retained_hosts(sampled_tree)
        
        sampled_tree_rates <- calculate_empirical_rates(
          state_table = state_table,
          total_time = total_simulation_time,
          host_ids = retained_hosts
        )
        
        sampled_tree_rate_results[[length(sampled_tree_rate_results) + 1]] <-
          sampled_tree_rates$rates |>
          mutate(
            simulation = simulation_id,
            sampling_scheme = sampling_scheme,
            draw = draw,
            analysis_id = analysis_id,
            retained_host_count = length(retained_hosts),
            .before = 1
          )
        
        sampled_tree_preference_results[[length(sampled_tree_preference_results) + 1]] <-
          sampled_tree_rates$preferences |>
          mutate(
            simulation = simulation_id,
            sampling_scheme = sampling_scheme,
            draw = draw,
            analysis_id = analysis_id,
            retained_host_count = length(retained_hosts),
            .before = 1
          )
        
        dta_results <- reconstruct_dta_rates(
          log_path = dta_log_path,
          simulation_id = simulation_id,
          sampling_scheme = sampling_scheme,
          draw = draw
        )
        
        dta_rate_results[[length(dta_rate_results) + 1]] <- dta_results$rates |>
          mutate(analysis_id = analysis_id, .after = draw)
        
        dta_preference_results[[length(dta_preference_results) + 1]] <-
          dta_results$preferences |>
          mutate(analysis_id = analysis_id, .after = draw)
        
        normalization_results[[length(normalization_results) + 1]] <-
          dta_results$normalization_check |>
          mutate(analysis_id = analysis_id, .after = draw)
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
dta_rates <- bind_rows(dta_rate_results)
dta_preferences <- bind_rows(dta_preference_results)
normalization_checks <- bind_rows(normalization_results)
errors <- bind_rows(processing_errors)

rate_comparisons <- dta_rates |>
  select(
    simulation,
    sampling_scheme,
    draw,
    analysis_id,
    origin,
    destination,
    dta_rate_per_year_median,
    dta_rate_per_year_mean,
    dta_rate_per_year_lower_95,
    dta_rate_per_year_upper_95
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
    dta_minus_full = dta_rate_per_year_median - full_rate_per_year,
    dta_minus_sampled_tree = dta_rate_per_year_median - sampled_tree_rate_per_year,
    dta_to_full_ratio = dta_rate_per_year_median / full_rate_per_year,
    dta_to_sampled_tree_ratio = dta_rate_per_year_median / sampled_tree_rate_per_year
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
  dta_rates,
  file.path(results_dir, "dta_absolute_rates.csv"),
  na = "NA"
)
write_csv(
  dta_preferences,
  file.path(results_dir, "dta_preferences.csv"),
  na = "NA"
)
write_csv(
  normalization_checks,
  file.path(results_dir, "dta_normalization_checks.csv"),
  na = "NA"
)
write_csv(
  rate_comparisons,
  file.path(results_dir, "rate_comparisons.csv"),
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