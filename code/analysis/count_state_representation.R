




library(dplyr)
library(tidyr)
library(purrr)
library(readr)

count_state_representation <- function(simulation_dir) {
  simulation <- basename(
    normalizePath(simulation_dir)
  )
  
  host_table_path <- file.path(
    simulation_dir,
    "reduced_host_table.rds"
  )
  
  sample_table_path <- file.path(
    simulation_dir,
    "sample_table.csv"
  )
  
  host_table <- readRDS(host_table_path) |>
    as.data.frame() |>
    transmute(
      hosts.ID = as.character(hosts.ID),
      state = as.character(current.in)
    ) |>
    filter(
      !is.na(hosts.ID),
      !is.na(state)
    )
  
  sample_table <- read.csv(
    sample_table_path,
    stringsAsFactors = FALSE
  ) |>
    transmute(
      hosts.ID = as.character(hosts.ID),
      sampling_scheme = as.character(scheme),
      draw = as.integer(draw)
    ) |>
    distinct(
      hosts.ID,
      sampling_scheme,
      draw,
      .keep_all = TRUE
    )
  
  matched_samples <- sample_table |>
    left_join(
      host_table,
      by = "hosts.ID"
    )
  
  n_unmatched <- sum(
    is.na(matched_samples$state)
  )
  
  if (n_unmatched > 0) {
    warning(
      simulation,
      ": ",
      n_unmatched,
      " sampled host IDs could not be matched to the host table"
    )
  }
  
  actual_counts <- host_table |>
    count(
      state,
      name = "simulation_count"
    )
  
  actual_total <- sum(
    actual_counts$simulation_count
  )
  
  sampled_counts <- matched_samples |>
    filter(!is.na(state)) |>
    count(
      sampling_scheme,
      draw,
      state,
      name = "sample_count"
    )
  
  sampled_totals <- matched_samples |>
    filter(!is.na(state)) |>
    count(
      sampling_scheme,
      draw,
      name = "matched_sample_total"
    )
  
  states <- sort(
    unique(
      c(
        actual_counts$state,
        sampled_counts$state
      )
    )
  )
  
  sampling_designs <- sample_table |>
    distinct(
      sampling_scheme,
      draw
    )
  
  result <- crossing(
    sampling_designs,
    state = states
  ) |>
    left_join(
      actual_counts,
      by = "state"
    ) |>
    left_join(
      sampled_counts,
      by = c(
        "sampling_scheme",
        "draw",
        "state"
      )
    ) |>
    left_join(
      sampled_totals,
      by = c(
        "sampling_scheme",
        "draw"
      )
    ) |>
    mutate(
      simulation = simulation,
      simulation_count = replace_na(
        simulation_count,
        0L
      ),
      sample_count = replace_na(
        sample_count,
        0L
      ),
      matched_sample_total = replace_na(
        matched_sample_total,
        0L
      ),
      simulation_total = actual_total,
      simulation_proportion =
        simulation_count / simulation_total,
      sample_proportion = if_else(
        matched_sample_total > 0,
        sample_count / matched_sample_total,
        NA_real_
      ),
      representation_difference =
        sample_proportion -
        simulation_proportion,
      absolute_representation_difference =
        abs(representation_difference),
      sampling_ratio = if_else(
        simulation_proportion > 0,
        sample_proportion /
          simulation_proportion,
        NA_real_
      ),
      n_unmatched_sample_hosts = n_unmatched
    ) |>
    select(
      simulation,
      sampling_scheme,
      draw,
      state,
      simulation_count,
      sample_count,
      simulation_total,
      matched_sample_total,
      simulation_proportion,
      sample_proportion,
      representation_difference,
      absolute_representation_difference,
      sampling_ratio,
      n_unmatched_sample_hosts
    ) |>
    arrange(
      simulation,
      sampling_scheme,
      draw,
      state
    )
  
  result
}

sim_dirs <- file.path("output", "sim_10y_10s", seq(1, 10))

state_representation <- map_dfr(
  sim_dirs,
  count_state_representation
)

write.csv(
  state_representation,
  "output/sim_10y_10s/results/all/state_representation.csv",
  row.names = FALSE
)
