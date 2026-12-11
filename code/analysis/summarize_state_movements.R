
library(tidyverse)
library(nosoi)

calc_moves <- function(state_table) {
  state_table |>
    arrange(hosts.ID, time.from) |>
    group_by(hosts.ID) |>
    mutate(
      from = state,
      to = lead(state)
    ) |>
    ungroup() |>
    filter(
      !is.na(from),
      !is.na(to),
      from != to
    ) |>
    count(
      from,
      to,
      name = "n_moves"
    )
}

# Separate result containers
move_results <- list()
rate_results <- list()
preference_results <- list()
total_rate_results <- list()

dirs <- list.dirs(
  ".",
  recursive = FALSE
)

for (dir in dirs) {
  
  # Skip non-simulation directories
  if (basename(dir) == "logs") next
  if (!grepl("^\\d+$", basename(dir))) next
  
  simulation <- as.integer(
    basename(dir)
  )
  
  cat(
    "Processing simulation ",
    simulation,
    "\n",
    sep = ""
  )
  
  # Load the reduced simulation
  sim <- readRDS(
    file.path(
      dir,
      "reduced_nosoi_sim.rds"
    )
  )
  
  # Extract the reduced state table
  state_table <- getTableState(sim) |>
    mutate(
      time_diff_days = time.to - time.from
    ) |>
    filter(
      !is.na(state),
      !is.na(time_diff_days),
      time_diff_days >= 0
    )
  
  # ------------------------------------------------------------
  # Movement counts
  # ------------------------------------------------------------
  
  moves <- calc_moves(
    state_table
  ) |>
    mutate(
      simulation = simulation
    )
  
  # ------------------------------------------------------------
  # Exposure time by origin state
  # ------------------------------------------------------------
  
  exposure <- state_table |>
    group_by(state) |>
    summarise(
      total_exposure_days =
        sum(time_diff_days, na.rm = TRUE),
      total_exposure_years =
        total_exposure_days / 365.25,
      .groups = "drop"
    )
  
  # ------------------------------------------------------------
  # Empirical directional rates
  # ------------------------------------------------------------
  
  movement_rates <- moves |>
    left_join(
      exposure,
      by = c("from" = "state")
    ) |>
    mutate(
      empirical_rate_per_year =
        n_moves / total_exposure_years
    ) |>
    arrange(from, to)
  
  # ------------------------------------------------------------
  # Conditional destination probabilities
  # ------------------------------------------------------------
  
  movement_preferences <- moves |>
    group_by(from) |>
    mutate(
      destination_probability =
        n_moves / sum(n_moves)
    ) |>
    ungroup() |>
    mutate(
      simulation = simulation
    )
  
  # ------------------------------------------------------------
  # Total outgoing movement rates
  # ------------------------------------------------------------
  
  total_rates <- movement_rates |>
    group_by(
      simulation,
      from
    ) |>
    summarise(
      total_outgoing_moves =
        sum(n_moves),
      
      total_exposure_days =
        first(total_exposure_days),
      
      total_exposure_years =
        first(total_exposure_years),
      
      total_outgoing_rate_per_year =
        sum(empirical_rate_per_year),
      
      .groups = "drop"
    )
  
  # Store all outputs
  rate_results[[as.character(simulation)]] <-
    movement_rates
  
  preference_results[[as.character(simulation)]] <-
    movement_preferences
  
  total_rate_results[[as.character(simulation)]] <-
    total_rates
  
  move_results[[as.character(simulation)]] <-
    moves
}

# ------------------------------------------------------------
# Combine simulations
# ------------------------------------------------------------

all_moves <- bind_rows(
  move_results
)

all_movement_rates <- bind_rows(
  rate_results
)

all_movement_preferences <- bind_rows(
  preference_results
)

all_total_rates <- bind_rows(
  total_rate_results
)

# ------------------------------------------------------------
# Save results
# ------------------------------------------------------------

dir.create(
  "simulations_summary",
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  all_moves,
  "simulations_summary/movement_counts.csv",
  row.names = FALSE
)

write.csv(
  all_movement_rates,
  "simulations_summary/movement_rates.csv",
  row.names = FALSE
)

write.csv(
  all_movement_preferences,
  "simulations_summary/movement_preferences.csv",
  row.names = FALSE
)

write.csv(
  all_total_rates,
  "simulations_summary/total_outgoing_rates.csv",
  row.names = FALSE
)

state_move_summary <- simulation_moves |>
  dplyr::group_by(state, move_type) |>
  dplyr::summarise(
    n_simulations = sum(!is.na(percentage)),
    
    mean_pct = mean(percentage, na.rm = TRUE),
    
    SD = sd(percentage, na.rm = TRUE),
    
    SE = SD / sqrt(n_simulations),
    
    CI_lower = mean_pct -
      qt(0.975, df = n_simulations - 1) * SE,
    
    CI_upper = mean_pct +
      qt(0.975, df = n_simulations - 1) * SE,
    
    .groups = "drop"
  ) |>
  dplyr::arrange(move_type, dplyr::desc(mean_pct))

# Create output directory if it doesn't exist
dir.create(
  "simulations_summary",
  showWarnings = FALSE,
  recursive = TRUE
)

# Save summary across simulations
write.csv(
  state_move_summary,
  "simulations_summary/state_move_summary.csv",
  row.names = FALSE
)

# Save individual simulation results
write.csv(
  simulation_moves,
  "simulations_summary/simulation_moves.csv",
  row.names = FALSE
)

