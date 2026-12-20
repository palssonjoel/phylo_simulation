#
# Goal of this analysis is to evaluate the tool's ability to estimate migration rates
# The collected dataframes should have the same structure and comparable data.
#
# The questions are:
# 1. How well are the migration rates reconstructed as compared to the full truth
#    and the sampled truth?
#    a) Is there a difference between the sampling schemes?
# 2. Is there a difference between the tools?
#
# Metrics, inspired by https://academic.oup.com/ve/article/9/1/vead010/7028398
# 1. Correlation via Kendall's tau
# 2. Mean relative bias
# 3. Weighted interval score
#

library(tidyverse)
library(VGAM)         # for tau
library(ggpubr)       # compare means
library(scoringutils) # WIS
library(Metrics)      # mean absolute error

# Runs with low ESS, manually added
bad_runs <- tibble(
  simulation = c(2, 2, 9),
  sampling_scheme = c(
    "biased",
    "prop",
    "biased"
  ),
  draw = c(1, 2, 1)
)

# Load rate_comparisons here
dta_rates <- read.csv("output/sim_10y_10s/results/all/rate_comparisons.csv") |> 
  
  # Remove the low quality runs
  anti_join(
    bad_runs,
    by = c(
      "simulation",
      "sampling_scheme",
      "draw"
    )
  ) |> 
  mutate(
    tool = "CTMC"
    ) 

mascot_rates <- read.csv("output/sim_10y_5s/results/migration_rates/mascot_rate_comparisons.csv") |> 
  mutate(
    tool = "MASCOT"
  )

all_rates <- bind_rows(
  dta_rates,
  mascot_rates
)

################################################################################
# Prep data

# Filter data to only contain common routes - i.e., not include Romania for now
dta_common_roues <- dta_rates |>
  filter(
    origin != "Romania",
    destination != "Romania"
  ) |>
  distinct(origin, destination)

dta_rate_comparisons_common <- dta_rates |>
  semi_join(dta_common_roues, by = c("origin", "destination")) |> 
  mutate(
    quantile = ntile(full_rate_per_year , n=4)
  )

mascot_rates_comparisons <- mascot_rates |> 
  mutate(
    quantile = ntile(full_rate_per_year , n=4)
  )

all_rates_comparisons <- bind_rows(
  dta_rate_comparisons_common,
  mascot_rates_comparisons
)

all_rates_comparisons |>
  group_by(sampling_scheme, tool) |>
  summarise(
    n_sampled = sum(
      is.finite(dta_rate_per_year_median) &
        is.finite(sampled_tree_rate_per_year)
    ),
    n_full = sum(
      is.finite(dta_rate_per_year_median) &
        is.finite(full_rate_per_year)
    ),
    
    mean_error_sampled = mean(
      dta_rate_per_year_median - sampled_tree_rate_per_year,
      na.rm = TRUE
    ),
    mean_abs_error_sampled = mean(
      abs(dta_rate_per_year_median - sampled_tree_rate_per_year),
      na.rm = TRUE
    ),
    rmse_sampled = sqrt(mean(
      (dta_rate_per_year_median - sampled_tree_rate_per_year)^2,
      na.rm = TRUE
    )),
    
    mean_error_full = mean(
      dta_rate_per_year_median - full_rate_per_year,
      na.rm = TRUE
    ),
    mean_abs_error_full = mean(
      abs(dta_rate_per_year_median - full_rate_per_year),
      na.rm = TRUE
    ),
    rmse_full = sqrt(mean(
      (dta_rate_per_year_median - full_rate_per_year)^2,
      na.rm = TRUE
    )),
  ) 

################################################################################
# Calculate Kendall's tau

# For each metric, comparisons are:
#  - Tool output vs full rate
#  - Tool output vs sampled rate
# 
# Generally, medians will be used as it's les susceptible to extremes.

tau_by_replicate <- all_rates_comparisons |>
  filter(
    is.finite(full_rate_per_year),
    is.finite(dta_rate_per_year_median)
  ) |>
  group_by(simulation, sampling_scheme, draw, tool) |>
  summarise(
    n_routes_full_vs_dta = sum(
      complete.cases(
        full_rate_per_year,
        dta_rate_per_year_median
      )
    ),
    
    n_routes_sampled_vs_dta = sum(
      complete.cases(
        sampled_tree_rate_per_year,
        dta_rate_per_year_median
      )
    ),
    
    n_routes_full_vs_sampled = sum(
      complete.cases(
        full_rate_per_year,
        sampled_tree_rate_per_year
      )
    ),
    tau_full_vs_dta = cor(
      full_rate_per_year,
      dta_rate_per_year_median,
      method = "kendall",
      use = "complete.obs"),
      
      tau_sampled_vs_dta = cor(
        sampled_tree_rate_per_year,
        dta_rate_per_year_median,
        method = "kendall",
        use = "complete.obs"),
    
    tau_full_vs_sampled = cor(
      full_rate_per_year,
      sampled_tree_rate_per_year,
      method = "kendall",
      use = "complete.obs"),
    .groups = "drop"
  )

tau_by_replicate |> print(n=100)

comparisons <- list(
  c("tau_full_vs_dta", "tau_sampled_vs_dta"),
  c("tau_full_vs_dta", "tau_full_vs_sampled")#,
 #c("tau_sampled_vs_dta", "tau_full_vs_sampled")
)

tau_plot <- tau_by_replicate |> 
  pivot_longer(
    cols = c("tau_full_vs_dta", "tau_sampled_vs_dta"),
    names_to = "comparison",
    values_to = "score"
  ) |>
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "tau_full_vs_dta",
        "tau_sampled_vs_dta"
      ),
      labels = c(
        "Full simulation",
        "Sampled tree"
      )
    )
  ) |> 
  ggplot(aes(comparison, score, fill = sampling_scheme)) +
  geom_violin(
    position = position_dodge(width = 0.8),
    alpha = 0.5,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.12,
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_point(
    aes(
      colour = sampling_scheme
    ),
    position = position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  stat_compare_means(
    aes(group = sampling_scheme),
    method = "wilcox.test",
    method.args = list(
      paired = TRUE,
      exact = FALSE
    ),
    label = "p.format"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = expression(tau),
    fill = "Sampling scheme"
  ) + coord_cartesian(ylim = c(-1, 1))
tau_plot
################################################################################
# Relative bias

rel_bias <- dta_rate_comparisons_common |>
  mutate(
    full_relative_bias = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(dta_rate_per_year_median),
      (dta_rate_per_year_median - full_rate_per_year) /
        full_rate_per_year,
      NA_real_
    ),
    
    sampled_relative_bias = if_else(
      is.finite(sampled_tree_rate_per_year) &
        sampled_tree_rate_per_year > 0 &
        is.finite(dta_rate_per_year_median),
      (dta_rate_per_year_median - sampled_tree_rate_per_year) /
        sampled_tree_rate_per_year,
      NA_real_
    ),
    
    sampled_vs_full_bias = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(sampled_tree_rate_per_year),
      (sampled_tree_rate_per_year - full_rate_per_year) /
        full_rate_per_year,
      NA_real_
    )
  ) |>
  group_by(simulation, sampling_scheme, draw) |>
  summarise(
    n_routes_full = sum(!is.na(full_relative_bias)),
    n_routes_sampled_tree = sum(!is.na(sampled_relative_bias)),
    n_routes_full_vs_sampled = sum(!is.na(sampled_vs_full_bias)),
    
    dta_vs_full_bias = mean(
      full_relative_bias,
      na.rm = TRUE
    ) * 100,
    
    dta_vs_sampled_bias = mean(
      sampled_relative_bias,
      na.rm = TRUE
    ) * 100,
    
    sampled_vs_full_bias = mean(
      sampled_vs_full_bias,
      na.rm = TRUE
    ) * 100,
    
    .groups = "drop"
  )

rel_bias |> print(n=100)

bias_long <- rel_bias |>
  select(!sampled_vs_full_bias) |> 
  pivot_longer(
    cols = c(
      dta_vs_full_bias,
      dta_vs_sampled_bias
    ),
    names_to = "comparison",
    values_to = "score"
  ) |>
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "dta_vs_full_bias",
        "dta_vs_sampled_bias"
      ),
      labels = c(
        "Full simulation",
        "Sampled tree"
      )
    ),
    sampling_scheme = factor(
      sampling_scheme,
      levels = c("biased", "prop"),
      labels = c("Biased", "Proportional")
    )
  )

dta_bias <- ggplot(
  bias_long,
  aes(
    x = comparison,
    y = score,
    fill = sampling_scheme
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey35"
  ) +
  geom_violin(
    position = position_dodge(width = 0.8),
    alpha = 0.45,
    trim = FALSE,
    colour = "grey25"
  ) +
  geom_boxplot(
    width = 0.14,
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_point(
    aes(
      colour = sampling_scheme
    ),
    position = position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "Biased" = "#F8766D",
      "Proportional" = "#00BFC4"
    )
  ) +
  scale_colour_manual(
    values = c(
      "Biased" = "#C44E4A",
      "Proportional" = "#008C95"
    )
  ) +
  labs(
    x = NULL,
    y = "Mean relative bias",
    fill = "Sampling scheme"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(,
      hjust = 1
    ),
    legend.position = "right"
  ) +
  stat_compare_means(
    aes(group = sampling_scheme),
    method = "wilcox.test",
    method.args = list(
      paired = TRUE,
      exact = FALSE
    ),
    label = "p.format"
  )

dta_bias

################################################################################
# WIS

create_routes <- function(data) {
  data <- data |> 
    mutate(
      route = paste0(origin, "_", destination)
    ) |> 
    relocate(route, .after = destination)
  return(data)
}

create_wis_data <- function() {
  quantile_level <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  
}

full_sim_data  <- read.csv("output/sim_10y_10s/results/all/full_simulation_rates.csv")
full_dta_data  <- read.csv("output/sim_10y_10s/results/all/dta_absolute_rates.csv")
full_tree_data <-read.csv("output/sim_10y_10s/results/all/sampled_transmission_tree_rates.csv")

# Add routes
full_sim_data <- create_routes(full_sim_data)
full_dta_data <- create_routes(full_dta_data)
full_tree_data <- create_routes(full_tree_data)

# Create WIS datasets
# Only the predicted data (DTA) needs to be in a matrix structure with quantiles.

create_wis_data <- function(
    full_sim_data,
    full_dta_data,
    full_tree_data = NULL
) {
  quantile_level <- c(
    0.10,
    0.25,
    0.50,
    0.75,
    0.90
  )
  
  quantile_columns <- c(
    "dta_rate_per_year_q10",
    "dta_rate_per_year_q25",
    "dta_rate_per_year_q50",
    "dta_rate_per_year_q75",
    "dta_rate_per_year_q90"
  )
  
  group_columns <- c(
    "simulation",
    "sampling_scheme",
    "draw"
  )
  
  required_dta_columns <- c(
    group_columns,
    "route",
    quantile_columns
  )
  
  missing_dta_columns <- setdiff(
    required_dta_columns,
    names(full_dta_data)
  )
  
  if (length(missing_dta_columns) > 0) {
    stop(
      "The DTA data is missing: ",
      paste(missing_dta_columns, collapse = ", ")
    )
  }
  
  full_truth <- full_sim_data |>
    select(
      simulation,
      route,
      full_rate_per_year = rate_per_year
    )
  
  combined_data <- full_dta_data |>
    left_join(
      full_truth,
      by = c("simulation", "route")
    )
  
  if (!is.null(full_tree_data)) {
    sampled_tree_truth <- full_tree_data |>
      select(
        simulation,
        sampling_scheme,
        draw,
        route,
        sampled_tree_rate_per_year = rate_per_year
      )
    
    combined_data <- combined_data |>
      left_join(
        sampled_tree_truth,
        by = c(
          "simulation",
          "sampling_scheme",
          "draw",
          "route"
        )
      )
  }
  
  create_inputs_for_truth <- function(
    data,
    observed_column
  ) {
    required_columns <- c(
      group_columns,
      "route",
      observed_column,
      quantile_columns
    )
    
    missing_columns <- setdiff(
      required_columns,
      names(data)
    )
    
    if (length(missing_columns) > 0) {
      stop(
        "Missing columns for ",
        observed_column,
        ": ",
        paste(missing_columns, collapse = ", ")
      )
    }
    
    valid_data <- data |>
      filter(
        if_all(
          all_of(
            c(observed_column, quantile_columns)
          ),
          is.finite
        )
      )
    
    duplicate_routes <- valid_data |>
      group_by(
        across(
          all_of(
            c(group_columns, "route")
          )
        )
      ) |>
      summarise(
        n_rows = n(),
        .groups = "drop"
      ) |>
      filter(n_rows > 1)
    
    if (nrow(duplicate_routes) > 0) {
      stop(
        "More than one row exists for at least one ",
        "replicate-route combination"
      )
    }
    
    valid_data |>
      group_by(
        across(all_of(group_columns))
      ) |>
      group_nest() |>
      mutate(
        route_data = purrr::map(
          data,
          ~ .x |>
            arrange(route)
        ),
        
        routes = purrr::map(
          route_data,
          ~ .x$route
        ),
        
        observed = purrr::map(
          route_data,
          ~ .x[[observed_column]]
        ),
        
        predicted = purrr::map(
          route_data,
          ~ as.matrix(
            .x |>
              select(all_of(quantile_columns))
          )
        )
      ) |>
      select(
        all_of(group_columns),
        routes,
        observed,
        predicted
      )
  }
  
  full_inputs <- create_inputs_for_truth(
    data = combined_data,
    observed_column = "full_rate_per_year"
  )
  
  sampled_tree_inputs <- NULL
  
  if (!is.null(full_tree_data)) {
    sampled_tree_inputs <- create_inputs_for_truth(
      data = combined_data,
      observed_column = "sampled_tree_rate_per_year"
    )
  }
  
  list(
    quantile_level = quantile_level,
    quantile_columns = quantile_columns,
    full = full_inputs,
    sampled_tree = sampled_tree_inputs
  )
}

calculate_wis_by_replicate <- function(
    wis_inputs,
    quantile_level
) {
  wis_inputs |>
    mutate(
      route_wis = purrr::map2(
        observed,
        predicted,
        ~ scoringutils::wis(
          observed = .x,
          predicted = .y,
          quantile_level = quantile_level,
          na.rm = TRUE
        )
      ),
      
      mean_wis = purrr::map_dbl(
        route_wis,
        ~ mean(.x, na.rm = TRUE)
      )
    ) |>
    select(
      simulation,
      sampling_scheme,
      draw,
      mean_wis
    )
}

# Get WIS data matrix
wis_data <- create_wis_data(
  full_sim_data = full_sim_data,
  full_dta_data = full_dta_data,
  full_tree_data = full_tree_data
)

# Get WIS for full simulation truth and sampled tree truth
wis_full <- calculate_wis_by_replicate(
  wis_inputs = wis_data$full,
  quantile_level = wis_data$quantile_level
) |>
  mutate(
    truth_definition = "full_simulation"
  )

wis_sampled_tree <- calculate_wis_by_replicate(
  wis_inputs = wis_data$sampled_tree,
  quantile_level = wis_data$quantile_level
) |>
  mutate(
    truth_definition = "sampled_tree"
  )

wis_by_replicate <- bind_rows(
  wis_full,
  wis_sampled_tree
)

dta_wis_plot <- wis_by_replicate |> 
  ggplot(
    aes(truth_definition, mean_wis, fill = sampling_scheme)
  ) +
  geom_violin(
    position = position_dodge(width = 0.8),
    alpha = 0.5,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.12,
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_point(
    aes(
      colour = sampling_scheme
    ),
    position = position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  theme_classic() +
  labs(
    x = "Truth definition",
    y = "Mean WIS",
    fill = "Sampling scheme"
  ) +
  stat_compare_means(
    aes(group = sampling_scheme),
    method = "wilcox.test",
    method.args = list(
      paired = TRUE,
      exact = FALSE
    ),
    label = "p.format"
  ) +
  theme(
    legend.position = "none"
  )

dta_wis_plot


################################################################################
# Combine plots

tau_plot / dta_bias / dta_wis_plot


################################################################################
# Are certain routes performing better than others?

# Calculated metrics:
#  - Absolute error: Difference between estimate and real
#  - Relative error: Difference divided by estimate, i.e.e proportional bias
#  - Absolute log-ratio error: log(estimate / real), measures multiplicative error
#  - WIS: Evaluates posterior forecast, lower values better

wis_quantile_levels <- c(
  0.10,
  0.25,
  0.50,
  0.75,
  0.90
)

calculate_single_wis <- function(
    observed,
    q10,
    q25,
    q50,
    q75,
    q90
) {
  values <- c(
    observed,
    q10,
    q25,
    q50,
    q75,
    q90
  )
  
  if (any(!is.finite(values))) {
    return(NA_real_)
  }
  
  predicted <- matrix(
    c(q10, q25, q50, q75, q90),
    nrow = 1
  )
  
  as.numeric(
    scoringutils::wis(
      observed = observed,
      predicted = predicted,
      quantile_level = wis_quantile_levels,
      na.rm = TRUE
    )
  )
}

full_truth <- full_sim_data |>
  select(
    simulation,
    route,
    full_rate_per_year = rate_per_year
  )

dta_with_full_truth <- full_dta_data |>
  left_join(
    full_truth,
    by = c("simulation", "route")
  )

route_performance <- dta_with_full_truth |>
  mutate(
    route_intensity = full_rate_per_year,
    
    absolute_error = if_else(
      is.finite(full_rate_per_year) &
        is.finite(dta_rate_per_year_median),
      abs(
        dta_rate_per_year_median -
          full_rate_per_year
      ),
      NA_real_
    ),
    
    signed_relative_error = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(dta_rate_per_year_median),
      (
        dta_rate_per_year_median -
          full_rate_per_year
      ) / full_rate_per_year,
      NA_real_
    ),
    
    absolute_log_ratio_error = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(dta_rate_per_year_median) &
        dta_rate_per_year_median > 0,
      abs(
        log(
          dta_rate_per_year_median /
            full_rate_per_year
        )
      ),
      NA_real_
    ),
    
    coverage_95 = if_else(
      is.finite(full_rate_per_year) &
        is.finite(dta_rate_per_year_lower_95) &
        is.finite(dta_rate_per_year_upper_95),
      as.numeric(
        full_rate_per_year >=
          dta_rate_per_year_lower_95 &
          full_rate_per_year <=
          dta_rate_per_year_upper_95
      ),
      NA_real_
    ),
    
    route_wis = purrr::pmap_dbl(
      list(
        full_rate_per_year,
        dta_rate_per_year_q10,
        dta_rate_per_year_q25,
        dta_rate_per_year_q50,
        dta_rate_per_year_q75,
        dta_rate_per_year_q90
      ),
      calculate_single_wis
    )
  )

# Create long table for plotting
performance_long <- route_performance |>
  select(
    simulation,
    sampling_scheme,
    draw,
    route,
    route_intensity,
    absolute_error,
    signed_relative_error,
    absolute_log_ratio_error,
    route_wis
  ) |>
  pivot_longer(
    cols = c(
      absolute_error,
      signed_relative_error,
      absolute_log_ratio_error,
      route_wis
    ),
    names_to = "metric",
    values_to = "score"
  ) |>
  mutate(
    metric = factor(
      metric,
      levels = c(
        "absolute_error",
        "signed_relative_error",
        "absolute_log_ratio_error",
        "route_wis"
      ),
      labels = c(
        "Absolute error",
        "Signed relative error",
        "Absolute log-ratio error",
        "WIS"
      )
    )
  ) |>
  filter(
    is.finite(route_intensity),
    route_intensity > 0,
    is.finite(score)
  )

# Plot performance measures
ggplot(
  performance_long,
  aes(
    x = route_intensity,
    y = score,
    colour = sampling_scheme
  )
) +
  geom_point(
    alpha = 0.45,
    position = position_jitter(
      width = 0,
      height = 0
    )
  ) +
  geom_smooth(
    method = "loess",
    se = TRUE,
    formula = y ~ x
  ) +
  scale_x_log10() +
  facet_wrap(
    ~ metric,
    scales = "free_y"
  ) +
  labs(
    x = "Full-simulation route intensity per year",
    y = "Performance measure",
    colour = "Sampling scheme"
  ) +
  theme_classic()


# I don't really understand the above metrics except WIS.

# Summarize performance to identify bad routes
route_performance_summary <- route_performance |>
  group_by(sampling_scheme, route) |>
  summarise(
    median_route_intensity = median(
      route_intensity,
      na.rm = TRUE
    ),
    
    median_absolute_error = median(
      absolute_error,
      na.rm = TRUE
    ),
    
    median_signed_relative_error = median(
      signed_relative_error,
      na.rm = TRUE
    ),
    
    median_absolute_log_ratio_error = median(
      absolute_log_ratio_error,
      na.rm = TRUE
    ),
    
    median_wis = median(
      route_wis,
      na.rm = TRUE
    ),
    
    coverage_95 = mean(
      coverage_95,
      na.rm = TRUE
    ),
    
    n_replicates = n(),
    
    .groups = "drop"
  )







