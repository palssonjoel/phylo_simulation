################################################################################
# Goal of this analysis is to evaluate the tool's ability to estimate
# migration rates.
#
# The collected dataframes should have the same structure and comparable data.
#
# The questions are:
# 1. How well are the migration rates reconstructed as compared to the full
#    truth and the sampled truth?
#    a) Is there a difference between the sampling schemes?
# 2. Is there a difference between the tools?
#
# Metrics:
# 1. Correlation via Kendall's tau
# 2. Mean relative bias
# 3. Weighted interval score
################################################################################

library(tidyverse)
library(VGAM)
library(ggpubr)
library(scoringutils)
library(Metrics)
library(patchwork)

################################################################################
# Runs with low ESS, manually added
################################################################################

bad_runs <- tibble(
  simulation = c(2, 2, 9),
  sampling_scheme = c(
    "biased",
    "prop",
    "biased"
  ),
  draw = c(1, 2, 1)
)

################################################################################
# Load rate comparisons
################################################################################

# Convert the tool-specific names to common names so that the rest of the
# analysis can use the same code for both tools.

dta_rates <- read.csv(
  "output/sim_10y_10s/results/all/rate_comparisons.csv"
) |>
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
  ) |>
  rename_with(
    ~ str_replace(
      .x,
      "^dta",
      "tool"
    ),
    starts_with("dta")
  )

mascot_rates <- read.csv(
  "output/sim_10y_5s/results/migration_rates/mascot_rate_comparisons.csv"
) |>
  mutate(
    tool = "MASCOT"
  ) |>
  rename_with(
    ~ str_replace(
      .x,
      "^mascot",
      "tool"
    ),
    starts_with("mascot")
  )

all_rates <- bind_rows(
  dta_rates,
  mascot_rates
)

################################################################################
# Prep data
################################################################################

# No common-route filtering is used here.
#
# CTMC contains Romania, whereas MASCOT does not. Since all comparisons below
# include tool in the grouping, each tool is evaluated using the routes
# available for that tool.

all_rates_comparisons <- all_rates |>
  mutate(
    quantile = ntile(
      full_rate_per_year,
      n = 4
    )
  )

################################################################################
# General summary statistics
################################################################################

all_rates_comparisons |>
  group_by(
    sampling_scheme,
    tool
  ) |>
  summarise(
    n_sampled = sum(
      is.finite(tool_rate_per_year_median) &
        is.finite(sampled_tree_rate_per_year)
    ),
    
    n_full = sum(
      is.finite(tool_rate_per_year_median) &
        is.finite(full_rate_per_year)
    ),
    
    mean_error_sampled = mean(
      tool_rate_per_year_median -
        sampled_tree_rate_per_year,
      na.rm = TRUE
    ),
    
    mean_abs_error_sampled = mean(
      abs(
        tool_rate_per_year_median -
          sampled_tree_rate_per_year
      ),
      na.rm = TRUE
    ),
    
    rmse_sampled = sqrt(
      mean(
        (
          tool_rate_per_year_median -
            sampled_tree_rate_per_year
        )^2,
        na.rm = TRUE
      )
    ),
    
    mean_error_full = mean(
      tool_rate_per_year_median -
        full_rate_per_year,
      na.rm = TRUE
    ),
    
    mean_abs_error_full = mean(
      abs(
        tool_rate_per_year_median -
          full_rate_per_year
      ),
      na.rm = TRUE
    ),
    
    rmse_full = sqrt(
      mean(
        (
          tool_rate_per_year_median -
            full_rate_per_year
        )^2,
        na.rm = TRUE
      )
    ),
    
    .groups = "drop"
  )

################################################################################
# Calculate Kendall's tau
################################################################################

safe_kendall <- function(x, y) {
  valid <- complete.cases(x, y)
  
  if (sum(valid) < 2) {
    return(NA_real_)
  }
  
  cor(
    x[valid],
    y[valid],
    method = "kendall"
  )
}

tau_by_replicate <- all_rates_comparisons |>
  group_by(
    simulation,
    sampling_scheme,
    draw,
    tool
  ) |>
  summarise(
    n_routes_full_vs_tool = sum(
      complete.cases(
        full_rate_per_year,
        tool_rate_per_year_median
      )
    ),
    
    n_routes_sampled_vs_tool = sum(
      complete.cases(
        sampled_tree_rate_per_year,
        tool_rate_per_year_median
      )
    ),
    
    n_routes_full_vs_sampled = sum(
      complete.cases(
        full_rate_per_year,
        sampled_tree_rate_per_year
      )
    ),
    
    tau_full_vs_tool = safe_kendall(
      full_rate_per_year,
      tool_rate_per_year_median
    ),
    
    tau_sampled_vs_tool = safe_kendall(
      sampled_tree_rate_per_year,
      tool_rate_per_year_median
    ),
    
    tau_full_vs_sampled = safe_kendall(
      full_rate_per_year,
      sampled_tree_rate_per_year
    ),
    
    .groups = "drop"
  )

tau_by_replicate |>
  print(n = 100)

tau_long <- tau_by_replicate |>
  pivot_longer(
    cols = c(
      tau_full_vs_tool,
      tau_sampled_vs_tool
    ),
    names_to = "comparison",
    values_to = "score"
  ) |>
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "tau_full_vs_tool",
        "tau_sampled_vs_tool"
      ),
      labels = c(
        "Full simulation",
        "Sampled tree"
      )
    )
  )

tau_plot <- tau_long |>
  ggplot(
    aes(
      comparison,
      score,
      fill = sampling_scheme
    )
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
  facet_wrap(
    ~ tool,
    nrow = 1,
    scales = "fixed"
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
  ) +
  coord_cartesian(
    ylim = c(-1, 1)
  )

tau_plot

################################################################################
# Relative bias
################################################################################

rel_bias <- all_rates_comparisons |>
  mutate(
    full_relative_bias = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(tool_rate_per_year_median),
      
      (
        tool_rate_per_year_median -
          full_rate_per_year
      ) / full_rate_per_year,
      
      NA_real_
    ),
    
    sampled_relative_bias = if_else(
      is.finite(sampled_tree_rate_per_year) &
        sampled_tree_rate_per_year > 0 &
        is.finite(tool_rate_per_year_median),
      
      (
        tool_rate_per_year_median -
          sampled_tree_rate_per_year
      ) / sampled_tree_rate_per_year,
      
      NA_real_
    ),
    
    sampled_vs_full_bias = if_else(
      is.finite(full_rate_per_year) &
        full_rate_per_year > 0 &
        is.finite(sampled_tree_rate_per_year),
      
      (
        sampled_tree_rate_per_year -
          full_rate_per_year
      ) / full_rate_per_year,
      
      NA_real_
    )
  ) |>
  group_by(
    simulation,
    sampling_scheme,
    draw,
    tool
  ) |>
  summarise(
    n_routes_full = sum(
      !is.na(full_relative_bias)
    ),
    
    n_routes_sampled_tree = sum(
      !is.na(sampled_relative_bias)
    ),
    
    n_routes_full_vs_sampled = sum(
      !is.na(sampled_vs_full_bias)
    ),
    
    tool_vs_full_bias = mean(
      full_relative_bias,
      na.rm = TRUE
    ) * 100,
    
    tool_vs_sampled_bias = mean(
      sampled_relative_bias,
      na.rm = TRUE
    ) * 100,
    
    sampled_vs_full_bias = mean(
      sampled_vs_full_bias,
      na.rm = TRUE
    ) * 100,
    
    .groups = "drop"
  )

rel_bias |>
  print(n = 100)

bias_long <- rel_bias |>
  select(
    -sampled_vs_full_bias
  ) |>
  pivot_longer(
    cols = c(
      tool_vs_full_bias,
      tool_vs_sampled_bias
    ),
    names_to = "comparison",
    values_to = "score"
  ) |>
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "tool_vs_full_bias",
        "tool_vs_sampled_bias"
      ),
      labels = c(
        "Full simulation",
        "Sampled tree"
      )
    ),
    
    sampling_scheme = factor(
      sampling_scheme,
      levels = c(
        "biased",
        "prop"
      ),
      labels = c(
        "Biased",
        "Proportional"
      )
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
  facet_wrap(
    ~ tool,
    nrow = 1,
    scales = "fixed"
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
    y = "Mean relative bias (%)",
    fill = "Sampling scheme"
  ) +
  scale_y_continuous(
    labels = scales::label_percent(
      scale = 1,
      accuracy = 1
    )
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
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
################################################################################

create_routes <- function(data) {
  data |>
    mutate(
      route = paste0(origin, "_", destination)
    ) |>
    relocate(
      route,
      .after = destination
    )
}

# CTMC data
full_sim_data <- read.csv(
  "output/sim_10y_10s/results/all/full_simulation_rates.csv"
) |>
  create_routes()

full_dta_data <- read.csv(
  "output/sim_10y_10s/results/all/dta_absolute_rates.csv"
) |>
  rename_with(
    ~ str_replace(
      .x,
      "^dta",
      "tool"
    ),
    starts_with("dta")
  ) |>
  mutate(
    tool = "CTMC"
  ) |>
  create_routes()

full_tree_data <- read.csv(
  "output/sim_10y_10s/results/all/sampled_transmission_tree_rates.csv"
) |>
  create_routes()

# MASCOT data
#
# Change these filenames if your MASCOT WIS input files have different names.

full_mascot_sim_data <- read.csv(
  "output/sim_10y_5s/results/migration_rates/full_simulation_rates.csv"
) |>
  create_routes()

full_mascot_data <- read.csv(
  "output/sim_10y_5s/results/migration_rates/mascot_forward_rates.csv"
) |>
  rename_with(
    ~ str_replace(
      .x,
      "^mascot",
      "tool"
    ),
    starts_with("mascot")
  ) |>
  mutate(
    tool = "MASCOT"
  ) |>
  create_routes()

full_mascot_tree_data <- read.csv(
  "output/sim_10y_5s/results/migration_rates/sampled_transmission_tree_rates.csv"
) |>
  create_routes()

################################################################################
# Create WIS datasets
################################################################################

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
    "tool_rate_per_year_q10",
    "tool_rate_per_year_q25",
    "tool_rate_per_year_q50",
    "tool_rate_per_year_q75",
    "tool_rate_per_year_q90"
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
      "The tool data is missing: ",
      paste(
        missing_dta_columns,
        collapse = ", "
      )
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
      by = c(
        "simulation",
        "route"
      )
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
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    }
    
    valid_data <- data |>
      filter(
        if_all(
          all_of(
            c(
              observed_column,
              quantile_columns
            )
          ),
          is.finite
        )
      )
    
    duplicate_routes <- valid_data |>
      group_by(
        across(
          all_of(
            c(
              group_columns,
              "route"
            )
          )
        )
      ) |>
      summarise(
        n_rows = n(),
        .groups = "drop"
      ) |>
      filter(
        n_rows > 1
      )
    
    if (nrow(duplicate_routes) > 0) {
      stop(
        "More than one row exists for at least one ",
        "replicate-route combination"
      )
    }
    
    valid_data |>
      group_by(
        across(
          all_of(group_columns)
        )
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
              select(
                all_of(quantile_columns)
              )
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
        ~ mean(
          .x,
          na.rm = TRUE
        )
      )
    ) |>
    select(
      simulation,
      sampling_scheme,
      draw,
      mean_wis
    )
}

################################################################################
# Get WIS for CTMC and MASCOT
################################################################################

wis_data_dta <- create_wis_data(
  full_sim_data = full_sim_data,
  full_dta_data = full_dta_data,
  full_tree_data = full_tree_data
)

wis_data_mascot <- create_wis_data(
  full_sim_data = full_mascot_sim_data,
  full_dta_data = full_mascot_data,
  full_tree_data = full_mascot_tree_data
)

wis_full <- bind_rows(
  calculate_wis_by_replicate(
    wis_inputs = wis_data_dta$full,
    quantile_level = wis_data_dta$quantile_level
  ) |>
    mutate(
      tool = "CTMC",
      truth_definition = "full_simulation"
    ),
  
  calculate_wis_by_replicate(
    wis_inputs = wis_data_mascot$full,
    quantile_level = wis_data_mascot$quantile_level
  ) |>
    mutate(
      tool = "MASCOT",
      truth_definition = "full_simulation"
    )
)

wis_sampled_tree <- bind_rows(
  calculate_wis_by_replicate(
    wis_inputs = wis_data_dta$sampled_tree,
    quantile_level = wis_data_dta$quantile_level
  ) |>
    mutate(
      tool = "CTMC",
      truth_definition = "sampled_tree"
    ),
  
  calculate_wis_by_replicate(
    wis_inputs = wis_data_mascot$sampled_tree,
    quantile_level = wis_data_mascot$quantile_level
  ) |>
    mutate(
      tool = "MASCOT",
      truth_definition = "sampled_tree"
    )
)

wis_by_replicate <- bind_rows(
  wis_full,
  wis_sampled_tree
) |>
  mutate(
    truth_definition = recode(
      truth_definition,
      full_simulation = "Full simulation",
      sampled_tree = "Sampled tree"
    )
  )

dta_wis_plot <- wis_by_replicate |>
  ggplot(
    aes(
      truth_definition,
      mean_wis,
      fill = sampling_scheme
    )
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
  facet_wrap(
    ~ tool,
    nrow = 1,
    scales = "fixed"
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
################################################################################

figures_dir <- "output/figures"
dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# The combined figure deliberately uses fixed y-axis scales within each row so
# the difference between CTMC and MASCOT is visible. The labels A, B and C
# identify tau, relative bias and WIS, respectively.
combined_plot <- (
  tau_plot /
    dta_bias /
    dta_wis_plot
) +
  plot_annotation(
    tag_levels = "A"
  )

combined_plot

ggsave(
  filename = file.path(
    figures_dir,
    "absolute_migration_rates_combined.png"
  ),
  plot = combined_plot,
  width = 14,
  height = 12,
  units = "in",
  dpi = 300
)

################################################################################
# Separate horizontal figures for CTMC and MASCOT
################################################################################

plot_tau_for_tool <- function(tool_name) {
  tau_long |>
    filter(tool == tool_name) |>
    ggplot(
      aes(
        comparison,
        score,
        fill = sampling_scheme
      )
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
    ) +
    coord_cartesian(
      ylim = c(-1, 1)
    )
}

plot_bias_for_tool <- function(tool_name) {
  bias_long |>
    filter(tool == tool_name) |>
    ggplot(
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
    stat_compare_means(
      aes(group = sampling_scheme),
      method = "wilcox.test",
      method.args = list(
        paired = TRUE,
        exact = FALSE
      ),
      label = "p.format"
    ) +
    labs(
      x = NULL,
      y = "Mean relative bias (%)",
      fill = "Sampling scheme"
    ) +
    scale_y_continuous(
      labels = scales::label_percent(
        scale = 1,
        accuracy = 1
      )
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        hjust = 1
      ),
      legend.position = "right"
    )
}

plot_wis_for_tool <- function(tool_name) {
  wis_by_replicate |>
    filter(tool == tool_name) |>
    ggplot(
      aes(
        truth_definition,
        mean_wis,
        fill = sampling_scheme
      )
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
      x = "Truth definition",
      y = "Mean WIS",
      fill = "Sampling scheme"
    )
}

ctmc_separate_plot <- (
  plot_tau_for_tool("CTMC") +
    plot_bias_for_tool("CTMC") +
    plot_wis_for_tool("CTMC")
) +
  plot_layout(
    nrow = 1
  ) +
  plot_annotation(
    tag_levels = "A",
    title = "CTMC"
  )

mascot_separate_plot <- (
  plot_tau_for_tool("MASCOT") +
    plot_bias_for_tool("MASCOT") +
    plot_wis_for_tool("MASCOT")
) +
  plot_layout(
    nrow = 1
  ) +
  plot_annotation(
    tag_levels = "A",
    title = "MASCOT"
  )

ctmc_separate_plot
mascot_separate_plot

ggsave(
  filename = file.path(
    figures_dir,
    "absolute_migration_rates_CTMC.png"
  ),
  plot = ctmc_separate_plot,
  width = 18,
  height = 6,
  units = "in",
  dpi = 300
)

ggsave(
  filename = file.path(
    figures_dir,
    "absolute_migration_rates_MASCOT.png"
  ),
  plot = mascot_separate_plot,
  width = 18,
  height = 6,
  units = "in",
  dpi = 300
)

################################################################################
# Are certain routes performing better than others?
################################################################################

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
    c(
      q10,
      q25,
      q50,
      q75,
      q90
    ),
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

calculate_route_performance <- function(
    tool_data,
    full_sim_data
) {
  full_truth <- full_sim_data |>
    select(
      simulation,
      route,
      full_rate_per_year = rate_per_year
    )
  
  tool_data |>
    left_join(
      full_truth,
      by = c(
        "simulation",
        "route"
      )
    ) |>
    mutate(
      route_intensity = full_rate_per_year,
      
      absolute_error = if_else(
        is.finite(full_rate_per_year) &
          is.finite(tool_rate_per_year_median),
        
        abs(
          tool_rate_per_year_median -
            full_rate_per_year
        ),
        
        NA_real_
      ),
      
      signed_relative_error = if_else(
        is.finite(full_rate_per_year) &
          full_rate_per_year > 0 &
          is.finite(tool_rate_per_year_median),
        
        (
          tool_rate_per_year_median -
            full_rate_per_year
        ) / full_rate_per_year,
        
        NA_real_
      ),
      
      absolute_log_ratio_error = if_else(
        is.finite(full_rate_per_year) &
          full_rate_per_year > 0 &
          is.finite(tool_rate_per_year_median) &
          tool_rate_per_year_median > 0,
        
        abs(
          log(
            tool_rate_per_year_median /
              full_rate_per_year
          )
        ),
        
        NA_real_
      ),
      
      coverage_95 = if_else(
        is.finite(full_rate_per_year) &
          is.finite(tool_rate_per_year_lower_95) &
          is.finite(tool_rate_per_year_upper_95),
        
        as.numeric(
          full_rate_per_year >=
            tool_rate_per_year_lower_95 &
            full_rate_per_year <=
            tool_rate_per_year_upper_95
        ),
        
        NA_real_
      ),
      
      route_wis = purrr::pmap_dbl(
        list(
          full_rate_per_year,
          tool_rate_per_year_q10,
          tool_rate_per_year_q25,
          tool_rate_per_year_q50,
          tool_rate_per_year_q75,
          tool_rate_per_year_q90
        ),
        calculate_single_wis
      )
    )
}

route_performance_dta <- calculate_route_performance(
  tool_data = full_dta_data,
  full_sim_data = full_sim_data
)

route_performance_mascot <- calculate_route_performance(
  tool_data = full_mascot_data,
  full_sim_data = full_mascot_sim_data
)

route_performance <- bind_rows(
  route_performance_dta,
  route_performance_mascot
)

# Create long table for plotting
performance_long <- route_performance |>
  select(
    simulation,
    sampling_scheme,
    draw,
    tool,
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
  facet_grid(
    tool ~ metric,
    scales = "free_y"
  ) +
  labs(
    x = "Full-simulation route intensity per year",
    y = "Performance measure",
    colour = "Sampling scheme"
  ) +
  theme_classic()

# Summarize performance to identify bad routes
route_performance_summary <- route_performance |>
  group_by(
    tool,
    sampling_scheme,
    route
  ) |>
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

route_performance_summary
