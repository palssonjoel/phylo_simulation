
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

calculate_bias <- function(seq_data, pop_stats) {
  # Prepare dataset with population and sequence props, and bias
  # calculation
  
  # Total population and deme proportion of total
  pig_total <- sum(pop_stats$exporter_herd_size)
  pop_stats$pop_proportion <- pop_stats$exporter_herd_size / pig_total
  
  # Deduplicate seq_data
  seq_data <- seq_data[!duplicated(seq_data$name), ]
  
  # Prep dataframe
  country_data <- seq_data |> 
    count(country, name = "seq_n") |> 
    left_join(pop_stats, by = join_by(country == exporter)) 
  
  
  # Filter for select countries
  top_10_countries <- c("Hungary", 
                        "Romania",
                        "Belgium",
                        "Italy", 
                        "Poland",
                        "Netherlands",
                        "Denmark",
                        "France",
                        "Germany",
                        "Spain")
  
  unreresented_countries <- setdiff(top_10_countries, top_10_countries)
  
  # Calculate props
  country_data <- country_data |> 
    filter(country %in% top_10_countries) 
  
  # Add unrepresented countries with 0 sequences
  unrepresented_countries <- setdiff(
    top_10_countries,
    country_data$country
  )
  
  missing_data <- tibble(
    country = unrepresented_countries,
    seq_n = 0
  ) |>
    left_join(
      pop_stats |>
        rename(country = exporter),
      by = "country"
    ) |>
    select(country, seq_n, exporter_herd_size)
  
  country_data <- bind_rows(country_data, missing_data)
  
  pseudocount <- 0.001
  
  country_data <- country_data |>
    mutate(
      seq_n = seq_n + pseudocount)
  
  # Calculate props and bias
  country_data <- country_data |> 
    mutate(seq_proportion = seq_n / sum(seq_n),
           pop_proportion = exporter_herd_size / sum(exporter_herd_size))
  
  
  
  country_data["bias"]     <- country_data$seq_proportion / country_data$pop_proportion
  country_data["log_bias"] <- log(country_data$bias)
  
  return(country_data)
}

visualize_bias <- function(country_data) {
  # Generate bargraph of props nad log(bias)
  
  country_data <- country_data |>  
    mutate(pop_proportion = pop_proportion * 100,
           seq_proportion = seq_proportion * 100)
  
  country_plot <- country_data |> 
    pivot_longer(cols = ends_with("proportion"),
                 names_to = "type",
                 values_to = "value") |> 
    ggplot(aes(country, value, fill = type)) +
    geom_col(position="dodge") +
    scale_fill_manual(
      values = c(
        "pop_proportion" = "grey75",
        "seq_proportion" = "grey25"
      ),
      labels = c("Population", "Sequences"),
      name = "Category"
    ) +
    geom_text(
      aes(y = pmax(value, 0) + 1,
        label = sprintf("%.2f", value)),
      size = 3, 
      vjust = 0,
      position = position_dodge(width = .9)
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          legend.position = "top") +
    labs(
      title = "A",
      x = NULL,
      fill = "Category",
      y = "% of category"
    ) +
    scale_y_continuous(
      limits = c(0, 40), # Make bars touch x axis
      expand = expansion(mult = c(0, 0.05))
    )
  
  log_plot <- country_data |> 
    ggplot(aes(country, log_bias)) +
    geom_col(fill = "grey25") +
    geom_text(
      aes(
        y = pmax(log_bias, 0) + 0.2,
        label = sprintf("%.2f", log_bias)
      ),
      vjust = 0
    ) +
    geom_hline(yintercept = 0) +
    theme_classic() +
    labs(
      title = "B",
      x = "Country",
      y = "Degree of sampling bias (log scale)",
      caption = "Bias calculated as the logarithm of sequence proportion divided by population proportion for each country.\nestimate_sampling_bias.R"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    coord_cartesian(ylim = c(-3, 3))
  
  combined <- plot_grid(country_plot, log_plot, ncol = 1)
  return(combined)
}

# Load data
seq_data  <- read.csv("config/NCBI_HA_y2000-present_resultset.csv")
pop_stats <- read.csv("output/trade_movement_rates_eu.csv") |> 
  select(exporter, exporter_herd_size) |> 
  distinct()

# Run
props <- calculate_bias(seq_data, pop_stats)
combined_plot <- visualize_bias(props)
combined_plot

# Save
write.csv(props, "output/bias_props.csv")
save_plot("output/figures/bias.pdf", 
          combined_plot,
          base_height = 10,
          base_width = 7)
