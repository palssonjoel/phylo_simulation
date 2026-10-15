
library(dplyr)
library(ggplot2)
library(patchwork)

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
  
  # Calculate proportions
  country_data <- country_data |> 
    filter(country %in% top_10_countries) |> 
    mutate(seq_proportion = seq_n / sum(seq_n),
           pop_proportion = exporter_herd_size / sum(exporter_herd_size))
  
  
  country_data["bias"]     <- country_data$seq_proportion / country_data$pop_proportion
  country_data["log_bias"] <- log(country_data$bias)
  
  return(country_data)
}

visualize_bias <- function(country_data) {
  # Generate bargraph of props nad log(bias)
  
  country_plot <- country_data |>  
    mutate(pop_proportion = pop_proportion * 100,
           seq_proportion = seq_proportion * 100) |> 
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
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          legend.position = "top",) +
    labs(
      title = "A",
      x = NULL,
      fill = "Category",
      y = "% of category"
    ) +
    scale_y_continuous(
      limits = c(0, NA), # Make bars touch x axis
      expand = expansion(mult = c(0, 0.05))
    )
  
  log_plot <- country_data |> 
    ggplot(aes(country, log_bias)) +
    geom_col(fill = "grey25") +
    theme_classic() +
    geom_hline(yintercept = 0) +
    labs(
      title = "B",
      x = "Country", 
      y = "Degree of sampling bias",
      caption = "Bias calculated as the logarithm of sequence proportion divided by population proportion for each country.\n
    estimate_sampling_bias.R"
    ) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
  
  return(country_plot / log_plot)
}

apply_bias <- function(sequences, bias_type) {
  
  
  
}

seq_data  <- read.csv("config/NCBI_HA_y2000-present_resultset.csv")
pop_stats <- read.csv("output/trade_movement_rates_eu.csv") |> 
  select(exporter, exporter_herd_size) |> 
  distinct()

country_data <- calculate_bias(seq_data, pop_stats)
visualize_bias(country_data)

