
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
  
  top_5_countries <- c("Netherlands",
                        "Denmark",
                        "France",
                        "Germany",
                        "Spain")
  # Top 10 countries:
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
  
  country_data_10 <- bind_rows(country_data, missing_data)
  
  pseudocount <- 0.001
  
  country_data_10 <- country_data_10 |>
    mutate(
      seq_n = seq_n + pseudocount)
  
  # Calculate props and bias
  country_data_10 <- country_data_10 |> 
    mutate(seq_proportion = seq_n / sum(seq_n),
           pop_proportion = exporter_herd_size / sum(exporter_herd_size))
  
  
  
  country_data_10["bias"]     <- country_data_10$seq_proportion / country_data_10$pop_proportion
  country_data_10["log_bias"] <- log(country_data_10$bias)
  country_data_10["sim_type"] <- "10_state"
  
  ##############################################################################
  
  # Top 15 countries:
  unreresented_countries <- setdiff(top_5_countries, top_5_countries)
  
  # Calculate props
  country_data <- country_data |> 
    filter(country %in% top_5_countries) 
  
  # Add unrepresented countries with 0 sequences
  unrepresented_countries <- setdiff(
    top_5_countries,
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
  
  country_data_5 <- bind_rows(country_data, missing_data)
  
  #pseudocount <- 0.001
  
  #country_data_5 <- country_data_5 |>
  #  mutate(
  #    seq_n = seq_n + pseudocount)
  
  # Calculate props and bias
  country_data_5 <- country_data_5 |> 
    mutate(seq_proportion = seq_n / sum(seq_n),
           pop_proportion = exporter_herd_size / sum(exporter_herd_size))
  
  
  
  country_data_5["bias"]     <- country_data_5$seq_proportion / country_data_5$pop_proportion
  country_data_5["log_bias"] <- log(country_data_5$bias)
  country_data_5["sim_type"] <- "5_state"
  
  country_data <- bind_rows(country_data_5, country_data_10)
  
  return(country_data)
}

plot_country <- function(country_data, title) {
  
  country_data <- country_data |>
    mutate(
      pop_proportion = pop_proportion * 100,
      seq_proportion = tidyr::replace_na(seq_proportion, 0) * 100
    )
  
  country_data |>
    pivot_longer(
      cols = ends_with("proportion"),
      names_to = "type",
      values_to = "value"
    ) |>
    ggplot(aes(country, value, fill = type)) +
    geom_col(position = position_dodge(width = 0.9)) +
    scale_fill_manual(
      values = c(
        "pop_proportion" = "grey75",
        "seq_proportion" = "grey25"
      ),
      labels = c("Population", "Sequences"),
      name = "Category"
    ) +
    geom_text(
      aes(
        y = value + 1,
        label = sprintf("%.1f", value)
      ),
      size = 3,
      position = position_dodge(width = 0.9),
      vjust = 0.2
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        vjust = 1,
        hjust = 1
      ),
      plot.title = element_text(face = "bold", size = 18),
      legend.position = "top",
      axis.title.y = element_blank()
    ) +
    labs(
      title = title,
      x = NULL,
      y = "% of category"
    ) +
    scale_y_continuous(
      limits = c(0, 50),
      expand = expansion(mult = c(0, 0.05))
    )
}

plot_log_bias <- function(country_data, title) {
  
  ggplot(country_data, aes(country, log_bias)) +
    geom_col(fill = "grey25") +
    geom_text(
      aes(
        y = ifelse(log_bias >= 0, log_bias + 0.2, log_bias - 0.2),
        label = sprintf("%.1f", log_bias)
      ),
      vjust = ifelse(country_data$log_bias >= 0, 0, 1)
    ) +
    geom_hline(yintercept = 0) +
    theme_classic() +
    labs(
      title = title,
      x = "Country",
      y = "Level of bias (log scale)"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        vjust = 1,
        hjust = 1
      ),
      plot.title = element_text(face = "bold", size = 18),
      axis.title.y = element_blank()
    ) +
    coord_cartesian(ylim = c(-3, 3))
}

# Load data
seq_data  <- read.csv("config/NCBI_HA_y2000-present_resultset.csv")
pop_stats <- read.csv("output/trade_movement_rates_eu.csv") |> 
  select(exporter, exporter_herd_size) |> 
  distinct()

# Run
props <- calculate_bias(seq_data, pop_stats)

# Split datasets
data_10 <- props |> filter(sim_type == "10_state")
data_5  <- props |> filter(sim_type == "5_state")

# Country plots
A <- plot_country(data_10, "A")
B <- plot_country(data_5, "B")

# Log bias plots
C <- plot_log_bias(data_10, "C")
D <- plot_log_bias(data_5, "D")

# Create column headers
header_10 <- ggdraw() +
  draw_label("10 demes", fontface = "bold", size = 18)

header_5 <- ggdraw() +
  draw_label("5 demes", fontface = "bold", size = 18)

# Top row: headers + country plots
top_row <- plot_grid(
  header_10, header_5,
  A, B,
  ncol = 2,
  rel_heights = c(0.12, 1)
)

# Bottom row: log bias plots
bottom_row <- plot_grid(
  C, D,
  ncol = 2,
  align = "h"
)

# Combine
combined_plot <- plot_grid(
  top_row,
  bottom_row,
  ncol = 1,
  rel_heights = c(1, 1)
)

combined_plot

# Save
write.csv(props, "output/bias_props.csv")
save_plot("output/figures/bias.pdf", 
          combined_plot,
          base_height = 8,
          base_width = 10)
