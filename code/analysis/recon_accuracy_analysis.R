
library(dplyr)
library(ggplot2)
library(tidyr)
library(ggpubr)

dta_accuracy <- read.csv("output/sim_10y_10s/results/recon_accuracy/all_node_results.csv") |> 
  mutate(
    #is_correct = case_when(
    #  is.na(p_true_state) ~ NA
    #),
    tool = "CTMC"
  )

mascot_accuracy <- read.csv("output/sim_10y_5s/results/recon_accuracy/all_node_results.csv") |> 
  mutate(
    #is_correct = case_when(
    #  is.na(p_true_state) ~ NA
    #),
    tool = "MASCOT",
    sampling_scheme = coalesce(sampling_scheme, "biased")
  )

all_accuracy <- bind_rows(dta_accuracy, 
                          mascot_accuracy)
#prox_accuracy <- read.csv("output/sim_10y_10s/results/recon_accuracy/all_prox_results.csv")

# Summarize all data
confidence <- all_accuracy |>
  filter(
    is.finite(p_true_state),
    is.finite(relative_score)
  ) |>
  group_by(
    simulation_id,
    tool,
    sampling_scheme,
    sampling_repeat,
    analysis_id
  ) |>
  summarise(
    n_correct_nodes = n(),
    
    median_p_true_state = median(
      p_true_state,
      na.rm = TRUE
    ),
    
    mean_p_true_state = mean(
      p_true_state,
      na.rm = TRUE
    ),
    
    median_relative_score = median(
      relative_score,
      na.rm = TRUE
    ),
    
    mean_relative_score = mean(
      relative_score,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) 

# Summarize successful reconstructions only
confidence_correct <- all_accuracy |>
  filter(
    is_correct == 0,
    is.finite(p_true_state),
    is.finite(relative_score)
  ) |>
  group_by(
    simulation_id,
    tool,
    sampling_scheme,
    sampling_repeat,
    analysis_id
  ) |>
  summarise(
    n_correct_nodes = n(),
    
    median_p_true_state = median(
      p_true_state,
      na.rm = TRUE
    ),
    
    mean_p_true_state = mean(
      p_true_state,
      na.rm = TRUE
    ),
    
    median_relative_score = median(
      relative_score,
      na.rm = TRUE
    ),
    
    mean_relative_score = mean(
      relative_score,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

make_long <- function(data) {
  data |> 
    pivot_longer(
      cols = c("median_p_true_state",
                    "median_relative_score",
                    "mean_p_true_state",
                    "mean_relative_score"),
      names_to = "variable",
      values_to = "score"
    )
}

confidence_long <- make_long(confidence)
confidence_corr_long <- make_long(confidence_correct)

confidence_long |> 
  filter(when_any(variable == "mean_p_true_state", 
                  variable == "mean_relative_score"),
         !is.na(sampling_scheme)) |> 
  ggplot(
    aes(
      sampling_scheme, score, fill = tool
    )
  ) +
  geom_violin() +
  geom_boxplot(
    alpha = 0.7
  ) +
  geom_jitter(
    size = 2,
    alpha = 0.8) +
  theme_classic() +
  ylim(0, 1) +
  stat_compare_means() +
  labs(
    title = "CTMC state reconstruction accuracy"
  ) +
  facet_wrap("variable")
  

confidence_corr_long |> 
  filter(when_any(variable == "mean_p_true_state", 
                  variable == "mean_relative_score")) |> 
  ggplot(
    aes(
      variable, score, fill = sampling_scheme
    )
  ) +
  geom_violin() +
  geom_boxplot(
    alpha = 0.7
  ) +
  geom_jitter(
    size = 2,
    alpha = 0.8) +
  theme_classic() +
  ylim(0, 1) +
  stat_compare_means() +
  labs(
    title = "CTMC correc state posterior probability"
  ) +
  facet_wrap("tool")

################################################################################
# Conditional probability heatmap
################################################################################

conditional_confusion <- dta_accuracy |>
  filter(
    !is.na(true_state),
    !is.na(inferred_state)
  ) |>
  count(
    sampling_scheme,
    true_state,
    inferred_state,
    name = "n"
  ) |>
  complete(
    sampling_scheme,
    true_state = states,
    inferred_state = states,
    fill = list(n = 0)
  ) |>
  group_by(
    sampling_scheme,
    true_state
  ) |>
  mutate(
    n_true_state = sum(n),
    conditional_probability = n / n_true_state
  ) |>
  ungroup()

library(ggplot2)

ggplot(
  conditional_confusion,
  aes(
    x = inferred_state,
    y = true_state,
    fill = conditional_probability
  )
) +
  geom_tile(
    colour = "white"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        conditional_probability
      )
    ),
    size = 3
  ) +
  facet_wrap(
    ~ sampling_scheme
  ) +
  scale_fill_viridis_c(
    name = "P(inferred | true)",
    limits = c(0, 1)
  ) +
  labs(
    x = "Inferred state",
    y = "True state"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )
