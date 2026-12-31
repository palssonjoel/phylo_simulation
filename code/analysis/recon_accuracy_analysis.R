
library(dplyr)
library(ggplot2)
library(tidyr)
library(ggpubr)
library(scales)

# For statistical testing
library(lme4)
library(lmerTest)
library(emmeans)

# Confusion matrix
#library(cvms)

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
    is_correct == 1,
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

################################################################################
# Statistical tests: ANOVA
################################################################################

# Prep data
scores <- confidence |>
  transmute(
    simulation_id,
    tool,
    sampling_scheme,
    sampling_repeat,
    analysis_id,
    absolute_accuracy = mean_p_true_state,
    relative_accuracy = mean_relative_score,
    
    # Separate simulation IDs between CTMC and MASCOT
    setup_simulation = interaction(
      tool,
      simulation_id,
      drop = TRUE
    ),
    
    # Paired biased/proportional analyses within each tool and simulation
    analysis_block = interaction(
      tool,
      simulation_id,
      sampling_repeat,
      drop = TRUE
    )
  ) |>
  mutate(
    tool = factor(tool, levels = c("CTMC", "MASCOT")),
    sampling_scheme = factor(
      sampling_scheme,
      levels = c("biased", "prop")
    )
  )

# Absolute scores
fit_absolute_all <- lmer(
  absolute_accuracy ~
    tool * sampling_scheme +
    (1 | setup_simulation),
  #(1 | analysis_block), analysis block variance = 0, not contributing to model
  data = scores,
  REML = FALSE
)

abs_anova_all <- anova(fit_absolute_all, type = 3)
abs_anova_all

summary(abs_anova_all)

emmeans(
  fit_absolute_all,
  pairwise ~ tool * sampling_scheme,
  adjust = "holm"
)

# Relative accuracy
fit_relative_all <- lmer(
  relative_accuracy ~
    tool * sampling_scheme +
    (1 | setup_simulation),
  #(1 | analysis_block),
  data = scores,
  REML = FALSE
)

rel_anova_all <- anova(fit_relative_all, type = 3)
rel_anova_all

summary(rel_anova_all)

emmeans(
  fit_relative_all,
  pairwise ~ tool * sampling_scheme,
  adjust = "holm"
)

################################################################################
# Same procedure as above, but only the correctly assigned nodes

# Prep data
scores <- confidence_correct |>
  transmute(
    simulation_id,
    tool,
    sampling_scheme,
    sampling_repeat,
    analysis_id,
    absolute_accuracy = mean_p_true_state,
    relative_accuracy = mean_relative_score,
    
    # Separate simulation IDs between CTMC and MASCOT
    setup_simulation = interaction(
      tool,
      simulation_id,
      drop = TRUE
    ),
    
    # Paired biased/proportional analyses within each tool and simulation
    analysis_block = interaction(
      tool,
      simulation_id,
      sampling_repeat,
      drop = TRUE
    )
  ) |>
  mutate(
    tool = factor(tool, levels = c("CTMC", "MASCOT")),
    sampling_scheme = factor(
      sampling_scheme,
      levels = c("biased", "prop")
    )
  )

# Absolute scores
fit_absolute_correct <- lmer(
  absolute_accuracy ~
    tool * sampling_scheme +
    (1 | setup_simulation),
  #(1 | analysis_block),
  data = scores,
  REML = FALSE
)

abs_anova_correct <- anova(fit_absolute_correct, type = 3)
abs_anova_correct

summary(abs_anova_correct)

emmeans(
  fit_absolute_correct,
  pairwise ~ tool * sampling_scheme,
  adjust = "holm"
)

# Relative accuracy
fit_relative_correct <- lmer(
  relative_accuracy ~
    tool * sampling_scheme +
    (1 | setup_simulation),
  #(1 | analysis_block),
  data = scores,
  REML = FALSE
)

rel_anova_correct <- anova(fit_relative_correct, type = 3)
rel_anova_correct

summary(rel_anova_correct)

# Estimated marginal means
emmeans(
  fit_relative_correct,
  pairwise ~ tool * sampling_scheme,
  adjust = "holm"
)

################################################################################
# Save ANOVA results

export_anova_results <- function(
    fit,
    label,
    output_dir = "output/accuracy_anova"
) {
  # ---------------------------------------------------------------
  # ANOVA table
  # ---------------------------------------------------------------
  
  anova_table <- as.data.frame(
    anova(
      fit,
      type = 3
    )
  )
  
  anova_table$effect <- rownames(anova_table)
  rownames(anova_table) <- NULL
  
  anova_table <- anova_table |>
    select(
      effect,
      everything()
    )
  
  write.csv(
    anova_table,
    file = file.path(
      output_dir,
      paste0(label, "_anova.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Estimated marginal means
  # ---------------------------------------------------------------
  
  emm <- emmeans(
    fit,
    ~ tool * sampling_scheme
  )
  
  emm_table <- as.data.frame(emm)
  
  write.csv(
    emm_table,
    file = file.path(
      output_dir,
      paste0(label, "_emmeans.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Pairwise contrasts with Holm correction
  # ---------------------------------------------------------------
  
  contrast_table <- as.data.frame(
    contrast(
      emm,
      method = "pairwise",
      adjust = "holm"
    )
  )
  
  write.csv(
    contrast_table,
    file = file.path(
      output_dir,
      paste0(label, "_contrasts_holm.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Model information
  # ---------------------------------------------------------------
  
  model_info <- data.frame(
    model = label,
    n_observations = nobs(fit),
    singular_fit = isSingular(fit),
    residual_sd = sigma(fit)
  )
  
  write.csv(
    model_info,
    file = file.path(
      output_dir,
      paste0(label, "_model_info.csv")
    ),
    row.names = FALSE
  )
}

export_anova_results <- function(
    fit,
    label,
    output_dir = "output/accuracy_anova"
) {
  # ---------------------------------------------------------------
  # ANOVA table
  # ---------------------------------------------------------------
  
  anova_table <- as.data.frame(
    anova(
      fit,
      type = 3
    )
  )
  
  anova_table$effect <- rownames(anova_table)
  rownames(anova_table) <- NULL
  
  anova_table <- anova_table |>
    select(
      effect,
      everything()
    )
  
  write.csv(
    anova_table,
    file = file.path(
      output_dir,
      paste0(label, "_anova.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Estimated marginal means
  # ---------------------------------------------------------------
  
  emm <- emmeans(
    fit,
    ~ tool * sampling_scheme
  )
  
  emm_table <- as.data.frame(emm)
  
  write.csv(
    emm_table,
    file = file.path(
      output_dir,
      paste0(label, "_emmeans.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Pairwise contrasts with Holm correction
  # ---------------------------------------------------------------
  
  contrast_table <- as.data.frame(
    contrast(
      emm,
      method = "pairwise",
      adjust = "holm"
    )
  )
  
  write.csv(
    contrast_table,
    file = file.path(
      output_dir,
      paste0(label, "_contrasts_holm.csv")
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------
  # Model information
  # ---------------------------------------------------------------
  
  model_info <- data.frame(
    model = label,
    n_observations = nobs(fit),
    singular_fit = isSingular(fit),
    residual_sd = sigma(fit)
  )
  
  write.csv(
    model_info,
    file = file.path(
      output_dir,
      paste0(label, "_model_info.csv")
    ),
    row.names = FALSE
  )
}

out_dir <- "output/accuracy_anova"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

export_anova_results(
  fit_absolute_all,
  "unconditional_absolute"
)

export_anova_results(
  fit_relative_all,
  "unconditional_relative"
)

export_anova_results(
  fit_absolute_correct,
  "conditional_absolute"
)

export_anova_results(
  fit_relative_correct,
  "conditional_relative"
)

################################################################################
# Plot
################################################################################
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

confidence_long <- confidence_long |>
  mutate(tool = factor(tool, levels = c("CTMC", "MASCOT")))

confidence_corr_long <- confidence_corr_long |>
  mutate(tool = factor(tool, levels = c("CTMC", "MASCOT")))

fig_colors <- c(
  "CTMC"   = "#355C7D",  # Muted navy blue
  "MASCOT" = "#A34A3F"   # Muted brick red
)

p_all_abs <- confidence_long |> 
  filter(when_any(variable == "mean_p_true_state")) |> 
  ggplot(
    aes(
      x = sampling_scheme,
      y = score,
      fill = tool,
      colour = tool
    )
  ) +
  geom_violin(
    position = position_dodge(width = 0.8),
    alpha = 0.25,
    linewidth = 0.7,
    trim = TRUE
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.15,
    linewidth = 0.65,
    outlier.shape = NA, 
    alpha=0.5
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.7,
    stroke = 0
  ) +
  #stat_compare_means(
  #  label="p.format"
  #) +
  scale_fill_manual(values = fig_colors) +
  scale_colour_manual(values = fig_colors) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_x_discrete(
    labels = c("Biased", "Proportional")
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "A",
    x = NULL,
    y = "Accuracy",
    fill = "Method",
    colour = "Method"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "none",
    legend.title = element_text(face = "bold"),
    panel.spacing = unit(1.5, "lines")
  )

p_all_rel <- confidence_long |> 
  filter(when_any(variable == "mean_relative_score")) |> 
  ggplot(
    aes(
      x = sampling_scheme,
      y = score,
      fill = tool,
      colour = tool
    )
  ) +
  geom_violin(
    position = position_dodge(width = 0.8),
    alpha = 0.25,
    linewidth = 0.7,
    trim = TRUE
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.15,
    linewidth = 0.65,
    outlier.shape = NA, 
    alpha=0.5
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.7,
    stroke = 0
  ) +
  #stat_compare_means(
  #  label="p.format"
  #) +
  scale_fill_manual(values = fig_colors) +
  scale_colour_manual(values = fig_colors) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_x_discrete(
    labels = c("Biased", "Proportional")
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "B",
    x = NULL,
    y = NULL,
    fill = "Method",
    colour = "Method"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.spacing = unit(1.5, "lines")
  )

combined <- p_all_abs + p_all_rel
combined

ggsave(
  "output/figures/reconstruction_accuracy.pdf",
  combined,
  width = 30,
  height = 10,
  units = "cm"
)

################################################################################
# Create confusion matrix
################################################################################

out_dir <- "output/confusion_matrices"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ctmc_states <- c(
  "Belgium",
  "Denmark",
  "France",
  "Germany",
  "Hungary",
  "Italy",
  "Netherlands",
  "Poland",
  "Romania",
  "Spain"
)

mascot_states <- c(
  "Denmark",
  "France",
  "Germany",
  "Netherlands",
  "Spain"
)

make_native_confusion <- function(
    data,
    states
) {
  data |>
    filter(
      !is.na(true_state),
      !is.na(inferred_state),
      true_state %in% states,
      inferred_state %in% states
    ) |>
    count(
      tool,
      sampling_scheme,
      true_state,
      inferred_state,
      name = "n"
    ) |>
    complete(
      tool,
      sampling_scheme,
      true_state = states,
      inferred_state = states,
      fill = list(n = 0)
    ) |>
    group_by(
      tool,
      sampling_scheme,
      true_state
    ) |>
    mutate(
      row_total = sum(n),
      probability = if_else(
        row_total > 0,
        n / row_total,
        NA_real_
      )
    ) |>
    ungroup() |>
    mutate(
      true_state = factor(
        true_state,
        levels = states
      ),
      inferred_state = factor(
        inferred_state,
        levels = states
      )
    )
}

plot_confusion <- function(
    data,
    inferred_column,
    title
) {
  data <- data |>
    mutate(
      text_colour = if_else(
        probability >= 0.55,
        "white",
        "black"
      )
    )
  
  ggplot(
    data,
    aes(
      x = .data[[inferred_column]],
      y = true_state,
      fill = probability
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.4
    ) +
    geom_text(
      aes(
        label = if_else(
          is.na(probability),
          "",
          scales::percent(
            probability,
            accuracy = 0.1
          )
        ),
        colour = text_colour
      ),
      size = 3
    ) +
    scale_fill_gradientn(
      colours = c(
        "#F7FBFF",
        "#DEEBF7",
        "#9ECAE1",
        "#6BAED6",
        "#3182BD",
        "#08519C"
      ),
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      labels = scales::percent_format(
        accuracy = 1
      ),
      na.value = "#D9D9D9",
      name = NULL
    ) +
    scale_colour_manual(
      values = c(
        black = "black",
        white = "white"
      ),
      guide = "none"
    ) +
    facet_grid(
      tool ~ sampling_scheme,
      labeller = labeller(
        sampling_scheme = c(
          biased = "Biased",
          prop = "Proportional"
        )
      )
    ) +
    scale_y_discrete(
      limits = rev
    ) +
    labs(
      title = title,
      x = "Predicted state",
      y = "True state"
    ) +
    coord_fixed() +
    theme_classic(
      base_size = 12
    ) +
    theme(
      legend.position = "bottom",
      legend.key.width= unit(1, 'cm'),
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      axis.title = element_text(
        face = "bold"
      ),
      axis.text = element_text(
        colour = "black"
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 11
      ),
      legend.title = element_text(
        face = "bold"
      ),
      panel.spacing = unit(
        1.5,
        "lines"
      )
    )
}

# Create separate matrices for each tool
native_ctmc <- make_native_confusion(
  all_accuracy |>
    filter(tool == "CTMC"),
  ctmc_states
)

native_mascot <- make_native_confusion(
  all_accuracy |>
    filter(tool == "MASCOT"),
  mascot_states
)

native_confusion <- bind_rows(
  native_ctmc,
  native_mascot
)

# Plot
p_native_ctmc <- plot_confusion(
  native_ctmc,
  "inferred_state",
  "A"
)
p_native_ctmc

p_native_mascot <- plot_confusion(
  native_mascot,
  "inferred_state",
  "B"
)
p_native_mascot

matrices_combined <- p_native_ctmc / p_native_mascot +
  plot_layout(heights = c(1.3, 1))

#matrices_combined <- p_native_ctmc / p_native_mascot
matrices_combined

ggsave(
  filename = "output/figures/native_confusion_matrices.pdf",
  plot = matrices_combined,
  device = cairo_pdf,
  width = 180,
  height = 190,
  units = "mm",
  bg = "white",
  limitsize = FALSE
)

