
library(tidyverse)

# This data structures is not the most intuitive. There are 10 simulations (sim), and two 
# "scenarios" (scen) which are either biased or proportional ("prop"). In the uncombined logs
# each simulation and scenario has two values for each parameters and two seeds. These are the 
# two seeds used for the separate MASCOT runs. Additionally, each scenario has two replicated (rep),
# which means that the sampling was drawn twice independently. 
#t <- read.csv("output/simulation/sim_10y_5s/mascot_summary/mascot_logs.csv")

# In the combined logs, the two different seeds from above have been combined using logCombiner (with the beast package)
# This means that the seed column is now NA. The "raw" logs have been collapsed such that where
# previously each scenario and replicate in each simulation had two different values for each parameter, they 
# now only have one. 
t_combined <-  read.csv("../../sim_analysis/mascot_logs/sim_10y_10s/mascot_logs_combined.csv")
t_combined <- read.csv("output/simulation/sim_10y_10s/DTA_logs_combined.csv")

#t <- t |> filter(burnin == 10)
#t_15 <- t |> filter(burnin == 15)
#t_20 <- t_combined |> filter(burnin == 20)
#t_25 <- t |> filter(burnin == 25)
#t_30 <- t |> filter(burnin == 30)

replicate_summary <- t |>
  group_by(sim, scen, param) |>
  summarize(
    n_replicates = n_distinct(rep),
    
    min_ess = min(ess, na.rm = TRUE),
    mean_ess = mean(ess, na.rm = TRUE),
    
    min_states = min(states, na.rm = TRUE),
    
    mean_posterior = mean(mean, na.rm = TRUE),
    sd_posterior = sd(mean, na.rm = TRUE),
    
    relative_difference = if_else(
      abs(mean_posterior) > 0,
      abs(diff(range(mean, na.rm = TRUE))) / abs(mean_posterior),
      NA_real_
    ),
    low_ess = any(ess < 200, na.rm = TRUE),
    .groups = "drop"
  )

replicate_summary_combined <- t_combined |>
  filter(!param %in% c(
    "default.branchRates",
    "location.branchRates"
  )) |> 
  
  group_by(sim, scen, param) |>
  summarize(
    n_replicates = n_distinct(rep),
    
    min_ess = if (all(is.na(ess))) NA_real_ else min(ess, na.rm = TRUE),
    mean_ess = if (all(is.na(ess))) NA_real_ else mean(ess, na.rm = TRUE),
    
    min_states = min(states, na.rm = TRUE),
    
    mean_posterior = mean(mean, na.rm = TRUE),
    sd_posterior = sd(mean, na.rm = TRUE),
    
    relative_difference = if_else(
      abs(mean_posterior) > 0,
      abs(diff(range(mean, na.rm = TRUE))) / abs(mean_posterior),
      NA_real_
    ),
    
    low_ess = any(ess < 200, na.rm = TRUE),
    .groups = "drop"
  )

replicate_summary_combined |> count(low_ess)
replicate_summary |> count(low_ess)

# Which replicates fail, raw vs combined
t_combined |> filter(burnin == 10, low_ess) |> count(param, sort = TRUE)
t |> filter(burnin == 10, low_ess) |> count(param, sort = TRUE)

# Calculate ratio between separate ESS sums and the combined ESS.
# These should be similar, and thus the ratio close to 1.
raw_sum <- t |>
  filter(burnin == 10) |>
  group_by(sim, scen, rep, param) |>
  summarize(ess_sum = sum(ess), .groups = "drop")

t_combined |>
  select(sim, scen, rep, param, ess_comb = ess) |>
  left_join(raw_sum, by = c("sim", "scen", "rep", "param")) |>
  mutate(ratio = ess_comb / ess_sum) |>
  summarize(median_ratio = median(ratio, na.rm = TRUE))

# How many runs has at least one low ESS flag? 
# -> It decreases from 65% to 55% in the combined logs, only a modest improvement.
run_summary <- t_combined |>
  group_by(sim, rep, scen, seed) |>
  summarize(
    any_low = any(low_ess, na.rm = TRUE),
    n_low = sum(low_ess, na.rm = TRUE),
    min_ess = if (all(is.na(ess))) NA_real_ else min(ess, na.rm = TRUE),
    n_ess_missing = sum(is.na(ess)),
    .groups = "drop"
  )

run_summary |> count(any_low)

run_summary <- t |>
  filter(burnin == 10) |>
  group_by(sim, rep, scen, seed) |>
  summarize(any_low = any(low_ess),
            n_low = sum(low_ess),
            min_ess = min(ess),
            .groups = "drop")
run_summary |> count(any_low)

# How do the median ESS compare between the combined logs, the raw individual logs, and the raw individual logs summed?
# Visual representation only for the most relevant parameters

raw_single <- t |> filter(burnin == 10) |>
  transmute(sim, scen, rep, param, ess, source = "raw (single seed)")

raw_summed <- t |> filter(burnin == 10) |>
  group_by(sim, scen, rep, param) |>
  summarize(ess = sum(ess), .groups = "drop") |>
  mutate(source = "raw (summed seeds)")

stitched <- t_combined |> filter(burnin == 10) |>
  transmute(sim, scen, rep, param, ess, source = "combined (stitched)")

bind_rows(raw_single, raw_summed, stitched) |>
  filter(str_detect(param, "^(migrationEvents|b_migration|NeConstant)")) |>
  mutate(param_type = case_when(
    str_starts(param, "migrationEvents") ~ "migrationEvents",
    str_starts(param, "b_migration")     ~ "migrationConstant",
    str_starts(param, "NeConstant")      ~ "Ne")) |>
  ggplot(aes(ess, param, fill = source)) +
  geom_boxplot(outlier.size = 0.6) +
  scale_x_log10() +
  geom_vline(xintercept = 200, linetype = "dashed") +
  facet_wrap("param_type", scales = "free_y")

# It seems that pretty consistently, the parameters which in some way relate to France are having
# lower ESS, especially in the biased data

# In the combined logs, which ones still have a low ESS for mascot, and what are the MASCOT ESS for
# the replicates which were combined? The runs with a low ESS MASCOT combined will be resumed.

bad <- t_combined |>
  filter(burnin == 10, param == "Mascot", ess < 200) |>
  select(sim, scen, rep, ess_comb = ess)

t |>
  filter(burnin == 10, param == "Mascot") |>
  semi_join(bad, by = c("sim", "scen", "rep")) |>
  select(sim, scen, rep, seed, ess_seed = ess, mean) |>
  left_join(bad, by = c("sim", "scen", "rep")) |>
  arrange(ess_comb, seed)
