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
t_combined <-  read.csv("../../sim_analysis/mascot_logs/sim_10y_5s/mascot_logs_combined.csv")
t_combined <- read.csv("C:/Users/B508680/Documents/sim_analysis/dta_mcmc/dta_summary/dta_logs_combined.csv") |> 
  filter(scen == "biased")

# Define out_dir here
out_dir <- ""

replicate_summary_combined <- t_combined |>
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

replicate_summary_combined |> count(low_ess)

write.csv(replicate_summary_combined,
          file.path(out_dir, "DTA_ESS_summary.csv"))
# How many runs has at least one low ESS flag? 
# -> It decreases from 65% to 55% in the combined logs, only a modest improvement.
run_summary <- t_combined |>
  filter(burnin == 10) |>
  group_by(sim, rep, scen) |>
  summarize(
    any_low = any(low_ess, na.rm = TRUE),
    n_low = sum(low_ess, na.rm = TRUE),
    min_ess = min(ess, na.rm = TRUE),
    .groups = "drop"
  )

run_summary |> count(any_low)
