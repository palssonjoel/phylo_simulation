
library(tracerer) # don't reinvent the wheel, this has what I need :)
library(dplyr)
library(tidyr)

#trace <- parse_beast_tracelog_file("output/simulation/sim_10y_5s/1/mascot_results/biased_1_mascot_53691/biased_1_mascot.log")


summarize_logs <- function(sim_dir) {
  
  trace_path <- Sys.glob(file.path(sim_dir, "*.log"))
  
  if (length(trace_path) != 1) {
    warning("Expected exactly one log file in: ", sim_dir)
    return(NULL)
  }
  
  trace <- parse_beast_tracelog_file(trace_path)
  
  burnin <- 0.1 * max(trace$Sample)
  
  # ESS
  ess <- trace |>
    mutate(across(-Sample, ~ calc_ess(.x, 7500))) |>
    tail(1) |>
    pivot_longer(
      -Sample,
      names_to = "param",
      values_to = "ess"
    ) |>
    select(-Sample)
  
  # Posterior means
  param_summary <- trace |>
    filter(Sample >= burnin) |>
    pivot_longer(
      -Sample,
      names_to = "param",
      values_to = "value"
    ) |>
    group_by(param) |>
    summarize(
      mean = mean(value),
      .groups = "drop"
    ) |>
    left_join(ess, by = "param")
  
  # Metadata
  total_samples <- nrow(trace)
  
  sim <- paste(
    basename(dirname(dirname(dirname(sim_dir)))),
    basename(dirname(dirname(sim_dir))),
    sep = "_"
  )
  
  folder <- basename(sim_dir)
  parts <- strsplit(folder, "_")[[1]]
  
  scen <- parts[1]
  rep  <- parts[2]
  seed <- parts[4]
  
  trace_summary <- tibble(sim, scen, rep, seed, total_samples) |>
    cross_join(param_summary)
  
  return(trace_summary)
}

run_functions <- function(dirs, out_dir) {
  
  t <- tibble()
  
  for (dir in dirs) {
    mascot_dirs <- list.dirs(
      file.path(dir, "mascot_results"),
      recursive = FALSE
    )
    
    for (m_dir in mascot_dirs) {
      result <- summarize_logs(m_dir)
      t <- bind_rows(t, result)
    }
  }

  t <- t |> mutate(low_ess = case_when(ess < 200 ~ TRUE, .default = FALSE))
  write.csv(t, file.path(out_dir, "mascot_logs.csv"))
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir        <- if(length(args) >= 1) as.character(args[1])  

# sim_dir should be the simulation root:
#sim_dir <- "output/simulation/sim_10y_5s/"

dirs <- list.dirs(sim_dir, recursive = FALSE)
dirs <- dirs[basename(dirs) != "logs"]
out_dir <- file.path(sim_dir, "mascot_summary")

if(!dir.exists(out_dir)) {
  dir.create(out_dir)
}

run_functions(dirs, out_dir) 
