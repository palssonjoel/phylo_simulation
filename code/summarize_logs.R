
library(tracerer) # don't reinvent the wheel, this has what I need :)
library(dplyr)
library(tidyr)

#trace <- parse_beast_tracelog_file("output/simulation/sim_10y_5s/1/mascot_results/biased_1_mascot_53691/biased_1_mascot.log")


summarize_logs <- function(sim_dir) {
  
  trace_path <- Sys.glob(file.path(sim_dir, "*.log"))[1]
  trace <- parse_beast_tracelog_file(trace_path)
  
  burnin <- 0.1 * max(trace$Sample)
  ess <- trace |> 
    mutate(across(-Sample, ~ calc_ess(.x, 7500))) |> 
    tail(1) |> 
    pivot_longer(-"Sample",
                 names_to = "param",
                 values_to = "ess")
  
  mean <- trace |>
    filter(Sample >= burnin) |> 
    pivot_longer(-"Sample",
                 names_to = "param",
                 values_to = "value") |> 
    group_by(param) |> 
    summarize(mean = mean(value)) |> 
    left_join(ess, by=join_by(param)) |> 
    rename(n = Sample)
  
  sim  <- paste0(strsplit(sim_dir, "/")[[1]][3], 
                 "_", strsplit(sim_dir, "/")[[1]][4])  
  scen <- strsplit(strsplit(sim_dir, "/")[[1]][6], "_")[[1]][1] 
  rep  <- strsplit(strsplit(sim_dir, "/")[[1]][6], "_")[[1]][2] 
  seed <- strsplit(strsplit(sim_dir, "/")[[1]][6], "_")[[1]][4] 
  
  trace_summary <- tibble(sim, scen, rep, seed) |> 
    cross_join(mean)
  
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
  
  print(dim(t))
  print(names(t))
  print(head(t))
  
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

print(dirs)
for (dir in dirs) {
  print(list.dirs(
    file.path(dir, "mascot_results"),
    recursive = FALSE
  ))
}


if(!dir.exists(out_dir)) {
  dir.create(out_dir)
}

run_functions(dirs, out_dir)
