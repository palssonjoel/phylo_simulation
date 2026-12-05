
library(tracerer) # don't reinvent the wheel, this has what I need :)
library(dplyr)
library(tidyr)
library(purrr)

#trace <- parse_beast_tracelog_file("output/simulation/sim_10y_5s/1/mascot_results/biased_1_mascot_53691/biased_1_mascot.log")


summarize_logs <- function(sim_dir) {
  
  trace_path <- Sys.glob(file.path(sim_dir, "*.log"))
  
  if (length(trace_path) != 1) {
    warning("Expected exactly one log file in: ", sim_dir)
    return(NULL)
  }
  
  trace <- parse_beast_tracelog_file(trace_path)
  
  # BEAST1 logs label the iteration column "state" instead of "Sample"
  if (!"Sample" %in% names(trace)) {
    if ("state" %in% names(trace)) {
      names(trace)[names(trace) == "state"] <- "Sample"
    } else {
      stop("No Sample/state column in ", trace_path, "; columns: ",
           paste(head(names(trace), 5), collapse = ", "))
    }
  }
  
  burnin_percentages <- c(10, 15, 20, 25, 30)
  
  param_summary <- map_dfr(burnin_percentages, function(pct) {
    
    burnin <- (pct / 100) * max(trace$Sample)
    sample_interval <- trace$Sample[2] - trace$Sample[1]
    trimmed <- trace |> filter(Sample >= burnin)
    
    # ESS
    ess <- trimmed |>
      mutate(across(-Sample, ~ calc_ess(.x, sample_interval))) |>
      tail(1) |>
      pivot_longer(
        -Sample,
        names_to = "param",
        values_to = "ess"
      ) |>
      select(-Sample)
    
    # Posterior means
    trimmed |>
      #filter(Sample >= burnin) |>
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
      left_join(ess, by = "param") |>
      mutate(burnin = paste0(pct))
  })
  
  # Metadata
  states <- max(trace$Sample)
  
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
  
  trace_summary <- tibble(sim, scen, rep, seed, states) |>
    cross_join(param_summary)
  
  return(trace_summary)
}

summarize_comb_logs <- function(sim_dir, lc_burnin = 10) {
  # sim_dir = sim_10y_5s/mascot_summary
  # lc_burnin = the -burnin % already applied by LogCombiner (recorded, not re-applied)
  
  sim_dir <- file.path(sim_dir, "DTA_results/combined")
  
  if (!dir.exists(sim_dir)) {
    warning("Combined directory not found: ", sim_dir)
    return(NULL)
  }
  
  logs <- list.files(sim_dir, pattern = "\\.log$", full.names = TRUE)
  
  # Ignore the rates files
  logs <- logs[!grepl("\\.location\\.rates_combined\\.log$", logs)]
  
  if (length(logs) == 0) {
    warning("No combined log files found in: ", sim_dir)
    return(NULL)
  }
  
  map_dfr(logs, function(trace_path) {
    print(paste0("Parsing ", trace_path))
    
    trace <- parse_beast_tracelog_file(trace_path)
    
    # BEAST1 logs label the iteration column "state" instead of "Sample"
    if (!"Sample" %in% names(trace)) {
      if ("state" %in% names(trace)) {
        names(trace)[names(trace) == "state"] <- "Sample"
      } else {
        stop("No Sample/state column in ", trace_path, "; columns: ",
             paste(head(names(trace), 5), collapse = ", "))
      }
    }
    
    sample_interval <- trace$Sample[2] - trace$Sample[1]
    
    ess <- trace |>
      mutate(across(-Sample, ~ calc_ess(.x, sample_interval))) |>
      tail(1) |>
      pivot_longer(-Sample, names_to = "param", values_to = "ess") |>
      select(-Sample)
    
    param_summary <- trace |>
      pivot_longer(-Sample, names_to = "param", values_to = "value") |>
      group_by(param) |>
      summarize(mean = mean(value), .groups = "drop") |>
      left_join(ess, by = "param") |>
      mutate(burnin = as.character(lc_burnin))
    
    # "sim_10y_5s_1", same format as the raw-log summary
    sim <- paste(
      basename(dirname(dirname(dirname(sim_dir)))),
      basename(dirname(dirname(sim_dir))),
      sep = "_"
    )
    
    # e.g. biased_1_biased_1_mascot_combined.log -> scen = "biased", rep = "1"
    parts <- strsplit(basename(trace_path), "_")[[1]]
    
    tibble(
      sim    = sim,
      scen   = parts[1],
      rep    = parts[2],
      seed   = NA_character_,   # two seeds went into each file
      states = max(trace$Sample)
    ) |>
      cross_join(param_summary)
  })
}

run_functions <- function(dirs, out_dir, comb_logs) {
  
  # "no" part no longer used
  if(comb_logs == "no") {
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
  
  if (comb_logs == "yes") {
    print("Processing combined logs...")
    
    comb_dirs <- list.dirs(out_dir, recursive = FALSE)
    print(comb_dirs)
    comb_dirs <- comb_dirs[grepl("^[0-9]+$", basename(comb_dirs))]
    
    t <- map_dfr(comb_dirs, summarize_comb_logs)
    t <- t |> mutate(low_ess = ess < 200)
    write.csv(t, file.path(out_dir, "logs_combined.csv"))
  }
}

run_functions_new <- function(dirs, out_dir, burnin) {
  
  print("Processing combined logs...")
  
  # Each directory is one simulation replicate (1, 2, ..., 10)
  t <- map_dfr(dirs, function(dir) {
    summarize_comb_logs(dir, lc_burnin = burnin)
  })
  
  t <- t |> 
    mutate(low_ess = ess < 200)
  
  write.csv(
    t,
    file.path(out_dir, "DTA_logs_combined.csv"),
    row.names = FALSE
  )
  
  print(paste("Finished. Processed", length(unique(t$sim)), "simulation replicates."))
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)

cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")

sim_dir <- if (length(args) >= 1) as.character(args[1]) else stop("Missing simulation directory")
burnin  <- if (length(args) >= 2) as.integer(args[2])   else 10  

# Simulation root, e.g. output/sim_10y_10s
dirs <- list.dirs(sim_dir, recursive = FALSE)

# Only numerical simulation directories (1-10)
dirs <- dirs[grepl("^[0-9]+$", basename(dirs))]

out_dir <- sim_dir

run_functions_new(dirs, out_dir, burnin)
