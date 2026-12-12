
library(dplyr)
library(tidyr)

# Summary table for simulations
# Include:
#  - R0: mean, distribution
#  - Cumultive cases: mean, distribution
#  - In-between country movevents: mean, distribution 
# 
# These data should sit in:
#  - sim_summary
#  - state_table (can re-use moves function from sim_map)
# Using an average of average approach here. Calculate e.g R0 mean
# for each simulation and then presenting mean of that

calc_moves <- function(state_table) {
  moves <- state_table |>
    dplyr::arrange(hosts.ID, time.from) |>
    dplyr::group_by(hosts.ID) |>
    dplyr::mutate(from = state, to = dplyr::lead(state)) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(to), from != to) |>
    dplyr::count(from, to, name = "n_moves")
  
  return(moves)
}

extract_data <- function(dirs, sim_type) {
  
  sim_stats <- list()
  
  for (dir in dirs) {
    
    # Skip logs directory
    if (basename(dir) == "logs") next
    
    # Only process numbered simulation directories
    if (!grepl("^\\d+$", basename(dir))) next
    
    sim_no <- basename(dir)
    message("Processing sim no. ", sim_no)
    
    if (sim_type == "full") {
      
      message("Using full simulation data")
      
      sim_summary <- readRDS(
        file.path(dir, "sim_data", "sim_summary_full.rds")
      )
      
      state_table <- read.csv(
        file.path(dir, "sim_data", "state_table_full.csv")
      )
      
    } else if (sim_type == "reduced") {
      
      message("Using reduced simulation data")
      
      reduced_sim <- readRDS(
        file.path(dir, "reduced_nosoi_sim.rds")
      )
      
      sim_summary <- nosoi::nosoiSummary(reduced_sim)
      state_table <- nosoi::getTableState(reduced_sim)
      
      rm(reduced_sim)
      
    } else {
      stop("Unknown sim_type: ", sim_type)
    }
    
    R0_dist <- sim_summary$R0$R0.dist
    n <- length(R0_dist)
    R0_mean <- mean(R0_dist, na.rm = TRUE)
    R0_sd <- sd(R0_dist, na.rm = TRUE)
    R0_se <- R0_sd / sqrt(n)
    
    sim_stats[[sim_no]] <- tibble(
      sim_no = sim_no,
      cumulative = max(sim_summary$cumulative$Count),
      n = n,
      R0_mean = R0_mean,
      R0_sd = R0_sd,
      R0_se = R0_se,
      R0_CI_lower = R0_mean - qt(0.975, df = n - 1) * R0_se,
      R0_CI_upper = R0_mean + qt(0.975, df = n - 1) * R0_se
    )
  }
  
  dplyr::bind_rows(sim_stats)
}

summarize_sims <- function(data, vars, conf = 0.95) {
  data %>%
    summarise(across(
      all_of(vars),
      list(
        mean  = ~ mean(.x, na.rm = TRUE),
        sd    = ~ sd(.x, na.rm = TRUE),
        n_sim = ~ sum(!is.na(.x))
      ),
      .names = "{.col}__{.fn}"
    )) %>%
    pivot_longer(
      everything(),
      names_to = c("variable", ".value"),
      names_sep = "__"
    ) %>%
    mutate(
      se       = sd / sqrt(n_sim),
      t_crit   = qt(1 - (1 - conf) / 2, df = n_sim - 1),
      ci_lower = mean - t_crit * se,
      ci_upper = mean + t_crit * se
    ) %>%
    select(variable, mean, sd, se, ci_lower, ci_upper)
}

roots <- c("10" = "../../../Dowloads/sim_10y_10s")#,
           #"5"  = "output/simulation/sim_10y_5s/")

results <- list()
for (k in names(roots)) {
  dirs <- list.dirs(roots[[k]], recursive = FALSE)
  print(dirs)
  for (type in c("full", "reduced")) {
    stats <- extract_data(dirs, sim_type = type)          # errors stop the loop here
    summ  <- summarize_sims(stats, c("cumulative", "n", "R0_mean"))
    stopifnot(nrow(stats) == 10)                          # sanity check on sim count
    write.csv(stats, sprintf("output/summary_stats/%s_sim_stats_%sstates.csv", type, k), row.names = FALSE)
    write.csv(summ,  sprintf("output/summary_stats/%s_%sstate_summary.csv",   type, k), row.names = FALSE)
    results[[paste(k, type, sep = "_")]] <- summ |> dplyr::mutate(sim = type, states = k)
  }
}

combined_all <- dplyr::bind_rows(results)
combined_all





