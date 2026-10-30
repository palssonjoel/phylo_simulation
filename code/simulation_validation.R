# ==============================================================================
# Epidemic simulation QC script
# ==============================================================================
#
# PURPOSE
# -------
#
# APPROACH
# --------
# Loads output from simulation.R
# Benchmarking guidance mainly from:
# https://academic.oup.com/ve/article/9/1/vead010/7028398#401056156
# and https://onlinelibrary.wiley.com/doi/10.1002/sim.8086
#
# OUTPUTS
# -------
#
# ============================================================================== 


# Validation should occur on two leves:
# Within each simulation, and across all simulations

# Tests to do:
# - Root-to-tree regression
# - Compare R0

library(ggplot2)
library(dplyr)
library(nosoi)
library(data.table)


#simulation_dirs <- list.dirs("output/sim_5y_10states/")

# Remove first and last elements
#simulation_dirs <- simulation_dirs[-1]  # Root folder
#simulation_dirs <- simulation_dirs[-length(simulation_dirs)] # log folder

############################3
# TESTING
#path <- simulation_dirs[1]

#sim <- readRDS(paste0(path, "/nosoi_sim.rds"))

#sim <- readRDS("output/simulation/1/nosoi_sim.rds")

#host_table <- getTableHosts(sim)
#state_table <- getTableState(sim)
#dynamics_table <- getDynamic(sim)
#cumu_table <- getCumulative(sim)
#sim_sum <- summary(sim)

#ggplot(cumu_table, aes(t, Count)) +
#  geom_line() 

#ggplot(dynamics_table |> filter(state == "Denmark"), aes(t, Count, color = state)) +
#  geom_line() +
#  labs(
#    title = "No. active hosts"
#  )

# R0
#data = data.frame(R0=getR0(sim)$R0.dist)
#ggplot(data=data, aes(x=R0)) + geom_histogram() + theme_minimal()

# Active hosts per timestep, by state
#dynamics_table |> 
#  group_by(state, t) |> 
#  ggplot(aes(t, Count, color=state)) +
#  geom_path(linewidth = 1) +
#  labs(
#    title = "Epidemic dynamics",
#    y = "No. Active hosts",
#    x = "time"
#  ) 

#dynamics_table |> 
#  group_by(state, t) |> 
#  ggplot(aes(t, Count)) +
#  geom_path(linewidth = 1) +
#  facet_wrap(~ state) +
#  labs(
#    title = "Epidemic dynamics",
#    y = "No. Active hosts",
#    x = "time"
#  ) 

# no introductions into states
# Look up the infection state of each infector
#infector_states <- host_table[, .(
#  infector_id = hosts.ID,
#  infector_state = inf.in
#)]

# Add infector state to each infected host
#host_table2 <- merge(
#  host_table,
#  infector_states,
#  by.x = "inf.by",
#  by.y = "infector_id",
#  all.x = TRUE
#)

#introductions <- host_table2[
#  !is.na(infector_state) &
#    infector_state != inf.in,
#  .(introductions = .N),
#  by = inf.in
#]

#setorder(introductions, -introductions)

#introductions

#########################################################

library(data.table)
library(nosoi)

summarise_sim <- function(sim, sim_id, all_states = NULL,
                          establish_threshold = 10, compute_R0 = TRUE) {
  # One row per state for a single simulation.
  #   peak_active / peak_time : max active hosts and when it occurred
  #   last_active_time        : last timestep with >0 active hosts
  #   total_infected          : hosts infected in the state over the whole run
  #   first_intro_time        : inf.time of the first host infected in the state
  #   seeded_from             : state where that first host's infector was infected
  #   established             : peak_active >= establish_threshold
  #   R0_mean                 : simulation-level, repeated on every row
  
  hosts <- as.data.table(getTableHosts(sim))
  dyn   <- as.data.table(getDynamic(sim))
  
  # Make sure states that were never reached still get a row
  if (is.null(all_states)) all_states <- sort(unique(c(dyn$state, hosts$inf.in)))
  out <- data.table(sim_id = sim_id, state = all_states)
  
  # Peak and activity window
  peaks <- dyn[, .(peak_active = max(Count),
                   peak_time   = t[which.max(Count)]), by = state]
  last_active <- dyn[Count > 0, .(last_active_time = max(t)), by = state]
  
  # Final size per state
  size <- hosts[, .(total_infected = .N), by = .(state = inf.in)]
  
  # First introduction and its source
  setorder(hosts, inf.time)
  first <- hosts[, .SD[1], by = .(state = inf.in)]
  first[, seeded_from := hosts$inf.in[match(inf.by, hosts$hosts.ID)]]
  first <- first[, .(state, first_intro_time = inf.time, seeded_from)]
  
  for (tbl in list(peaks, last_active, size, first)) {
    out <- merge(out, tbl, by = "state", all.x = TRUE, sort = FALSE)
  }
  
  out[is.na(peak_active),    peak_active    := 0]
  out[is.na(total_infected), total_infected := 0L]
  out[, established := peak_active >= establish_threshold]
  out[, duration := last_active_time - first_intro_time]
  
  # Simulation-level R0 (same value on every row)
  out[, R0_mean := NA_real_]
  if (compute_R0) {
    r0 <- tryCatch(getR0(sim)$R0, error = function(e) NA_real_)
    out[, R0_mean := r0]
  }
  
  setcolorder(out, c("sim_id", "state"))
  out[]
}

build_summary_table <- function(simulation_dirs, out_file = NULL, ...) {
  results <- vector("list", length(simulation_dirs))
  
  for (i in seq_along(simulation_dirs)) {
    dir      <- simulation_dirs[i]
    sim_file <- file.path(dir, "nosoi_sim.rds")
    
    if (!file.exists(sim_file)) {
      message("Simulation missing in ", sim_file)
      next
    }
    
    message("Summarising: ", dir)
    sim <- readRDS(sim_file)
    results[[i]] <- summarise_sim(sim, sim_id = basename(dir), ...)
    rm(sim); gc()
  }
  
  summary_table <- rbindlist(results)
  
  if (!is.null(out_file)) {
    fwrite(summary_table, out_file)
    message("Saved: ", out_file)
  }
  summary_table
}

extract_data <- function(simulation_dirs) {
  # Extract nosoi simulation data into one large list. Uncomment sections to
  # load those as well - but this takes longer time.
  
  # Create lists
  #host_all     <- data.frame()
  #state_all    <- data.frame()
  dynamics_all <- data.frame()
  cumu_all     <- data.frame()
  
  i <- as.integer(1) 
  
  for (dir in simulation_dirs) {
    print(paste0("Reading file in: ", dir))
    sim_file <- paste0(dir, "/nosoi_sim.rds")
    
    if (file.exists(sim_file)) {
      sim <- readRDS(sim_file)
      
      # Load data tables
      #host_table     <- getTableHosts(sim)
      #state_table    <- getTableState(sim)
      dynamics_table <- getDynamic(sim)
      cumu_table     <- getCumulative(sim)
      
      # Add simulation ID
      #host_table$sim_id     <- toString(i)
      #state_table$sim_id    <- toString(i)
      dynamics_table$sim_id <- toString(i)
      cumu_table$sim_id     <- toString(i)

      # Append
      #host_all     <- rbind(host_all, host_table)
      #state_all    <- rbind(state_all, state_table)  
      dynamics_all <- rbind(dynamics_all, dynamics_table)  
      cumu_all     <- rbind(cumu_all, cumu_table)  
    } else {
      message(paste0("Simulation missing in ", sim_file))
    }
    print(paste0("Finished processing file in: ", dir))
    i <- i + 1L
  }
  
  all_data <- list(
    #host_all     = host_all,
    #state_all    = state_all,
    dynamics_all = dynamics_all,
    cumu_all     = cumu_all
  )
  
  return(all_data)
}

create_dyn_plot <- function(all_data, out_dir) {
  # Create plot showing all and average active hosts per timestep, facet-wrapped
  # by state. Save as pdf
  
  # Calculate average
  dynamics_avg <- all_data$dynamics_all |> 
    group_by(t, state) |> 
    summarise(sd = sd(Count, na.rm = TRUE),
              Count = mean(Count, na.rm = TRUE),
              .groups = "drop")
  
  # Create plot
  print("Creating dynamics plot...")
  dynamics_plot <- ggplot() +
    # Individual simulations: faded, grouped so lines don't connect across sim_id
    geom_line(data = all_data$dynamics_all, 
              aes(t, Count, group = sim_id), 
              color = "grey70", alpha = 0.4, linewidth = 0.3) +
    # Average trajectory on top
    geom_line(data = dynamics_avg, 
              aes(t, Count), 
              color = "firebrick", linewidth = 1) +
    facet_wrap(~state) +
    theme_minimal()
  
  # Save
  ggsave(filename = file.path(out_dir, "active_hosts_per_state.pdf"),
         plot = get_last_plot(),
         device = "pdf",
         dpi = 320)
  
}

create_cumu_plot <- function(all_data, out_dir) {
  
  # Calculate average
  cumu_avg <- all_data$cumu_all |> 
    group_by(t) |> 
    summarise(sd = sd(Count, na.rm = TRUE),
              Count = mean(Count, na.rm = TRUE),
              .groups = "drop")
  
  # Create plot
  print("Creating cumulative plot...")
  cumu_plot <- ggplot() +
    # Individual simulations: faded, grouped so lines don't connect across sim_id
    geom_line(data = all_data$cumu_all, 
              aes(t, Count, group = sim_id), 
              color = "grey70", alpha = 0.4, linewidth = 0.3) +
    # Average trajectory on top
    geom_line(data = cumu_avg, 
              aes(t, Count), 
              color = "firebrick", linewidth = 0.5) +
    theme_minimal()
  
  # Save
  ggsave(filename = file.path(out_dir, "cumulative_per_state.pdf"),
         plot = get_last_plot(),
         device = "pdf",
         dpi = 320)
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir        <- if(length(args) >= 1) as.character(args[1])  
out_dir        <- if(length(args) >= 2) as.character(args[2]) 

sim_dir <- normalizePath(sim_dir, mustWork = TRUE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)

cat("Output directory:",     out_dir, "\n")

simulation_dirs <- list.dirs(sim_dir)

# Remove first and last elements
simulation_dirs <- simulation_dirs[-1]  # Root folder
simulation_dirs <- simulation_dirs[-length(simulation_dirs)] # log folder

sim_dir <- "output/simulation/"

# Run functions
summary_table <- build_summary_table(
  simulation_dirs,
  out_file = file.path(out_dir, "simulations_summary.csv"),
  establish_threshold = 10
)

all_data <- extract_data(simulation_dirs)
create_dyn_plot(all_data, out_dir)
#create_cumu_plot(all_data, out_dir)

