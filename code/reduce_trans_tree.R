# ==============================================================================
# reduce_trans_tree.R
# ==============================================================================
#
# PURPOSE
# Full simulation is far too large to create a transmission tree in a reasosnable
# amount of time. This script loads a nosoi sim output (rds) and creates a 
# transmission tree which is reduced in size.
#
# APPROACH
# From the simulation, do a random extraction of rows as defined by n in slice_sample.
# Then, append every ancestral host to this list. With this, recreate a nosoi sim
# object with only the selected hosts and create the transmission tree. 
# There is randomness in the script, but a simulation with 100e6 hosts can be reduced
# to roughly 6e5 without affecting the state representation. However, this method
# favors transmission chains "in the middle" of the simulation, so the no. of active
# hosts in each country goes from a logistic curve to a bell curve.
# 
#
# OUTPUTS
# reduced_tree.nwk
#
# ============================================================================== 


library(nosoi)
library(dplyr)
library(ggplot2)
library(patchwork)
library(treeio)
library(sys)

reduce_tree <- function(sim, out_dir) {
  
  seed <- sample.int(999999999, 1)
  set.seed(seed)
  message(paste0("Using seed: ", seed))
  
  host_table <- getTableHosts(sim)
  host_table$date.time <- host_table$out.time / 365.25 # Crete beast-friendly time format
  
  # Reduce host_table, include first and last cases
  index <- slice_head(host_table)
  final <- slice_tail(host_table)
  
  message("Creating reduced simulation...")
  
  # Random reduction
  host_subsample <- slice_sample(host_table, n=10000); host_subsample <- rbind(index, host_subsample, final)
  
  # Break time into bins and sample proportionally in each bin
  #n_sample <- 100
  
  #host_subsample <- host_table %>%
  #  mutate(time_bin = cut(inf.time, breaks = 10)) %>%
  #  group_by(time_bin, inf.in) %>%
  #  slice_sample(prop = 0.01) %>%
  #  ungroup()
  
  # 1. sample hosts then add all ancestors
  ht <- as.data.table(host_table); setkey(ht, hosts.ID)
  
  keep <- unique(host_subsample$hosts.ID); frontier <- keep
  repeat {
    par <- unique(ht[.(frontier), inf.by])
    par <- par[!is.na(par) & par != "NA"]
    new <- setdiff(par, keep)
    if (!length(new)) break
    keep <- c(keep, new); frontier <- new
  }
  
  # 2-3. filter host table and state table to the same IDs
  sim_sub <- sim
  sim_sub$host.info.A$table.hosts <- sim$host.info.A$table.hosts[hosts.ID %chin% keep]
  sim_sub$host.info.A$table.state <- sim$host.info.A$table.state[hosts.ID %chin% keep]
  sim_sub$host.info.A$N.infected  <- length(keep)
  
  # Counts
  reduced_n <- sim_sub$host.info.A$table.hosts |> nrow()
  full_n    <- sim$host.info.A$table.hosts |> nrow()
  
  message("Done!")
  message(paste0("Full n hosts: ", full_n))
  message(paste0("Reduced n hosts: ", reduced_n))
  # Check dynamics for consistency
  #reduced_dyn <- getDynamic(sim_sub)
  #full_dyn    <- getDynamic(sim)
  
  # Active hosts per timestep, by state
  #reduced_dyn |> 
  #  group_by(state, t) |> 
  #  ggplot(aes(t, Count, color=state)) +
  #  geom_path(linewidth = 1) +
  #  labs(
  #    title = "Epidemic dynamics",
  #   y = "No. Active hosts",
  #    x = "time"
  #  ) 
  
  #full_dyn |> 
  #  group_by(state, t) |> 
  #  ggplot(aes(t, Count, color=state)) +
  #  geom_path(linewidth = 1) +
  #  labs(
  #    title = "Epidemic dynamics",
  #    y = "No. Active hosts",
  #    x = "time"
  #  ) 
  
  
  # 4. nosoi's own functions, now on a small object
  message("Getting transmission tree...")
  reduced_tree <- getTransmissionTree(sim_sub)
  
  saveRDS(sim_sub, paste0(out_dir, "reduced_nosoi_sim.rds"))
  #write.csv(sim_sub$host.info.A$table.hosts, paste0(out_dir, "reduced_host_table.csv"))
  write.beast.newick(reduced_tree, paste0(out_dir, "reduced_tree.nwk"))
  
  print(paste0("All files saved in directory: ", out_dir))
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir <- if(length(args) >= 1) as.character(args[1])  

if(is.null(sim_dir)) {
  stop("No simulation directory given.")
}
if(is.null(out_dir)) {
  stop("No output directory given.")
}

sim_dir <- normalizePath(sim_dir, mustWork = TRUE)
simulation_dirs <- list.dirs(sim_dir)

# Remove first and last elements
simulation_dirs <- simulation_dirs[-1]  # Root folder
simulation_dirs <- simulation_dirs[-length(simulation_dirs)] # log folder

for(dir in simulation_dirs) {
  sim_file <- paste0(dir, "/nosoi_sim.rds")
  sim <- readRDS(sim_file)
  
  message(paste0("Reducing simulation in: ", dir))
  start_time <- Sys.time()
  reduce_tree(sim, dir)
  end_time <- Sys.time()
  
  duration <- difftime(end_time, start_time, units = "mins")
  
  msg <- paste0(
    "Reduced transmission tree extracted and saved. Time elapsed: ",
    round(as.numeric(duration), 2), " ", units(duration)
  )
  
  message(msg)
}
