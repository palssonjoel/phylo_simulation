# ==============================================================================
# apply_sampling.R
# ==============================================================================
#
# PURPOSE
# Sample from the full simulated epidemics and produce a subsampled and pruned 
# transmission tree consisting of the combined hosts of each sampling scheme.

#
# APPROACH
# 1. Load simulation (done by caller, once per .rds)
# 2. For each scheme x draw: sample n host IDs from the FULL host table
#    -> table of (host_id, scheme, draw)
# 3. Union of all sampled IDs; add all ancestors of the union
# 4. Build transmission tree on this reduced host set
# 5. Extract true node states, prune tree to the union of sampled hosts
# 
# The output can then be fed into Alisim to get a simulated alignment.

# OUTPUTS
# union_tree.nwk           = Combined tree of all sampling schemes
# sample_table.rds         = All sample host.IDs, seed, and sampling scheme
# subsampled_nosoi_sim.rds = Nosoi sim only with the sampled hosts, and their
#                            ancestors.
# ============================================================================== 

library(dplyr)
library(tidyr)
library(tibble)
library(nosoi)
library(ape)

sample_scheme <- function(host_table, scheme, n = 500) {
  # scheme = "real"   -> quotas from seq_proportion
  #          "prop"    -> quotas from pop_proportion
  #          "random" -> uniform over all infected hosts (no weights)
  # Returns host IDs. Within each state, sample by the same time rule for all schemes.
 
  # Load props
  props <- read.csv("output/bias_props.csv")
  
  if(scheme == "real") {
    
    # Calculate no. of rows for each country
    props$n_rows <- round(props$seq_proportion * n, digits = 0)
    
    # Get only those rows through inner_join
    samples <- host_table |>
      inner_join(props |> select(country, n_rows),
                 by = c("current.in" = "country")) |>
      group_by(current.in) |>
      group_modify(~ slice_sample(.x, n = min(unique(.x$n_rows), nrow(.x)))) |>
      ungroup() |> 
      pull(hosts.ID)
  } else if (scheme == "prop") {
    
    # Calculate no. of rows for each country
    props$n_rows <- round(props$pop_proportion * n, digits = 0)
    
    # Get only those rows
    samples <- host_table |>
      inner_join(props|> select(country, n_rows),
                 by = c("current.in" = "country")) |>
      group_by(current.in) |>
      group_modify(~ slice_sample(.x, n = min(unique(.x$n_rows), nrow(.x)))) |>
      ungroup() |> 
      pull(hosts.ID)
  } else if (scheme == "random") {
    samples <- slice_sample(host_table, n = n) |> 
      pull(hosts.ID)
  }
  
  return(samples)
}

run_simulation_pipeline <- function(sim, n_draws = 2, out_dir) {
  # 1. Load simulation (done by caller, once per .rds)
  # 2. For each scheme x draw: sample n host IDs from the FULL host table
  #    -> table of (host_id, scheme, draw)
  # 3. Union of all sampled IDs; add all ancestors of the union
  # 4. Build transmission tree on this reduced host set
  # 5. Extract true node states, prune tree to the union of sampled hosts
  
  cat("Getting host table...")
  host_table <- getHostData(sim)
  cat("Done!")
  
  schemes <- c("real", "prop", "random")
  samples <- list()
  n_values <- c(150, 500)
  
  cat("Sampling simulation...")
  for (n in n_values) {
    for (i in seq_len(n_draws)) {
      for (s in schemes) {
        seed <- sample.int(999999999, 1)
        set.seed(seed)
        ids <- sample_scheme(host_table, s, n)     
        samples[[paste(s, n, i, sep = "_")]] <- tibble(
          hosts.ID = ids, scheme = s, n = n, draw = i, seed = seed
        )
      }
    }
    print("Sampling done!")
  }
  sample_table <- bind_rows(samples)
  union_ids    <- unique(sample_table$hosts.ID)
  
  ht <- as.data.table(host_table); setkey(ht, hosts.ID)
  
  keep <- union_ids; frontier <- keep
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
  
  cat("Bulding union tree...")
  tree <- getTransmissionTree(sim_sub)
  phy <- tree@phylo
  cat("Tree done!")
  
  union_tree <- ape::drop.tip(phy, setdiff(phy$tip.label, union_ids))
  stopifnot(ape::Ntip(union_tree) == length(union_ids))
  
  #union_tree$edge.length <- union_tree$edge.length * (4e-3 / 365.25)  # days -> subs/site
  ape::write.tree(union_tree, file.path(out_dir, "union_tree.nwk"))
  saveRDS(sample_table, file.path(out_dir, "sample_table.rds"))
  saveRDS(sim_sub, file.path(out_dir, "subsampled_nosoi_sim.rds"))
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir        <- if(length(args) >= 1) as.character(args[1])  
out_dir        <- if(length(args) >= 2) as.character(args[2]) 

if(is.null(sim_dir)) {
  stop("No simulation directory given.")
}

sim_dir <- normalizePath(sim_dir, mustWork = TRUE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)

#test_sim <- readRDS("output/simulation/1/nosoi_sim.rds")
full_sim <- tryCatch({
  readRDS(file.path(sim_dir, "/nosoi_sim.rds"))
}, error = function(e) {
  cat(paste0("No simulation found in: ", sim_dir))
  NULL
}
)

cat("Loading simulation...")  
sim <- readRDS(file.path(sim_dir, "/nosoi_sim.rds"))
cat(paste0("Simulation loaded from dir: ", sim_dir))

run_simulation_pipeline(sim, n_draws = 2, out_dir)
