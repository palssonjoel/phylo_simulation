
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(tibble)
library(nosoi)
library(ape)

calculate_bias <- function(seq_data, pop_stats) {
  # Prepare dataset with population and sequence props, and bias
  # calculation
  
  # Total population and deme proportion of total
  pig_total <- sum(pop_stats$exporter_herd_size)
  pop_stats$pop_proportion <- pop_stats$exporter_herd_size / pig_total
  
  # Deduplicate seq_data
  seq_data <- seq_data[!duplicated(seq_data$name), ]
  
  # Prep dataframe
  country_data <- seq_data |> 
    count(country, name = "seq_n") |> 
    left_join(pop_stats, by = join_by(country == exporter)) 
  
  
  # Filter for select countries
  top_10_countries <- c("Hungary", 
                        "Romania",
                        "Belgium",
                        "Italy", 
                        "Poland",
                        "Netherlands",
                        "Denmark",
                        "France",
                        "Germany",
                        "Spain")
  
  unreresented_countries <- setdiff(top_10_countries, top_10_countries)
  
  # Calculate props
  country_data <- country_data |> 
    filter(country %in% top_10_countries) 
    
  # Add unrepresented countries with 0 sequences
  unrepresented_countries <- setdiff(
    top_10_countries,
    country_data$country
  )
  
  missing_data <- tibble(
    country = unrepresented_countries,
    seq_n = 0
  ) |>
    left_join(
      pop_stats |>
        rename(country = exporter),
      by = "country"
    ) |>
    select(country, seq_n, exporter_herd_size)
  
  country_data <- bind_rows(country_data, missing_data)
  
  pseudocount <- 0.01
  
  country_data <- country_data |>
    mutate(
      seq_n = seq_n + pseudocount)
  
  # Calculate props and bias
  country_data <- country_data |> 
    mutate(seq_proportion = seq_n / sum(seq_n),
           pop_proportion = exporter_herd_size / sum(exporter_herd_size))
  
  
  
  country_data["bias"]     <- country_data$seq_proportion / country_data$pop_proportion
  country_data["log_bias"] <- log(country_data$bias)
  
  return(country_data)
}

visualize_bias <- function(country_data) {
  # Generate bargraph of props nad log(bias)
  
  country_plot <- country_data |>  
    mutate(pop_proportion = pop_proportion * 100,
           seq_proportion = seq_proportion * 100) |> 
    pivot_longer(cols = ends_with("proportion"),
                 names_to = "type",
                 values_to = "value") |> 
    ggplot(aes(country, value, fill = type)) +
    geom_col(position="dodge") +
    scale_fill_manual(
      values = c(
        "pop_proportion" = "grey75",
        "seq_proportion" = "grey25"
      ),
      labels = c("Population", "Sequences"),
      name = "Category"
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          legend.position = "top",) +
    labs(
      title = "A",
      x = NULL,
      fill = "Category",
      y = "% of category"
    ) +
    scale_y_continuous(
      limits = c(0, NA), # Make bars touch x axis
      expand = expansion(mult = c(0, 0.05))
    )
  
  log_plot <- country_data |> 
    ggplot(aes(country, log_bias)) +
    geom_col(fill = "grey25") +
    geom_text(
      aes(
        y = pmax(log_bias, 0) + 0.1,
        label = sprintf("%.2f", log_bias)
      ),
      vjust = 0
    ) +
    geom_hline(yintercept = 0) +
    theme_classic() +
    labs(
      title = "B",
      x = "Country",
      y = "Degree of sampling bias",
      caption = "Bias calculated as the logarithm of sequence proportion divided by population proportion for each country.\nestimate_sampling_bias.R"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    )
  
  return(country_plot / log_plot)
}

sample_scheme <- function(host_table, scheme, n = 500) {
  # scheme = "real"   -> quotas from seq_proportion
  #          "prop"    -> quotas from pop_proportion
  #          "random" -> uniform over all infected hosts (no weights)
  # Returns host IDs. Within each state, sample by the same time rule for all schemes.
 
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

run_simulation_pipeline <- function(sim, n = 500, n_draws = 2, out_dir) {
  # 1. Load simulation (done by caller, once per .rds)
  # 2. For each scheme x draw: sample n host IDs from the FULL host table
  #    -> table of (host_id, scheme, draw)
  # 3. Union of all sampled IDs; add all ancestors of the union
  # 4. Build transmission tree on this reduced host set
  # 5. Extract true node states, prune tree to the union of sampled hosts
  # 6. Scale branch lengths (days -> subs/site), run AliSim once
  # 7. For each scheme x draw: subset alignment, prune truth tree,
  #    subset node states; save with IDs and seed
  
  host_table <- getHostData(sim)
  schemes <- c("real", "prop", "random")
  samples <- list()
  
  # Create table with drawn IDs, scheme used, draw no., seed
  for (i in seq_len(n_draws)) {
    for (s in schemes) {
      
      seed <- sample.int(999999999, 1)
      set.seed(seed)
      
      ids <- sample_scheme(host_table, scheme = s, n = n)
      
      samples[[paste(s, i, sep = "_")]] <- tibble(
        hosts.ID = ids,
        scheme   = s,
        draw     = i,
        seed     = seed
      )
    }
  }
 
  sample_table <- bind_rows(samples)               # one row per host, scheme, draw
  union_ids    <- unique(sample_table$hosts.ID)    # each sampled host once
  
  ht <- as.data.table(host_table); setkey(ht, hosts.ID)
  
  keep <- unique(sample_table$hosts.ID); frontier <- keep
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
  
  tree <- getTransmissionTree(sim_sub)
  phy <- tree@phylo
  
  union_tree <- ape::drop.tip(phy, setdiff(phy$tip.label, union_ids))
  stopifnot(ape::Ntip(union_tree) == length(union_ids))
  
  #union_tree$edge.length <- union_tree$edge.length * (4e-3 / 365.25)  # days -> subs/site
  ape::write.tree(union_tree, file.path(out_dir, "union_tree.nwk"))
  saveRDS(sample_table, file.path(out_dir, "sample_table.rds"))
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir        <- if(length(args) >= 1) as.character(args[1])  
n              <- if(length(args) >= 2) as.integer(args[2]) else 150
out_dir        <- if(length(args) >= 3) as.character(args[3]) 

if(is.null(sim_dir)) {
  stop("No simulation directory given.")
}

sim_dir <- normalizePath(sim_dir, mustWork = TRUE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)
# Load data
#test_sim <- readRDS("output/simulation/1/nosoi_sim.rds")
full_sim <- readRDS(file.path(sim_dir, "/nosoi_sim.rds"))
seq_data  <- read.csv("config/NCBI_HA_y2000-present_resultset.csv")
pop_stats <- read.csv("output/trade_movement_rates_eu.csv") |> 
  select(exporter, exporter_herd_size) |> 
  distinct()

props <- calculate_bias(seq_data, pop_stats)
run_simulation_pipeline(full_sim, n, n_draws = 2, out_dir)
