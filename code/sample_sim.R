
library(dplyr)

sample_scheme <- function(host_table, scheme, n = 150) {
  # scheme = "biased"   -> quotas from seq_proportion
  #          "prop"     -> quotas from pop_proportion
  #          "random"   -> uniform over all infected hosts (no weights)
  # Returns host IDs. Within each state, sample by the same time rule for all schemes.
  # Random sampling may be omitted, since it is essentially the same as proportional
  
  # Load props
  props_10 <- read.csv("output/bias_props.csv")
  
  # Normalize the sampling proportions bc they are calculated based on 10 states,
  # but also applied to the 5 state simulation. Without normalization, the 5 state
  # simulations gets <150 sequences drawn
  props <- props |>
    filter(country %in% unique(host_table$current.in)) |>
    mutate(
      seq_proportion = seq_proportion / sum(seq_proportion),
      pop_proportion = pop_proportion / sum(pop_proportion)
    )
  
  if(scheme == "biased") {
    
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

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir     <- if(length(args) >= 1) as.character(args[1])
out_dir     <- if(length(args) >= 2) as.character(args[2]) 

#out_dir <- file.path(out_dir, "sample_seqs")

if(!dir.exists(out_dir)) {
  dir.create(out_dir)
}

out_dir <- normalizePath(out_dir, mustWork = TRUE)

cat("Working directory:", getwd(), "\n")
cat("Output directory:", out_dir, "\n")

reduced_host_table <- readRDS(file.path(sim_dir, "reduced_host_table.rds"))

draws <- 2
drawn_hosts <- list()
schemes <- c("biased", "prop")

for (scheme in schemes) {
  n = 1 
  while (n <= draws) {
    
    seed <- sample.int(999999999, 1)
    set.seed(seed)
    
    hosts <- sample_scheme(
      host_table=reduced_host_table,
      scheme = scheme
    )
    
    drawn_hosts[[paste0(scheme, "_", n)]] <- tibble(
      hosts.ID = hosts, scheme = scheme, draw = n, seed = seed)
    n <- n + 1
  }
}

sample_table <- bind_rows(drawn_hosts)
write.csv(sample_table,
          file.path(out_dir, "sample_table.csv"))

