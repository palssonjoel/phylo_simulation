# ==============================================================================
# Main swIAV epidemic simulatuion
# ==============================================================================
#
# PURPOSE
# -------
#
# APPROACH
# --------
# Based on the tutorial: https://slequime.github.io/nosoi/articles/discrete.html
#
# OUTPUTS
# -------
# nosoi_sim.rds 
# 
# ============================================================================== 

library(nosoi)
library(dplyr)
library(ggtree)
library(ggplot2)
library(treeio)
library(seqinr)
library(phangorn)
library(logr)
library(Biostrings)
#library(gridExtra)

run_nosoi <- function(transition_matrix, max_infections, sim_length, move_odds, out_dir) {
  
  # Deme pig population stats for density dependence 
  pop_stats <- read.csv("../output/trade_movement_rates_eu.csv") |> 
    select(exporter, exporter_herd_size) |> 
    distinct()
  
  #############################################################################
  #                               DEFINE NOSOI FUNCTIONS
  #############################################################################
  
  # Core  set of functions for the simulation are:
  #   - pExit = Probability that host exits simulation (death, cured, etc.)
  #   - pMove = Probability that a host leaves its current state. NOT the same 
  #             as movement probabilities in transition matrix.
  #   - sdMove = SD of the random walk in pMove
  #   - nContact = Number of potentially infectious contacts an infected host can 
  #                encounter per unit of time.
  #   - pTrans = Probability of transmission over time, when a contact occurs. Can
  #              be set to e.g. seasionality. 
  # 
  
  p_move_func <- function(t, current.in) {
    if (current.in == "Belgium") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Denmark") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "France") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Germany") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Hungary") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Italy") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Netherlands") p_odds <- move_odds$p_internal[move_odds$exporter==current.in] 
    if (current.in == "Poland") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Romania") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    if (current.in == "Spain") p_odds <- move_odds$p_internal[move_odds$exporter==current.in]
    
    return(p_odds)
  }
  
  # ASSUMPTION: For now, I will assume that it is the same for all countries.
  n_contact_func <- function(t) {
    abs(round(rnorm(1, 1, 1)))
  }
  
  # pTrans depends on incubation time, which is often cited between 1-3 days
  # p_max is a constant probability of transmission
  p_trans_func <- function(t, p_max, t_incubation) {
    if(t < t_incubation){p = 0}
    if(t >= t_incubation){p = p_max}
    return(p)
  }
  
  t_incub_func <- function(x){pmax(0, rnorm(x, mean = 2, sd = 0.5))}
  #p_max_func <- function(x){rbeta(x, shape1=1, shape2=3)}
  
  #p_max_func <- function(x) {
  #  pmax(0, rbeta(x, shape1 = 3, shape2 = 5))
  #}
  
  # According to https://pmc.ncbi.nlm.nih.gov/articles/PMC4146608/#s3
  # Transmission rate for unvaccinated pigs is 0.285/day
  # Table 2, sows/gilts). Converting to probability using
  # 1 - exp(-rate * time) gives 0.2480. Same calculation for the
  # lower and upper CI (0.091 - 0.9):
  # p_lower = 0.0870, p_upper = 0.5934
  
  p_max_func <- function(n     = 1,
                         rate  = 0.285,
                         lower = 0.091,
                         upper = 0.9,
                         t     = 1) {
    
    z95 <- qnorm(0.975)
    
    meanlog  <- log(rate)
    sd_lower <- (log(rate)  - log(lower)) / z95   # spread below the median
    sd_upper <- (log(upper) - log(rate))  / z95   # spread above the median
    
    z <- rnorm(n)
    r <- ifelse(z < 0,
                exp(meanlog + sd_lower * z),
                exp(meanlog + sd_upper * z))
    
    1 - exp(-r * t)    # convert rate draws to probability
  }
  
  p_trans_density <- function(t, prestime, current.in, host.count, p_max, t_incubation) {
    # This adds a density dependent suppression to p_trans_func_diff(),
    # which reduces the number of active hosts in each country after 
    # increasing above the cutoff point K. This is introduced to 
    # allow for endemic spread, without the epidemic scaling to unsustainable
    # levels when expanded to run over 10-20 years.
    
    if (current.in == "Belgium") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Denmark") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "France") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Germany") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Hungary") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Italy") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Netherlands") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Poland") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Romania") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    if (current.in == "Spain") pop <- pop_stats$exporter_herd_size[pop_stats$exporter==current.in]
    
    if (t < t_incubation) {
      return(0)
    }
    
    # Initial boost to allow establishment
    #if (host.count < 50 && prestime < 100) {
    #  return(0.5)
    #}
    
    # Density dependent suppression
    h <- 1   # sharpess of suppression. 1 = gradual, 2 = strong
    q <- 0.001 # prop of population to use for suppression
    K <- q * pop
    
    # K = 1%: https://pmc.ncbi.nlm.nih.gov/articles/PMC4146608/?utm_source=chatgpt.com
    
    density_factor <- 1 / (1 + (host.count / K)^h)
    
    p_trans <- p_max * density_factor
    
    return(p_trans)
  }
  
  p_exit_func <- function(t, current.in, t_incubation) {
    if (current.in == "Belgium") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Denmark") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "France") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Germany") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Hungary") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Italy") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Netherlands") p_odds <- move_odds$p_external[move_odds$exporter==current.in] 
    if (current.in == "Poland") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Romania") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    if (current.in == "Spain") p_odds <- move_odds$p_external[move_odds$exporter==current.in]
    
    if (t < t_incubation) { 
      # During incubation, pigs can only be removed by being transported outside the
      # simulation. 
      
      return(p_odds) }
    else {
      # base rate = 0.20/day → mean ~5 days post-incubation illness
      # supported by: https://pmc.ncbi.nlm.nih.gov/articles/PMC4146608/#s3
      # Then add country specific odds of moving outside the simulation
      
      p_exit <- 1 - (1 - (1/5)) * (1 - p_odds)
      #p_exit <- 1/5
      return(p_exit)  
    }
  }
  
  ################################################################################
  # Epidemic dynamics histograms
  ################################################################################
  # Mainly used when setting up, but not useful for actual runs. 
  
  # Number of simulated values
  #n <- 10000
  
  # Generate values
  #t_incub <- t_incub_func(n)
  #p_max <- p_max_func(n)
  #n_contacts <- replicate(n, n_contact_func(0))
  #p_moves <- replicate(n, p_move_func(0))
  
  # Histograms
  #incub_plot <- ggplot(data.frame(t_incub), aes(x = t_incub)) +
  #  geom_histogram(bins = 50) +
  #  labs(
  #    title = "Distribution of incubation time",
  #    x = "Incubation time",
  #    y = "Frequency"
  #  ) +
  #  theme_minimal()
  
  #p_max_plot <- ggplot(data.frame(p_max), aes(x = p_max)) +
  #  geom_histogram(bins = 50) +
  #  labs(
  #    title = "Distribution of maximum transmission probability",
  #    x = "p_max",
  #    y = "Frequency"
  #  ) +
  #  theme_minimal()
  #p_max_plot
  #n_contacts_plot <- ggplot(data.frame(n_contacts), aes(x = n_contacts)) +
  #  geom_histogram(
  #    breaks = seq(-0.5, max(n_contacts) + 0.5, by = 1)
  #  ) +
  #  labs(
  #    title = "Distribution of nContact",
  #    x = "Number of contacts",
  #    y = "Frequency"
  #  ) +
  #  theme_minimal()
  #n_contacts_plot
  #movement_plot <- ggplot(data.frame(p_moves), aes(x = p_moves)) +
  #  geom_histogram() +
  #  labs(
  #    title = "Distribution of pMove",
  #    x = "Move probability",
  #    y = "Frequency"
  #  ) +
  #  coord_cartesian(xlim = c(0, 0.1)) +
  #  theme_minimal()
  
  #combined_plot <- grid.arrange(
  #  incub_plot,
  #  p_max_plot,
  #  n_contacts_plot,
  #  movement_plot,
  #  ncol = 2
  #)
  
  #ggsave(
  #  filename = paste0(out_dir,"histograms.png"),
  #  plot = combined_plot,
  #  width = 10,
  #  height = 8,
  #  units = "in",
  #  dpi = 300
  #)
  
  ################################################################################
  # Run transmission simulation
  ################################################################################
  
  msg <- (paste0("Starting transmission simulation\n",
                   "Timepoint: ", format(Sys.time(), "%H:%M:%S"), "\n",
                   "Max infected: ", max_infections, "\n",
                   "Time limit: ", sim_length, "\n"))
  print(msg)
  
  # Run simulation
  time_start <- Sys.time()
  simulation <- nosoiSim(type="single", popStructure="discrete",
                         length.sim=sim_length, max.infected=max_infections, init.individuals=1, init.structure="Denmark", 
                         
                         structure.matrix=transition_matrix,
                         
                         pExit = p_exit_func,
                         param.pExit=list(t_incubation=t_incub_func),
                         timeDep.pExit=FALSE,
                         diff.pExit=TRUE,
                         
                         pMove = p_move_func,
                         param.pMove=NA,
                         timeDep.pMove=FALSE,
                         diff.pMove=TRUE,
                         
                         nContact=n_contact_func,
                         param.nContact=NA,
                         timeDep.nContact=FALSE,
                         diff.nContact=FALSE,
                         
                         pTrans = p_trans_density,
                         param.pTrans = list(p_max=p_max_func,t_incubation=t_incub_func),
                         timeDep.pTrans=TRUE,
                         diff.pTrans=TRUE,
                         hostCount.pTrans = TRUE,
                         
                         prefix.host="H",
                         print.progress=TRUE,
                         print.step=10)
  time_end <- Sys.time()
  duration <- difftime(time_end, time_start, units = "mins")
  
  msg <- paste0(
    "Transmission simulation complete. Time elapsed: ",
    round(as.numeric(duration), 2), " ", units(duration)
  )
  print(msg)
  
  return(simulation)
}

run_simulation <- function(max_infections, 
                           sim_length,
                           run_no, 
                           out_dir,
                           no_states) {
  
  # SETUP
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  if(no_states == 10) {
    transition_matrix <- as.matrix(
      read.csv("../output/trade_matrix_top10.csv",
               row.names = 1,
               check.names = FALSE))
    
    move_odds <- read.csv("../output/move_odds.csv") |> 
      select(exporter, p_exp_internal_10, p_external_10) |> 
      dplyr::rename(p_internal = p_exp_internal_10,
             p_external = p_external_10)
  }
  
  if(no_states == 5) {
    transition_matrix <- as.matrix(
      read.csv("../output/trade_matrix_top5.csv",
               row.names = 1,
               check.names = FALSE))
    
    move_odds <- read.csv("../output/move_odds.csv") |> 
      select(exporter, p_exp_internal_5, p_external_5) |> 
      dplyr::rename(p_internal = p_exp_internal_5,
             p_external = p_external_5) |> 
      filter(!is.na(p_internal))
  }
  
  
  # Normalize transition matrix
  transition_matrix <- transition_matrix / rowSums(transition_matrix)
  
  # Correct floating-point residuals
  for (i in seq_len(nrow(transition_matrix))) {
    j <- which.max(transition_matrix[i, ])
    transition_matrix[i, j] <-
      transition_matrix[i, j] + (1 - sum(transition_matrix[i, ]))
  }
  
  # Verify
  print(rowSums(transition_matrix))
  print(all(rowSums(transition_matrix) == 1))
  
  successful_runs <- 0
  attempts <- 0
  
  max_attempts <- run_no * 100
  
  # Run simulation until run_no of complete simulations are done, 
  # discarding failed runs. 
  while (successful_runs < run_no && attempts < max_attempts) {
    
    attempts <- attempts + 1
    
    seed <- sample.int(999999999, 1)
    set.seed(seed)
    
    print(
      paste0(
        "Attempt ", attempts,
        " | Successful simulations: ",
        successful_runs, "/", run_no,
        " | Seed = ", seed
      )
    )
    
    simulation_dir <- out_dir
    
    # --------------------------------------------------
    # Run epidemic simulation
    # --------------------------------------------------
    
    trans_simulation <- tryCatch({
      
      run_nosoi(
        transition_matrix,
        max_infections = max_infections,
        sim_length = sim_length,
        move_odds = move_odds,
        out_dir = simulation_dir
      )
      
    }, error = function(e) {
      
      msg <- paste0(
        "Attempt ", attempts,
        " failed with error: ",
        conditionMessage(e)
      )
      
      #message(msg)
      print(msg)
      
      return(NULL)
    })
    
    if (is.null(trans_simulation)) {
      next
    }
    
    # --------------------------------------------------
    # Check whether epidemic was successful
    # --------------------------------------------------
    
    host_table <- getTableHosts(trans_simulation)
    n_hosts <- nrow(host_table)
    final_time <- max(host_table$out.time, na.rm = TRUE) 
    
    # Warn if the simulation reaches the host limit, but do not reject it
    if (n_hosts >= max_infections) {
      msg <- paste0(
        "Attempt ", attempts,
        " reached max host threshold (", max_infections,
        ") at day ", final_time, "."
      )
      print(msg)
    }
    
    # Accept simulations that reach at least 80% of the requested time
    min_acceptable_time <- 0.80 * sim_length
    if (final_time < min_acceptable_time && n_hosts < max_infections) {
      msg <- paste0(
        "Attempt ", attempts,
        " rejected: epidemic ended at day ",
        round(final_time, 1),
        " (< 90% of ", sim_length, " days = ",
        round(min_acceptable_time, 1), " days)."
      )
      print(msg)
      next
    }
    
    # --------------------------------------------------
    # Successful simulation
    # --------------------------------------------------
    
    successful_runs <- successful_runs + 1
    
    msg <- paste0(
      "Successful simulation ",
      successful_runs,
      "/", run_no,
      " obtained after ",
      attempts,
      " attempts."
    )
    
    print(msg)
    
    # --------------------------------------------------
    # Save successful nosoi output
    # --------------------------------------------------
    
    saveRDS(
      trans_simulation,
      paste0(simulation_dir, "/nosoi_sim.rds")
    )
    
    # Create simulation dir and save data
    sim_data_dir <- file.path(simulation_dir, "sim_data")
    dir.create(sim_data_dir, showWarnings = FALSE)
    
    save_table <- function(expr, file) {
      tryCatch(
        {
          write.csv(expr, file.path(sim_data_dir, file), row.names = FALSE)
        },
        error = function(e) {
          warning("Failed to save ", file, ": ", conditionMessage(e), call. = FALSE)
        }
      )
    }
    
    save_table(host_table,                    "host_table_full.csv")
    save_table(getTableState(trans_simulation), "state_table_full.csv")
    save_table(getDynamic(trans_simulation),    "dyn_table_full.csv")
    save_table(getCumulative(trans_simulation), "cumu_table_full.csv")
    
    # Summary is a list, save as R object rather than a CSV
    saveRDS(summary(trans_simulation), file.path(sim_data_dir, "sim_summary_full.rds"))
    
    print("Simulation saved!")
    
    print(
      paste0(
        "Simulation ",
        successful_runs,
        " complete."
      )
    )
    
    print(
      "========================================================================="
    )
  }
  
  # --------------------------------------------------
  # Final status
  # --------------------------------------------------
  
  if (successful_runs < run_no) {
    
    warning(
      "Only ",
      successful_runs,
      " successful simulations obtained after ",
      attempts,
      " attempts."
    )
    
  } else {
    
    print(
      paste0(
        "All ",
        run_no,
        " successful simulations completed after ",
        attempts,
        " attempts."
      )
    )
  }
}
  
# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
max_infections    <- if(length(args) >= 1) as.numeric(args[1])   else 10000
sim_length        <- if(length(args) >= 2) as.numeric(args[2])   else 365
run_no            <- if(length(args) >= 3) as.numeric(args[3])   else 50
no_states         <- if(length(args) >= 4) as.numeric(args[4])   else 10
out_dir           <- if(length(args) >= 5) as.character(args[5]) else "/output/simulation/"

#setwd("..")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)

cat("Output directory:", out_dir, "\n")

run_simulation(max_infections = max_infections,
               sim_length = sim_length,
               run_no = run_no,
               out_dir = out_dir,
               no_states = no_states)

