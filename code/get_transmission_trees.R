library(nosoi)
library(sys)



# For testing, extract only one tree
extract_single_tree <- function(directory) {
  # Extract tree from given directory, save in the same. Only extracts one tree.
  
  # Read file
  sim_file <- paste0(directory, "/nosoi_sim.rds")
  sim <- readRDS(sim_file)
  
  # Get transmission tree with time info
  time_start <- Sys.time()
  print(paste0("Getting transmission tree from dir: ", directory))
  
  tree <- getTransmissionTree(sim)
  write.beast.newick(reduced_tree, paste0(dir, "trans_tree.nwk"))
  
  time_end <- Sys.time()
  duration <- difftime(time_end, time_start, units = "mins")
  
  msg <- paste0(
    "Transmission tree extracted and saved. Time elapsed: ",
    round(as.numeric(duration), 2), " ", units(duration)
  )
  print(msg)
}

get_all_trees <- function(simulation_dirs) {
  # Extract all transmission trees from a folder containing folders with different
  # simulations. Each tree is saved into the individual simulation directory.
  # Depending on size and number of simulations, this may take a very long time. 
  
  i <- as.integer(1) 
  
  for (dir in simulation_dirs) {
    sim_file <- paste0(dir, "/nosoi_sim.rds")
    
    if (file.exists(sim_file)) {
      sim <- readRDS(sim_file)
      
      print(paste0("Getting transmission tree from dir: ", dir))
      
      time_start <- Sys.time()
      tree <- getTransmissionTree(sim)
      write.beast.newick(reduced_tree, paste0(dir, "trans_tree.nwk"))
      time_end <- Sys.time()
      
      duration <- difftime(time_end, time_start, units = "mins")
      
      msg <- paste0(
        "Transmission tree extracted and saved. Time elapsed: ",
        round(as.numeric(duration), 2), " ", units(duration)
      )
      
      print(msg)
    }
    i <- i + 1L
  }
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sim_dir        <- if(length(args) >= 1) as.character(args[1])  

if(is.null(out_dir)) {
  stop("No output directory given.")
}

if(is.null(simulation)) {
  stop("No simulation provided.")
}

sim_dir <- normalizePath(sim_dir, mustWork = TRUE)

cat("Working directory:",    getwd(), "\n")
cat("Simulation directory:", sim_dir, "\n")

simulation_dirs <- list.dirs(sim_dir)

# Remove first and last elements
simulation_dirs <- simulation_dirs[-1]  # Root folder
simulation_dirs <- simulation_dirs[-length(simulation_dirs)] # log folder

# Extract only one for testing
extract_single_tree(simulation_dirs[1])

# Uncomment to extract all trees
#get_all_trees(simulation_dirs)
