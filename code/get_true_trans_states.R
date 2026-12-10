#
# Quick and dirty script to generate infectee states for each transmisison chain.

library(nosoi)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript save_true_transmission_states.R <simulation_directory>")
}

sim_dir <- normalizePath(args[[1]])

reduced_sim_path <- file.path(
  sim_dir,
  "reduced_nosoi_sim.rds"
)

reduced_sim <- readRDS(
  reduced_sim_path
)

cat("Generating transmission tree...\n")

startTime <- Sys.time()

true_transmission_tree <- getTransmissionTree(
  reduced_sim
)

endTime <- Sys.time()
elapsed <- endTime - startTime

cat(
  "Transmission tree generated.\n",
  "Time taken:", elapsed, "\n"
)

# ------------------------------------------------------------
# 1. Save the complete tree object, including metadata
# ------------------------------------------------------------

full_tree_path <- file.path(
  sim_dir,
  "true_transmission_tree_with_states.rds"
)

cat(
  "Saved complete tree object to:\n  ",
  full_tree_path,
  "\n",
  sep = ""
)

# ------------------------------------------------------------
# 2. Extract and save all tree metadata
# ------------------------------------------------------------

tree_data <- as.data.frame(
  true_transmission_tree@data
)

tree_data_csv_path <- file.path(
  sim_dir,
  "true_transmission_tree_node_data.csv"
)

write.csv(
  tree_data,
  tree_data_csv_path,
  row.names = FALSE
)

cat(
  "Saved node metadata to:\n  ",
  tree_data_csv_path,
  "\n",
  sep = ""
)

cat(
  "\nTree-data columns:\n  ",
  paste(names(tree_data), collapse = ", "),
  "\n",
  sep = ""
)

# ------------------------------------------------------------
# 3. Check the state column
# ------------------------------------------------------------

if (!"state" %in% names(tree_data)) {
  warning(
    "No 'state' column was found in the regenerated transmission tree."
  )
} else {
  nonmissing_state <- !is.na(tree_data$state) &
    trimws(as.character(tree_data$state)) != ""
  
  cat(
    "\nRows with nonmissing states: ",
    sum(nonmissing_state),
    " / ",
    nrow(tree_data),
    "\n",
    sep = ""
  )
  
  cat(
    "Unique states:\n  ",
    paste(
      sort(unique(as.character(tree_data$state[nonmissing_state]))),
      collapse = ", "
    ),
    "\n",
    sep = ""
  )
}

# ------------------------------------------------------------
# 4. Save internal-node data separately
# ------------------------------------------------------------

if (
  "node" %in% names(tree_data) &&
  "state" %in% names(tree_data)
) {
  n_tips <- ape::Ntip(
    true_transmission_tree@phylo
  )
  
  internal_node_data <- tree_data[
    tree_data$node > n_tips,
    ,
    drop = FALSE
  ]
  
  internal_csv_path <- file.path(
    sim_dir,
    "true_transmission_internal_node_states.csv"
  )
  
  write.csv(
    internal_node_data,
    internal_csv_path,
    row.names = FALSE
  )
  
  nonmissing_internal_state <- !is.na(
    internal_node_data$state
  ) &
    trimws(
      as.character(internal_node_data$state)
    ) != ""
  
  cat(
    "\nInternal nodes: ",
    nrow(internal_node_data),
    "\n",
    sep = ""
  )
  
  cat(
    "Internal nodes with states: ",
    sum(nonmissing_internal_state),
    "\n",
    sep = ""
  )
  
  cat(
    "Saved internal-node states to:\n  ",
    internal_csv_path,
    "\n",
    sep = ""
  )
}

cat("\nSaving complete.\n")