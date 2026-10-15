# ==============================================================================
# reduce_trans_tree.R
# ==============================================================================
#
# PURPOSE
# IQTree alisim output contains only the host IDs but no spatial or temporal data.
# This script loads a simulation and matching sequences, and updates the sequence
# headers to contain host ID, location, and decimal time.
#
# APPROACH
# Load simulation
# Create beast time format based  on out.time
# Construct header string: hosts.ID | current.in | dec.time
# Replace fasta headers with new headers
# Return updates list with new headers
#
# OUTPUTS
# updated_alignment.fasta
#
# ============================================================================== 

library(seqinr)
library(nosoi)

seqs <- read.fasta("output/simulation_5y_dens/1/alignment.fasta")
reduced_sim <- readRDS("output/simulation_5y_dens/1/reduced_nosoi_sim.rds")

update_headers <- function(nosoi_sim, seqs) {
  # Load host_table
  # Create beast time format based  on out.time
  # Construct header string: hosts.ID | current.in | dec.time
  # Replace fasta headers with new headers
  # Return updates list with new headers
  
  sim_time <- nosoi_sim$total.time
  host_table <- getHostData(nosoi_sim)
  # Create a BEAST friendly time format 
  host_table$dec.time <- ifelse(is.na(host_table$out.time),
                                sim_time / 365.25,           # if na, use sim end time
                                host_table$out.time / 365.25)
  
  # Construct a list of labels
  headers <- data.frame(ID = host_table$hosts.ID, 
                        label = paste0(host_table$hosts.ID, "|", host_table$current.in, "|", host_table$dec.time))
  
  # Replace fasta headers with new labels
  idx <- match(names(seqs), headers$ID)
  if (anyNA(idx)) warning(sum(is.na(idx)), " names not found in df")
  names(seqs) <- ifelse(is.na(idx), names(seqs), headers$label[idx])
  
  return(seqs)
}

# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
simulation <- if(length(args) >= 1) as.character(args[1])
seqs       <- if(length(args) >= 2) as.character(args[2])  
out_dir    <- if(length(args) >= 3) as.character(args[3]) 

# Simple checks
if(is.null(out_dir)) {
  stop("No output directory provided")
}
if(is.null(simulation)) {
  stop("No simulation provided.")
}
if(is.null(seqs)) {
  stop("No sequences provided.")
}

out_dir <- normalizePath(out_dir, mustWork = TRUE)

cat("Working directory:", getwd(), "\n")
cat("Output directory:", out_dir, "\n")

# Load data
reduced_sim <- readRDS(simulation)
seqs        <- read.fasta(seqs)

# Run function and save
updated_seqs <- update_headers(reduced_sim, seqs)
write.fasta(updated_seqs, names(updated_seqs), paste0(out_dir, "updated_alignment.fasta"))

