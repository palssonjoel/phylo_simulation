
library(seqinr)
library(dplyr)
library(purrr)

extract_seqs <- function(alignment, sample_table, out_dir) {
  # Extract all sequences belonging to each sample scheme and draw 
  # and save as separate .fasta alignments. The sample schemes are:
  # - prop = Population proportional sampling
  # - real = "Realistic", biased sampling
  # - random = Random sampling
  #
  # Each sampling scheme is pulled four times: 
  # 1. Once with 150 sequences and once with 500
  # 2. Two independent draws for each of these.
  #
  # The names are structured around the combination of sampling scheme, no.
  # of sequences, and draw. E.g., Proportional sampling wtih 500 sequences, 
  # 1st draw is: prop_500_1. This is the naming structure of the fastas.
  
  # Create alignment name lookup
  alignment_names <- data.frame(full_name = names(alignment))
  alignment_names$hosts.ID <- vapply(
    strsplit(alignment_names$full_name, "|", fixed = TRUE),
    `[`,
    character(1),
    1)
  
  sample_table$category <- paste0(sample_table$scheme, "_", 
                                  sample_table$n, "_", 
                                  sample_table$draw)
  
  sample_table$seq_names <- alignment_names[match(sample_table$hosts.ID, alignment_names[,"hosts.ID"]), "full_name"]
  
  sample_split <- split(sample_table, sample_table$category)
  seqs_split <- map(sample_split, ~ alignment[.x$seq_names])
  
  iwalk(seqs_split, ~ write.fasta(
    sequences = .x,
    names = names(.x),
    file.out = file.path(out_dir, paste0(.y, ".fasta"))))
  
}

# Testing
#alignment <- read.fasta("output/simulation/1/updated_alignment.fasta")
#sample_table <- readRDS("output/simulation/1/sample_table.rds")
#sample_table$category <- paste0(sample_table$scheme, "_", 
#                            sample_table$n, "_", 
#                            sample_table$draw)

#sample_split <- split(sample_table, sample_table$category)
#seqs_split <- map(sample_split, ~ alignment[.x$hosts.ID])

#iwalk(seqs_split, ~ write.fasta(
#  sequences = .x,
#  names = names(.x),
#  file.out = file.path(paste0(.y, ".fasta"))))


# Arguments (positional with defaults, no checks)
args <- commandArgs(trailingOnly = TRUE)
cat("Arguments received:", length(args), "->", paste(args, collapse = ", "), "\n")
sample_table_path     <- if(length(args) >= 1) as.character(args[1])
alignment_path        <- if(length(args) >= 2) as.character(args[2])  
out_dir               <- if(length(args) >= 3) as.character(args[3]) 


alignment <- read.fasta(alignment_path)
sample_table <- read.csv(sample_table_path)
sample_table$category <- paste0(sample_table$scheme, "_", 
                                sample_table$n, "_", 
                                sample_table$draw)

out_dir <- file.path(out_dir, "sample_seqs")

if(!dir.exists(out_dir)) {
  dir.create(out_dir)
}

out_dir <- normalizePath(out_dir, mustWork = TRUE)

cat("Working directory:", getwd(), "\n")
cat("Output directory:", out_dir, "\n")

# Run
extract_seqs(alignment, sample_table, out_dir)
