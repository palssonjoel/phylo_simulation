#!/bin/bash
#SBATCH --job-name=sim_10y_10s
#SBATCH --partition=project
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --array=1-10
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s_%j.err

# Activate the R environment
source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate R

# Move to the directory containing the R script
cd /dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/code || exit 1

# Define output directory for this simulation
BASE_DIR="../output/sim_10y_10s"
SIM_DIR="${BASE_DIR}/${SLURM_ARRAY_TASK_ID}"

# Ensure the simulation output directory exists
mkdir -p "$SIM_DIR"

# Run one simulation for this array task
Rscript simulation_only.R 1000000000 3652.5 1 10 "${SIM_DIR}/"

