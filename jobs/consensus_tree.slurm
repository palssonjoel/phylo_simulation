#!/bin/bash
#SBATCH --job-name=BASTA_150s_concensus
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/BASTA_150s_sumt_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/BASTA_150s_sumt_%j.err
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G

# Activate env
source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo

# Data path
DATADIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1"

# Get consensus tree
sumt --con --biplen --rootmid -b 0.1 --cpus 0 "${DATADIR}/BASTA/prop_150_1.trees.txt"
