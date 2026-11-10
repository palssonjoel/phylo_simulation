#!/bin/bash
#SBATCH --job-name=contree_prop_150_1
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/contree_prop_150_1_%A.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/contree_prop_150_1_%A.err
#SBATCH --time=8:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1/BASTA"
TREES="${SIM_DIR}/prop_150_1.trees.txt"

SEED=12390418324981

source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo
export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH
TREEANN=~/software/BEASTv10.5.0/bin/treeannotator

OUT_TREE="${SIM_DIR}/prop_150_1.MCC.tree"

# Allow Java to use up to 28 GB of heap (SLURM allocates 32 GB)
export JAVA_TOOL_OPTIONS="-Xmx28g"

# Summarize posterior trees into a maximum clade credibility tree
"$TREEANN" -burnin 10 -heights median "$TREES" "$OUT_TREE"

echo "TreeAnnotator finished: $OUT_TREE"
