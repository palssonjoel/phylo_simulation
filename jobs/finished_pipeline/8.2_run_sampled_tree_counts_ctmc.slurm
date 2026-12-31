#!/usr/bin/env bash

#SBATCH --job-name=sampled_counts_10y_10s
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/migration_counts/sampled_counts_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/migration_counts/sampled_counts_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --array=1-10

set -euo pipefail

eval "$(conda shell.bash hook)"
conda activate R

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_NAME="sim_10y_10s"
SIM_ROOT="${PROJECT_DIR}/output/${SIM_NAME}"
R_SCRIPT="${PROJECT_DIR}/code/analysis/calc_sampled_tree_counts.R"
SIM_ID="${SLURM_ARRAY_TASK_ID}"

Rscript "${R_SCRIPT}" "${SIM_ROOT}" "${SIM_ID}"
