#!/bin/bash
#SBATCH --job-name=transmission_tree_5y
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_5y_10states/transmission_tree_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_5y_10states/transmission_tree_%j.err
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_5y_10states"

source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate R

cd "${PROJECT_DIR}/code"

echo "Working directory: $(pwd)"
echo "Simulation directory: ${SIM_DIR}"

if [ ! -d "${SIM_DIR}" ]; then
    echo "ERROR: Simulation directory does not exist: ${SIM_DIR}"
    exit 1
fi

Rscript get_transmission_trees.R "${SIM_DIR}"
