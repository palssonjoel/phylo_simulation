#!/bin/bash
#SBATCH --job-name=reduced_tree_10y
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/reduced_tree_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/reduced_tree_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=72G
#SBATCH --array=1-10

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states"

source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate R

cd "${PROJECT_DIR}/code"

if [ ! -d "${SIM_DIR}" ]; then
    echo "ERROR: Simulation directory does not exist: ${SIM_DIR}"
    exit 1
fi

# Every directory that contains a simulation, sorted so the task -> dir mapping is stable
mapfile -t DIRS < <(find "${SIM_DIR}" -mindepth 2 -maxdepth 2 -name nosoi_sim.rds -printf '%h\n' | sort)

if [ "${#DIRS[@]}" -ne "${SLURM_ARRAY_TASK_COUNT}" ]; then
    echo "WARNING: found ${#DIRS[@]} simulation dirs but array has ${SLURM_ARRAY_TASK_COUNT} tasks"
fi

TARGET_DIR="${DIRS[$((SLURM_ARRAY_TASK_ID - 1))]}"

if [ -z "${TARGET_DIR}" ]; then
    echo "ERROR: no directory for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

echo "Task ${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}"
echo "Working directory: $(pwd)"
echo "Processing: ${TARGET_DIR}"

Rscript reduce_trans_tree.R "${TARGET_DIR}"
