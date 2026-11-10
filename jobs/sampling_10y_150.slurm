#!/bin/bash
#SBATCH --job-name=sample_simulation_10y_150
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/job_logs/sample_sim_10y_150_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/job_logs/sample_sim_10y_150_%A_%a.err
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --array=1-10

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states"

source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate R

# Run from the project root, not code/, because the script reads
# config/... and output/... via relative paths
cd "${PROJECT_DIR}"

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
OUT_DIR="${TARGET_DIR}"

if [ -z "${TARGET_DIR}" ]; then
    echo "ERROR: no directory for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

echo "Task ${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}"
echo "Working directory: $(pwd)"
echo "Processing: ${TARGET_DIR}"

Rscript code/estimate_sampling_bias.R "${TARGET_DIR}" "${OUT_DIR}"
