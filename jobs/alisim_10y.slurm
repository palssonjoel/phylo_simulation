#!/bin/bash
#SBATCH --job-name=alisim_10y
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/job_logs/alisim_10y_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/job_logs/alisim_10y_%A_%a.err
#SBATCH --time=00:20:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --array=1-10

set -e

SIM_NAME="sim_10y_10states"
SEED_OFFSET=100     # 0 for 10y, 100 for 10y, so every alignment gets a unique seed
PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/${SIM_NAME}"
ROOT_FASTA="${PROJECT_DIR}/config/Aswine_Arnsberg_6554_1979_merged_clean.fasta"
ROOT_NAME='A/swine/Arnsberg/6554/1979|NS|1979-12-07|EPI_ISL_539869'

# HKY+F+I+G4 estimated by IQ-TREE on the HA alignment (frequencies in A,C,G,T order)
MODEL='HKY{9.58664}+F{0.3271,0.1939,0.2470,0.2321}+I{0.3829}+G4{1.477}'

# Substitution rate 7.6e-3 subs/site/year (Ryt-Hansen et al. 2020), converted to per day.
# union_tree.nwk must be unscaled (branch lengths in days).
RATE_PER_YEAR=7.6e-3
BRANCH_SCALE=$(awk -v r="${RATE_PER_YEAR}" 'BEGIN{printf "%.6e", r/365.25}')

source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate phylo

if [ ! -d "${SIM_DIR}" ]; then
    echo "ERROR: Simulation directory does not exist: ${SIM_DIR}"
    exit 1
fi

# One union tree per simulation, in natural order (1, 2, ... 10)
mapfile -t TREES < <(find "${SIM_DIR}" -mindepth 2 -maxdepth 2 -name union_tree.nwk | sort -V)

if [ "${#TREES[@]}" -ne "${SLURM_ARRAY_TASK_COUNT}" ]; then
    echo "WARNING: found ${#TREES[@]} trees but array has ${SLURM_ARRAY_TASK_COUNT} tasks"
fi

TREE="${TREES[$((SLURM_ARRAY_TASK_ID - 1))]}"

if [ -z "${TREE}" ]; then
    echo "ERROR: no tree for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

TREE_DIR="$(dirname "${TREE}")"
SIM_NUM="$(basename "${TREE_DIR}")"
PREFIX="${TREE_DIR}/simulated_alignment"
SEED=$((SIM_NUM + SEED_OFFSET))

# Skip if finished (AliSim's fasta extension varies by version, so check both)
if [ -f "${PREFIX}.fa" ] || [ -f "${PREFIX}.fasta" ]; then
    echo "Alignment already exists for ${TREE}"
    exit 0
fi

echo "Task ${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}"
echo "Tree: ${TREE}"
echo "Output prefix: ${PREFIX}"
echo "Seed: ${SEED}"
echo "Branch scale: ${BRANCH_SCALE}"

iqtree3 --alisim "${PREFIX}" \
    --root-seq "${ROOT_FASTA},${ROOT_NAME}" \
    -m "${MODEL}" \
    -t "${TREE}" \
    --branch-scale "${BRANCH_SCALE}" \
    --seed "${SEED}" \
    -af fasta
