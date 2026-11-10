#!/bin/bash
#SBATCH --job-name=CTMC_prop_150_1
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/CTMC_prop_150_1_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/CTMC_prop_150_1_%A_%a.err
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=1-2

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1"
XML="prop_150_1_CTMC.xml"

# One seed per array task (task 1 -> first seed, task 2 -> second seed)
SEEDS=(1212331 8675309)
SEED="${SEEDS[$((SLURM_ARRAY_TASK_ID - 1))]}"

# Separate output folder per run, so logs, trees and state files can't collide
NAME="prop_150_1_CTMC_seed${SEED}"

source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo
export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH
BEASTX=~/software/BEASTv10.5.0/bin/beast

cd "${SIM_DIR}"
mkdir -p "${NAME}"

STATE="${NAME}/${NAME}.state"

echo "Task ${SLURM_ARRAY_TASK_ID}, seed ${SEED}, output folder ${NAME}"
echo "Start: $(date)"
echo "Allocated CPUs: ${SLURM_CPUS_PER_TASK}"

if [ -f "${STATE}" ]; then
    echo "State file found, resuming"
    /usr/bin/time -v $BEASTX -threads ${SLURM_CPUS_PER_TASK} -beagle_SSE \
        -beagle_instances ${SLURM_CPUS_PER_TASK} -seed ${SEED} -resume \
        -prefix "${NAME}_" "${XML}"
else
    echo "No state file, starting fresh"
    /usr/bin/time -v $BEASTX -threads ${SLURM_CPUS_PER_TASK} -beagle_SSE \
        -beagle_instances ${SLURM_CPUS_PER_TASK} -seed ${SEED} \
        -prefix "${NAME}_" "${XML}"
fi

echo "Finished: $(date)"
