#!/bin/bash
#SBATCH --job-name=dta_mcmc
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --array=1-80%40
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/dta_mcmc/dta_mcmc_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/dta_mcmc/dta_mcmc_%A_%a.err
#SBATCH --partition=notimelimit
set -e

# --------------------------------------------------
# Directories and settings
# --------------------------------------------------

PROJECT="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
RUN_DIR="${PROJECT}/output/sim_10y_10s"

N_REPS=2

BEAST=~/software/BEASTv10.5.0/bin//beast

# --------------------------------------------------
# Find all XML files
# --------------------------------------------------

mapfile -t XMLS < <(
    find "${RUN_DIR}"/[0-9]*/DTA \
        -maxdepth 1 -name "*.xml" | sort
)

N_XMLS=${#XMLS[@]}

if [ "$N_XMLS" -ne 40 ]; then
    echo "ERROR: Expected 40 XML files, found ${N_XMLS}"
    exit 1
fi

# --------------------------------------------------
# Map array task to XML and replicate
# --------------------------------------------------

IDX=$((SLURM_ARRAY_TASK_ID - 1))

XML="${XMLS[$((IDX / N_REPS))]}"
REP=$((IDX % N_REPS + 1))

SIM_DIR=$(dirname "$(dirname "$XML")")
BASE=$(basename "${XML%.xml}")

# --------------------------------------------------
# Generate or retrieve seed
# --------------------------------------------------

SEED_DIR="${SIM_DIR}/seeds"
SEED_FILE="${SEED_DIR}/${BASE}_rep${REP}.txt"

mkdir -p "${SEED_DIR}"

if [ -f "${SEED_FILE}" ]; then
    SEED=$(cat "${SEED_FILE}")
    echo "Using existing seed: ${SEED}"
else
    SEED=$(shuf -i 10000-99999 -n 1)
    echo "${SEED}" > "${SEED_FILE}"
    echo "Generated new seed: ${SEED}"
fi

# --------------------------------------------------
# Output directory
# --------------------------------------------------

NAME="${BASE}_${SEED}"
OUT_DIR="${SIM_DIR}/DTA_results/${NAME}"

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

# --------------------------------------------------
# Activate environment
# --------------------------------------------------

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate phylo

export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH


# --------------------------------------------------
# Run BEAST
# --------------------------------------------------

echo "----------------------------------------"
echo "Task:       ${SLURM_ARRAY_TASK_ID}"
echo "XML:        ${XML}"
echo "Replicate:  ${REP}"
echo "Seed:       ${SEED}"
echo "Output:     ${OUT_DIR}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Memory:     24G"
echo "Start:      $(date)"
echo "----------------------------------------"

STATE="${NAME}.state"

BEAST_ARGS="-beagle_SSE -threads ${SLURM_CPUS_PER_TASK} -seed ${SEED} \
            -save_every 1000000 -save_state ${STATE}"

if [ -f "${STATE}" ]; then
    echo "State file found, resuming"
    /usr/bin/time -v "$BEAST" $BEAST_ARGS -load_state "${STATE}" -overwrite "$XML"
else
    echo "No state file found, starting fresh"
    /usr/bin/time -v "$BEAST" $BEAST_ARGS -overwrite "$XML"
fi

echo "----------------------------------------"
echo "Finished: $(date)"
echo "----------------------------------------"
