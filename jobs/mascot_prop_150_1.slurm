#!/bin/bash
#SBATCH --job-name=MASCOT_prop_150_8chains
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/MASCOT_prop_150_1_test_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/job_logs/MASCOT_prop_150_1_test_%j.err
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

set -e

echo "Running MASCOT coupled with 8 chains"

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1"
XML="prop_150_1.xml"
NAME="prop_150_1"
SEED=1212334562

source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo
export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH
BEAST=~/software/beast_v2.7.8/beast/bin/beast

cd "${SIM_DIR}"
mkdir -p "${NAME}"

STATE="${NAME}/${NAME}.state"

echo "Start: $(date)"
echo "XML: ${SIM_DIR}/${XML}"

if [ -f "${STATE}" ]; then
    echo "State file found, resuming"
    /usr/bin/time -v $BEAST -threads 8 -seed ${SEED}-beagle_SSE -resume \
        -statefile "${STATE}" -prefix "${NAME}/" "${XML}"
else
    echo "No state file, starting fresh"
    /usr/bin/time -v $BEAST -threads 8 -beagle_SSE -seed ${SEED} \
        -statefile "${STATE}" -prefix "${NAME}/" "${XML}"
fi

echo "Finished: $(date)"
