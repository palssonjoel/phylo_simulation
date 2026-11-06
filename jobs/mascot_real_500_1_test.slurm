#!/bin/bash
#SBATCH --job-name=MASCOT_real_500_1_test
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_real_500_1_test_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_real_500_1_test_%j.err
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -e

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1"
XML="real_500_1_test.xml"
NAME="real_500_1_test"
SEED=121234562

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
    /usr/bin/time -v $BEAST -threads 1 -seed ${SEED} -resume \
        -statefile "${STATE}" -prefix "${NAME}/" "${XML}"
else
    echo "No state file, starting fresh"
    /usr/bin/time -v $BEAST -threads 1 -seed ${SEED} \
        -statefile "${STATE}" -prefix "${NAME}/" "${XML}"
fi

echo "Finished: $(date)"
