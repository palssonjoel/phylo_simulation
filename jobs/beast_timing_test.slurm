#!/bin/bash
#SBATCH --job-name=MASCOT_timing
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_timing_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_timing_%j.err
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1"
XML="real_500_1_fixedclock.xml"
RUN_TIME=12m      # how long each variant runs before it is stopped

source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo
export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH
BEAST=~/software/beast_v2.7.8/beast/bin/beast

cd "${SIM_DIR}"
mkdir -p timing_prior timing_full timing_beagle timing_threads

echo "Start: $(date)"

echo "BEAGLE resources:"
$BEAST -beagle_info 2>&1 | head -30

echo "=== prior only ==="
timeout ${RUN_TIME} $BEAST -threads 1 -seed 1 -overwrite -sampleFromPrior \
    -statefile timing_prior/t.state -prefix timing_prior/ ${XML} \
    > timing_prior/screen.log 2>&1 || true

echo "=== full model ==="
timeout ${RUN_TIME} $BEAST -threads 1 -seed 1 -overwrite \
    -statefile timing_full/t.state -prefix timing_full/ ${XML} \
    > timing_full/screen.log 2>&1 || true

echo "=== full model, BEAGLE SSE ==="
timeout ${RUN_TIME} $BEAST -threads 1 -seed 1 -overwrite -beagle_SSE \
    -statefile timing_beagle/t.state -prefix timing_beagle/ ${XML} \
    > timing_beagle/screen.log 2>&1 || true

echo "=== Multithread test ==="
timeout ${RUN_TIME} $BEAST -threads 4 -instances 4 -seed 1 -overwrite \
    -statefile timing_threads/t.state -prefix timing_threads/ ${XML} \
    > timing_threads/screen.log 2>&1 || true

echo "Finished: $(date)"

for d in timing_prior timing_full timing_beagle; do
    echo "${d}: $(grep 'Msamples' ${d}/screen.log | tail -1)"
done
